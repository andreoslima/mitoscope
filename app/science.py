"""Real scientific adapters; no synthetic inputs used in production."""
import contextlib, io, json, re, shutil, socket, time, warnings
from pathlib import Path
from Bio import Entrez, SeqIO
from app.engines import recover as r,mitobox as m
from app import store as s
from app.config import Recover,MitoBox
import pandas as pd

class Interrupted(Exception):pass
class Partial(Exception):pass
class Var:
    def __init__(self,v):self.value=v
    def get(self):return self.value
    def set(self,v):self.value=v
class Dialog:
    def __init__(self,confirm):self.confirm=confirm
    def showerror(self,title,msg):raise ValueError(title+': '+msg)
    def askyesno(self,*a):return self.confirm
    def showinfo(self,*a):pass

def check(job):
    c=s.get_job(job)['command']
    if c in ('pause','cancel'):raise Interrupted(c)

class NCBI:
    """Single worker, centralized spacing, bounded network timeout. No URL/secret logging."""
    def __init__(self,cred):
        self.email=cred.get('email',''); self.key=cred.get('api_key',''); self.last=0;self.errors=[]
        if not re.fullmatch(r'[^\s@]+@[^\s@]+\.[^\s@]+',self.email) or self.email.endswith('@exemplo.com'):raise ValueError('Configure um e-mail NCBI válido no Sistema.')
        Entrez.email=self.email;Entrez.api_key=self.key or None;Entrez.tool='MitoScope';Entrez.max_tries=3;Entrez.sleep_between_tries=3;socket.setdefaulttimeout(45)
    def _call(self,name,**kw):
        delay=.11 if self.key else .35
        time.sleep(max(0,self.last+delay-time.monotonic()));self.last=time.monotonic()
        try:return getattr(Entrez,name)(**kw)
        except Exception as e:
            self.errors.append(type(e).__name__);raise RuntimeError('NCBI: '+type(e).__name__) from None
    def esearch(self,**kw):return self._call('esearch',**kw)
    def efetch(self,**kw):return self._call('efetch',**kw)
    def read(self,*a,**kw):
        try:return Entrez.read(*a,**kw)
        except Exception as e:self.errors.append(type(e).__name__);raise RuntimeError('NCBI XML: '+type(e).__name__) from None

def recover_job(job,client=None):
    j=job['id'];project=job['project']; cfg=Recover.model_validate_json(job['config']); nc=client or NCBI(s.credentials());old=r.Entrez;r.Entrez=nc
    try:
        if job['ids'] is None:
            term=r.Query()._build_search_term(cfg.taxon.strip(),cfg.min_size,cfg.search_type)
            with nc.esearch(db='nucleotide',term=term,retmax=cfg.max_records,idtype='acc') as h:ids=list(dict.fromkeys(map(str,nc.read(h)['IdList'])))
            s.update_job(j,ids=s.dump(ids),total=len(ids),message=f'{len(ids)} acessos retornados pelo NCBI')
        else:ids=json.loads(job['ids'])
        with s.db() as c: done={x[0] for x in c.execute('SELECT accession FROM job_records WHERE job=? AND record IS NOT NULL',(j,))}
        remaining=[x for x in ids if x not in done]
        taxcache={}
        def fetch(batch):
            with nc.efetch(db='nucleotide',id=batch,rettype='gb',retmode='text') as h:
                text=h.read(); result={}
                for block in re.findall(r'(?ms)^LOCUS[ \t].*?^//[ \t]*(?:\r?\n|$)',text):
                    rec=SeqIO.read(io.StringIO(block),'genbank');result[rec.id]=(rec,block.encode('utf-8'))
                return result
        for i in range(0,len(remaining),cfg.batch_size):
            check(j);batch=remaining[i:i+cfg.batch_size]
            try:found=fetch(batch)
            except Exception:found={}
            for acc in batch:
                check(j)
                try:
                    pair=found.get(acc)
                    if pair is None:pair=fetch([acc]).get(acc)
                    if pair is None:raise ValueError('Acesso ausente ou versão diferente')
                    rec,raw=pair
                    taxid=next((x.split(':',1)[1] for f in rec.features if f.type=='source' for x in f.qualifiers.get('db_xref',[]) if x.startswith('taxon:')),None)
                    if taxid not in taxcache:
                        before=len(nc.errors);tax=r.get_taxonomy_details(taxid,nc.email)
                        if len(nc.errors)>before:raise RuntimeError('Taxonomia NCBI indisponível')
                        taxcache[taxid]=tax
                    summary=r.extract_record_summary(rec,taxcache[taxid]);summary['references']=[str(x.pubmed_id) for x in rec.annotations.get('references',[]) if getattr(x,'pubmed_id',None)]
                    row,_=s.insert_record(project,raw,acc+'.gbk','NCBI',summary)
                    with s.db() as c:c.execute('INSERT OR REPLACE INTO job_records VALUES(?,?,?,NULL)',(j,acc,row['id']))
                    done.add(acc)
                except Interrupted:raise
                except Exception as e:
                    with s.db() as c:c.execute('INSERT OR REPLACE INTO job_records VALUES(?,?,NULL,?)',(j,acc,type(e).__name__))
                s.update_job(j,done=len(done),message=f'{len(done)}/{len(ids)} recuperados')
        check(j); export_recover(job,cfg,nc)
        if len(done)!=len(ids):raise Partial(f'{len(done)}/{len(ids)} acessos; retome para tentar os faltantes.')
    finally:r.Entrez=old

def export_recover(job,cfg,nc):
    j=job['id'];out=s.job_dir(j)/'artifacts';out.mkdir(parents=True,exist_ok=True)
    with s.db() as c:rows=[dict(x) for x in c.execute('SELECT r.* FROM job_records jr JOIN records r ON r.id=jr.record WHERE jr.job=? ORDER BY jr.accession',(j,))]
    summaries=[json.loads(x['summary']) for x in rows]
    for row,summary in zip(rows,summaries):
        if cfg.download:
            sp=s.safe(summary['Espécie']);name=sp+'_'+s.safe(row['accession'])+'.gbk';rec=SeqIO.read(s.object_path(row['sha']),'genbank'); buf=io.StringIO(); SeqIO.write(rec,buf,'genbank'); data=buf.getvalue().encode();s.atomic(out/sp/name,data)
            if cfg.download_all_in_one:s.atomic(out/'All_DATA_downloaded'/'All_GBK_downloaded'/name,data)
    if cfg.export_excel and summaries:r.write_formatted_excel(pd.DataFrame(summaries,columns=r.COLUMNS),out/'Reference_Analysis_Summary.xlsx','General_Info')
    if cfg.export_refs and summaries:
        check(j);before=len(nc.errors); refs=r.fetch_and_format_references(summaries,nc.email)
        if refs:
            df=pd.DataFrame(refs);p=out/'All_DATA_downloaded'/'All_Refs_downloaded'/'All_References.xlsx';p.parent.mkdir(parents=True,exist_ok=True);r.write_formatted_excel(df,p,'Referências')
            for sp,g in df.groupby('nome da especie'):
                name=s.safe(sp);p=out/name/'Refs'/(name+'_references.xlsx');p.parent.mkdir(parents=True,exist_ok=True);r.write_formatted_excel(g,p,'Referências')
        expected={v for x in summaries for v in x['references']};received={x['numero pubmed'] for x in refs}
        if len(nc.errors)>before or expected-received:raise Partial('Referências PubMed incompletas; retome para tentar novamente.')

def sample_record(row):
    # Original parse needs a filename for its fallback accession. Keep path within objects.
    rec=m.parse_genbank(s.object_path(row['sha'])); rec.accession_label=m.clean_accession(rec.record_id,Path(row['filename'])); rec.path=Path(row['filename']); return rec

def mitobox_job(job):
    j=job['id'];cfg=MitoBox.model_validate_json(job['config']);out=s.job_dir(j)/'artifacts';out.mkdir(parents=True,exist_ok=True)
    # Remove only previous generated artifacts for this job on an explicit retry; preserve until new output succeeds.
    stage=s.job_dir(j)/'staging';stage.mkdir(parents=True,exist_ok=True)
    if any(stage.iterdir()):shutil.rmtree(stage);stage.mkdir()
    m._GENE_SYNONYM_CACHE=None
    base=m.load_gene_synonyms().copy()
    for key,val in cfg.synonyms.items():
        base[key.lower().strip()]=m._canonical_output_label(val);base[m.normalize_token(key).lower()]=m._canonical_output_label(val)
    m._GENE_SYNONYM_CACHE=base
    try:
        adapter=m.Generation();adapter.samples=[]
        for k,v in cfg.model_dump().items():setattr(adapter,k+'_var',Var(v))
        adapter.output_dir_var=Var(str(stage));adapter.prefix_var=Var(s.safe(cfg.prefix));adapter.status_var=Var('');adapter.selected_gene_labels=set(cfg.selected_gene_labels) if cfg.selected_gene_labels is not None else None
        m.messagebox=Dialog(cfg.confirm_large)
        s.update_job(j,total=len(cfg.samples),done=0,message='Carregando amostras')
        for n,item in enumerate(cfg.samples,1):
            check(j)
            with s.db() as c:row=c.execute('SELECT * FROM records WHERE id=? AND project=?',(item.id,job['project'])).fetchone()
            if not row:raise ValueError('Registro não pertence ao projeto')
            rec=sample_record(row);rec.path=Path(row['filename']) # original output filename, not internal checksum
            adapter.samples.append(m.SampleItem(rec,item.order,item.selected,item.highlight,item.display_organism,item.display_accession))
            s.update_job(j,done=n,message=f'{n}/{len(cfg.samples)} amostras carregadas')
        check(j);s.update_job(j,message='Gerando figuras e análises científicas; aguarde a fase atual')
        with warnings.catch_warnings(record=True) as observed:
            warnings.simplefilter('always');adapter.generate_figure()
        check(j)
        # Keep warning messages sanitized (no network credentials involved).
        if observed:(stage/'avisos.txt').write_text('\n'.join(str(w.message) for w in observed),encoding='utf-8')
        if not any(p.is_file() for p in stage.rglob('*')):raise ValueError('Nenhum artefato produzido')
        if out.exists():shutil.rmtree(out)
        stage.rename(out)
        if any('NMDS falhou' in str(w.message) for w in observed):raise Partial('NMDS falhou; consulte avisos.txt.')
    finally:m._GENE_SYNONYM_CACHE=None
