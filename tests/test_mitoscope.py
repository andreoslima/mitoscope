import io,hashlib,types,ast,zipfile,sys
from pathlib import Path
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature,SimpleLocation,CompoundLocation,Reference
from fastapi.testclient import TestClient
from openpyxl import load_workbook
from app import store as s
from app.api import app
from app.config import Recover,MitoBox
from app.engines import recover as r,mitobox as m
from app.science import recover_job,Partial
from app.worker import claim,run_job
import numpy as np
@pytest.fixture(autouse=True)
def workspace(tmp_path,monkeypatch):
    monkeypatch.setattr(s,'ROOT',tmp_path/'data');s.ROOT.mkdir();s.init()
def fixture_record(i=0):
    rec=SeqRecord(Seq('ACGT'*250),id=f'ZZ{123450+i}.1',name=f'ZZ{123450+i}',description='SYNTHETIC TEST ONLY')
    rec.annotations.update(molecule_type='DNA',organism=f'Fixture taxon {i}',topology='circular',accessions=[f'ZZ{123450+i}'])
    def f(a,b,t,g,strand=1):return SeqFeature(SimpleLocation(a,b,strand=strand),type=t,qualifiers={'gene':[g]})
    rec.features=[SeqFeature(SimpleLocation(0,1000),type='source'),f(0,55+i*2,'CDS','ATP6'),f(70,120,'CDS','ND4L'),f(130,195,'CDS','ND4',-1),f(200,260,'CDS','COX1'),f(270,320,'tRNA','trnL'),f(330,380,'tRNA','trnL',-1),f(390,450,'rRNA','12S'),f(460,530,'rRNA','16S'),f(540,570,'CDS','NADH unrelated protein'),f(580,620,'D-loop','control region'),f(630,650,'rep_origin','rep_origin')]
    if i==1:rec.features.append(f(660,710,'CDS','COX2',-1))
    if i==2:rec.features.append(f(720,770,'CDS','ND6'))
    rec.features.append(SeqFeature(CompoundLocation([SimpleLocation(950,1000,strand=1),SimpleLocation(0,20,strand=1)]),type='tRNA',qualifiers={'gene':['trnS']}))
    ref=Reference();ref.pubmed_id='123456';ref.title='SYNTHETIC';rec.annotations['references']=[ref]
    return rec
def data(i=0):
    o=io.StringIO();SeqIO.write(fixture_record(i),o,'genbank');return o.getvalue().encode()
def baseline(name):
    tree=ast.parse(Path('baseline/'+name).read_text());keep=[]
    for n in tree.body:
        if isinstance(n,(ast.Import,ast.ImportFrom)) and 'tkinter' in ast.unparse(n):continue
        if isinstance(n,ast.Try) and any(isinstance(x,(ast.Import,ast.ImportFrom)) and 'tkinter' in ast.unparse(x) for x in n.body):continue
        if isinstance(n,ast.If) and ('RUN_GUI_ON_EXECUTION' in ast.unparse(n.test) or '__name__' in ast.unparse(n.test)):continue
        keep.append(n)
    tree.body=keep;mod=types.ModuleType('baseline_'+name.split('.')[0]);sys.modules[mod.__name__]=mod;exec(compile(tree,name,'exec'),mod.__dict__);return mod
@pytest.fixture(scope='module')
def orig_r():return baseline('recover_v18.py')
@pytest.fixture(scope='module')
def orig_m():return baseline('mitobox_v13.py')
@pytest.mark.parametrize('mode',['any','size','complete'])
@pytest.mark.parametrize('taxon',['Procellariiformes','"Homo sapiens" OR Mus NOT Rattus'])
def test_query(orig_r,mode,taxon):assert r.Query()._build_search_term(taxon,15000,mode)==orig_r.DLoopAnnotatorApp._build_search_term(None,taxon,15000,mode)
def test_summary(orig_r):
    rec=fixture_record();a=r.extract_record_summary(rec,{});assert a==orig_r.extract_record_summary(rec,{});assert len(r.COLUMNS)==50 and all(k in a for k in r.COLUMNS)
    assert a['nad4']==1 and a['nad4l']==1 and a['cox1']==1 and a['trnL']==2 and a['rrnS']==1 and a['rrnL']==1 and a['Origem de Replicação']==1 and a['D-loop']==1
    assert a['CDS']==5 and sum(a[k] for k in ['atp6','nad4','nad4l','cox1'])==4 and a['Filo']=='N/A'
def test_parse_and_matrices(orig_m,tmp_path):
    a=[];b=[]
    for i in range(3):
        p=tmp_path/f'fixture{i}.gbk';p.write_bytes(data(i));a.append(m.parse_genbank(p));b.append(orig_m.parse_genbank(p));assert [vars(f) for f in a[-1].features]==[vars(f) for f in b[-1].features];assert a[-1].accession_label==b[-1].accession_label
    assert any(f.crosses_origin and f.parts_count==2 for f in a[0].features)
    genes=m.canonical_gene_list(a);assert genes==orig_m.canonical_gene_list(b)
    for fn in ['build_gene_count_matrix','build_gene_presence_matrix','build_gene_orientation_matrix','build_gene_length_matrices','build_reference_comparison_rows']:
        assert getattr(m,fn)(a,genes)==getattr(orig_m,fn)(b,genes)
    for fn in ['build_gene_adjacency_rows','build_order_pattern_rows','build_group_intersection_rows','signature_for_record','signature_with_orientation_for_record']:
        aa=(a[0],) if fn.startswith('signature') else (a,);bb=(b[0],) if fn.startswith('signature') else (b,);assert getattr(m,fn)(*aa)==getattr(orig_m,fn)(*bb)
    counts=m.build_gene_count_matrix(a,genes);ori=m.build_gene_orientation_matrix(a,genes);lens=m.build_gene_length_matrices(a,genes)[0]
    for fn,args,args2 in [('adjacency_jaccard_distance_matrix',(a,),(b,)),('count_bray_curtis_distance_matrix',(counts,genes),(counts,genes)),('orientation_hamming_distance_matrix',(ori,genes),(ori,genes)),('length_euclidean_distance_matrix',(lens,genes),(lens,genes))]:
        x=getattr(m,fn)(*args);y=getattr(orig_m,fn)(*args2);np.testing.assert_allclose(x,y,atol=1e-8);np.testing.assert_allclose(m.pcoa_coordinates(x),orig_m.pcoa_coordinates(y),atol=1e-8)
    assert m.filter_records_by_gene_selection(a,{'CDS'},{'ATP6'})[0].features[0].label=='ATP6'
class MockNCBI:
    email='fixture@example.invalid'
    def __init__(self,missing=False):self.missing=missing;self.ids=[fixture_record(i).id for i in range(3)];self.calls=[];self.errors=[]
    def esearch(self,**kw):self.query=kw;return io.StringIO('search')
    def read(self,h):return {'IdList':self.ids}
    def efetch(self,**kw):
        self.calls.append(kw);return io.StringIO(''.join(data(i).decode() for i,acc in enumerate(self.ids) if acc in kw['id'] and not(self.missing and i==1)))
def enqueue_direct(kind,cfg):
    j=s.uid();t=s.now()
    with s.db() as c:c.execute('INSERT INTO jobs(id,project,kind,status,config,created,updated) VALUES(?,?,?,?,?,?,?)',(j,'default',kind,'queued',cfg.model_dump_json(),t,t))
    return j
def test_recover_partial_resume_integration():
    j=enqueue_direct('recover',Recover(download=True,download_all_in_one=True,batch_size=2));mock=MockNCBI(True)
    with pytest.raises(Partial):recover_job(claim(),mock)
    assert s.get_job(j)['done']==2 and s.get_job(j)['total']==3
    s.update_job(j,status='queued');mock2=MockNCBI();recover_job(claim(),mock2)
    assert s.get_job(j)['done']==3;assert mock2.calls[0]['id']==[mock2.ids[1]]
    with s.db() as c:rows=[dict(x) for x in c.execute('SELECT * FROM records')]
    assert len(rows)==3
    for row in rows:assert hashlib.sha256(s.object_path(row['sha']).read_bytes()).hexdigest()==row['sha']
    out=s.job_dir(j)/'artifacts';assert len(list(out.rglob('*.gbk')))==6;wb=load_workbook(out/'Reference_Analysis_Summary.xlsx');assert wb.active.max_row==4 and wb.active.max_column==50
    s.update_job(j,status='completed')
    b=enqueue_direct('mitobox',MitoBox(samples=[{'id':x['id'],'order':i+1,'highlight':i==0} for i,x in enumerate(rows)],dpi=72,figure_orientation=True,format_png=True,caption_txt=True,caption_detail=True,analytics=True,analytics_plots=True,analytics_summary_pdf=True,analytics_plot_pdf=False,analytics_plot_png=True))
    run_job(claim());d=s.get_job(b);assert d['status']=='completed',d
    art=s.job_dir(b)/'artifacts';names=[x.name for x in art.rglob('*') if x.is_file()]
    assert any(x.endswith('_nmds.tsv') for x in names),names
    assert any(x.endswith('_pcoa.tsv') for x in names) and any('summary.pdf' in x for x in names)
    assert any(x.endswith('.svg') for x in names) and any(x.endswith('.xlsx') for x in names)
    print('MitoBox generated',len(names),'files:',', '.join(names))
def test_api_upload_project_security():
    with TestClient(app) as c:
        assert c.get('/api/health').status_code==200 and c.get('/api/health',headers={'Host':'evil.example'}).status_code==403
        assert c.post('/api/projects',json={'name':'x'},headers={'Origin':'https://evil.example'}).status_code==403
        assert c.get('/api/defaults').json()['recover']['max_records']==500
        res=c.post('/api/projects/default/import',files=[('files',('../test.gbk',data(),'application/octet-stream')),('files',('x.txt',b'no','text/plain'))]).json();assert res[0]['status']=='importado' and res[1]['status']=='erro';rid=res[0]['id']
        assert c.post('/api/projects/default/import',files={'files':('same.gbk',data())}).json()[0]['status']=='duplicado'
        assert c.get('/api/projects/default/records/'+rid+'/gbk').content==data()
        p=c.post('/api/projects',json={'name':'isolado'}).json()['id'];assert c.get('/api/projects/'+p+'/records').json()==[]
        assert c.post('/api/projects/'+p+'/jobs/mitobox',json={'samples':[{'id':rid,'order':1}]}).status_code==422
        assert c.post('/api/projects/default/jobs/recover',json={}).status_code==422
        assert c.put('/api/credentials',json={'email':'fixture@example.invalid','api_key':'test-secret'}).status_code==200 and 'test-secret' not in c.get('/api/credentials').text
        assert (s.ROOT/'private'/'ncbi.json').stat().st_mode & 0o777==0o600
        j=c.post('/api/projects/default/jobs/mitobox',json={'samples':[{'id':rid,'order':1}],'dpi':72}).json()['id']
        assert c.post('/api/jobs/'+j+'/pause').status_code==200;assert c.get('/api/jobs/'+j).json()['status']=='paused'
        assert c.post('/api/jobs/'+j+'/resume').status_code==200;run_job(claim());assert c.get('/api/jobs/'+j).json()['status']=='completed'
        assert c.get('/api/jobs/'+j+'/artifact/%2e%2e/%2e%2e/private/ncbi.json').status_code==404
        z=zipfile.ZipFile(io.BytesIO(c.get('/api/jobs/'+j+'/zip').content));assert z.testzip() is None and len(z.namelist())>=4
        assert 'test-secret' not in c.get('/api/jobs/'+j).text and c.get('/api/projects/default/backup').status_code==200
def test_limits(orig_m):
    for v in [(10,5,450),(100,100,600),(1,1,72),(7,4,1000)]:assert m.safe_render_dpi(*v)==orig_m.safe_render_dpi(*v)
    assert m.MAX_AUTO_FIGURE_RECORDS==120 and m.MAX_DISTANCE_RECORDS==800 and m.MAX_RENDER_PIXELS==45000000

def test_pubmed_mapping(orig_r,tmp_path,monkeypatch):
    class PubMed:
        email='fixture@example.invalid'
        def efetch(self,**kw):self.ids=kw['id'];return io.StringIO('xml')
        def read(self,h):return {'PubmedArticle':[{'MedlineCitation':{'PMID':'123456','Article':{'ArticleTitle':'Fixture title','Abstract':{'AbstractText':['Fixture abstract']},'AuthorList':[{'LastName':'Fixture','ForeName':'A'}],'Journal':{'ISOAbbreviation':'Test','JournalIssue':{'PubDate':{'Year':'2026'},'Volume':'1','Issue':'2'}},'Pagination':{'MedlinePgn':'1-2'}}}}]}
    a=PubMed();b=PubMed();monkeypatch.setattr(r,'Entrez',a);monkeypatch.setattr(orig_r,'Entrez',b)
    rows=[{'ID':'ZZ1','Espécie':'Fixture A','references':['123456']},{'ID':'ZZ2','Espécie':'Fixture B','references':['123456']}]
    result=r.fetch_and_format_references(rows,a.email);assert result==orig_r.fetch_and_format_references(rows,b.email);assert a.ids==['123456'] and len(result)==2
    import pandas as pd
    p=tmp_path/'pubmed.xlsx';r.write_formatted_excel(pd.DataFrame(result),p,'Referências');assert load_workbook(p).active.max_row==3

def test_cancel_and_retry():
    j=enqueue_direct('recover',Recover());s.update_job(j,command='cancel',status='running')
    from app.science import Interrupted
    with pytest.raises(Interrupted):recover_job(s.get_job(j),MockNCBI())
    assert s.get_job(j)['done']==0

def test_formula_safety(tmp_path):
    import pandas as pd
    p=tmp_path/'recover.xlsx';r.write_formatted_excel(pd.DataFrame([{'Espécie':'=1+1'}]),p);assert load_workbook(p).active['A2'].data_type=='s'
    p=tmp_path/'mitobox.xlsx';m.write_formatted_xlsx(p,{'test':[{'=column':'=1+1'}]});w=load_workbook(p).active;assert w['A1'].data_type=='s' and w['A2'].data_type=='s'

def test_other_image_formats(tmp_path):
    p=tmp_path/'a.gbk';p.write_bytes(data());rec=m.parse_genbank(p)
    paths=m.draw_gene_order_schematic([rec],tmp_path/'fig',formats=['tiff','jpg'],dpi=72)
    from PIL import Image
    assert len(paths)==2
    for p in paths:
        with Image.open(p) as im:im.verify()
