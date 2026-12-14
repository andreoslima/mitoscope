import io,json,re,zipfile, tempfile,os,hashlib,shutil
from pathlib import Path
from fastapi import FastAPI,HTTPException,UploadFile,File,Request
from fastapi.responses import FileResponse,JSONResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel,Field,ValidationError
from Bio import SeqIO
from app import store as s
from app.config import Recover,MitoBox
from app.engines import mitobox as m,recover as r
from app.science import sample_record
from starlette.background import BackgroundTask
from contextlib import asynccontextmanager
@asynccontextmanager
async def lifespan(app):s.init();yield
app=FastAPI(title='MitoScope',version='1.0.0-rc.1',lifespan=lifespan,docs_url=None,redoc_url=None,openapi_url=None)
@app.middleware('http')
async def local(request:Request,call_next):
    # Host and Origin check prevents browser DNS rebinding and cross-site form submission.
    host=request.headers.get('host','').split(':')[0].lower();origin=request.headers.get('origin')
    if host not in ('localhost','127.0.0.1','testserver','api'):return JSONResponse({'detail':'Host não autorizado'},403)
    if origin and origin not in ('http://'+request.headers.get('host',''),'https://'+request.headers.get('host','')):return JSONResponse({'detail':'Origem não autorizada'},403)
    if request.method not in ('GET','HEAD','OPTIONS') and request.headers.get('sec-fetch-site')=='cross-site':return JSONResponse({'detail':'Origem não autorizada'},403)
    if int(request.headers.get('content-length','0') or 0)>220*1024*1024:return JSONResponse({'detail':'Limite de 220 MiB por requisição'},413)
    res=await call_next(request);res.headers['X-Content-Type-Options']='nosniff';res.headers['Referrer-Policy']='no-referrer';res.headers['Cache-Control']='no-store';res.headers['Content-Security-Policy']="default-src 'self'; script-src 'self'; style-src 'self'; img-src 'self' data:; object-src 'none'; frame-ancestors 'none'; base-uri 'none'";return res

def project(p):
    with s.db() as c:
        if not c.execute('SELECT 1 FROM projects WHERE id=?',(p,)).fetchone():raise HTTPException(404,'Projeto não encontrado')
def job(j):
    if not re.fullmatch('[a-f0-9]{32}',j):raise HTTPException(404)
    x=s.get_job(j)
    if not x:raise HTTPException(404,'Execução não encontrada')
    return x
@app.get('/api/health')
def health():
    with s.db() as c:r0=c.execute('SELECT heartbeat FROM worker_state WHERE id=1').fetchone()
    alive=bool(r0 and s.now()-r0[0]<15);return {'api':'ready','worker':'ready' if alive else 'offline','version':'1.0.0-rc.1'}
@app.get('/api/defaults')
def defaults():return {'recover':Recover().model_dump(),'mitobox':MitoBox().model_dump(),'columns':r.COLUMNS,'genes':m.ANCHOR_PRIORITY}
@app.get('/api/projects')
def projects():
    with s.db() as c:return [dict(x) for x in c.execute('SELECT * FROM projects ORDER BY name')]
class Project(BaseModel):name:str=Field(min_length=1,max_length=100)
@app.post('/api/projects')
def create_project(v:Project):
    p=s.uid()
    with s.db() as c:c.execute('INSERT INTO projects VALUES(?,?)',(p,v.name))
    return {'id':p,'name':v.name}
class Credentials(BaseModel):email:str=Field(max_length=254);api_key:str=Field('',max_length=200)
@app.get('/api/credentials')
def get_credentials():
    v=s.credentials();return {'configured':bool(v.get('email')),'key_configured':bool(v.get('api_key'))}
@app.put('/api/credentials')
def set_credentials(v:Credentials):
    if not re.fullmatch(r'[^\s@]+@[^\s@]+\.[^\s@]+',v.email) or v.email.endswith('@exemplo.com'):raise HTTPException(422,'E-mail válido obrigatório')
    s.save_credentials(v.model_dump());return get_credentials()
@app.get('/api/projects/{p}/records')
def records(p:str):
    project(p)
    with s.db() as c:rows=[dict(x) for x in c.execute('SELECT * FROM records WHERE project=? ORDER BY created',(p,))]
    for row in rows:row['summary']=json.loads(row['summary'])
    return rows
@app.post('/api/projects/{p}/import')
async def upload(p:str,files:list[UploadFile]=File(...)):
    project(p);results=[];total=0
    if len(files)>300:raise HTTPException(413,'Máximo 300 arquivos por lote')
    for f in files:
        name=Path((f.filename or '').replace('\\','/')).name
        try:
            if Path(name).suffix.lower() not in m.GBK_EXTENSIONS:raise ValueError('Extensão GenBank inválida')
            data=await f.read(20*1024*1024+1);total+=len(data)
            if len(data)>20*1024*1024 or total>200*1024*1024:raise ValueError('Limite de importação excedido')
            text=data.decode('utf-8-sig');blocks=re.findall(r'(?ms)^LOCUS[ \t].*?^//[ \t]*(?:\r?\n|$)',text)
            if not blocks or len(blocks)!=len(re.findall(r'(?m)^LOCUS[ \t]',text)):raise ValueError('Arquivo GenBank vazio ou incompleto')
            recs=[SeqIO.read(io.StringIO(block),'genbank') for block in blocks]
            upload_sha=hashlib.sha256(data).hexdigest();source=s.ROOT/'uploads'/(upload_sha+'.gbk')
            if not source.exists():s.atomic(source,data)
            with s.db() as c:c.execute('INSERT OR IGNORE INTO uploads VALUES(?,?,?,?)',(p,upload_sha,s.safe(name),s.now()))
            for i,rec in enumerate(recs):
                raw=data if len(recs)==1 else blocks[i].encode('utf-8')
                row,created=s.insert_record(p,raw,name if len(recs)==1 else s.safe(rec.id)+'.gbk','upload')
                with s.db() as c:c.execute('INSERT OR IGNORE INTO upload_records VALUES(?,?,?)',(p,upload_sha,row['id']))
                results.append({'file':name,'id':row['id'],'accession':row['accession'],'status':'importado' if created else 'duplicado'})
        except Exception as e:results.append({'file':name,'status':'erro','message':str(e)[:300]})
        finally:await f.close()
    return results
@app.get('/api/projects/{p}/records/{rid}/gbk')
def gbk(p:str,rid:str):
    with s.db() as c:row=c.execute('SELECT * FROM records WHERE project=? AND id=?',(p,rid)).fetchone()
    if not row:raise HTTPException(404)
    return FileResponse(s.object_path(row['sha']),filename=row['filename'],media_type='application/octet-stream')
@app.get('/api/projects/{p}/genes')
def genes(p:str):
    project(p);out=set()
    with s.db() as c:rows=list(c.execute('SELECT * FROM records WHERE project=?',(p,)))
    for row in rows:
        try:out.update(f.label for f in sample_record(row).features)
        except ValueError:pass
    return sorted(out)
@app.get('/api/projects/{p}/settings/{kind}')
def settings(p:str,kind:str):
    project(p)
    if kind not in ('recover','mitobox'):raise HTTPException(404)
    with s.db() as c:row=c.execute('SELECT value FROM settings WHERE project=? AND key=?',(p,kind)).fetchone()
    return json.loads(row[0]) if row else (Recover() if kind=='recover' else MitoBox()).model_dump()
@app.put('/api/projects/{p}/settings/{kind}')
def save_settings(p:str,kind:str,payload:dict):
    project(p)
    if kind not in ('recover','mitobox'):raise HTTPException(404)
    try:v=(Recover if kind=='recover' else MitoBox).model_validate(payload)
    except ValidationError as e:raise HTTPException(422,json.loads(e.json(include_input=False)))
    with s.db() as c:c.execute('INSERT OR REPLACE INTO settings VALUES(?,?,?)',(p,kind,v.model_dump_json()))
    return {'saved':True}
@app.post('/api/projects/{p}/jobs/{kind}')
def enqueue(p:str,kind:str,payload:dict):
    project(p)
    if kind not in ('recover','mitobox'):raise HTTPException(404)
    try:v=(Recover if kind=='recover' else MitoBox).model_validate(payload)
    except ValidationError as e:raise HTTPException(422,json.loads(e.json(include_input=False)))
    if kind=='recover' and not s.credentials().get('email'):raise HTTPException(422,'Configure o e-mail NCBI no Sistema')
    if kind=='mitobox':
        if not v.samples:raise HTTPException(422,'Selecione amostras')
        with s.db() as c:ids={x[0] for x in c.execute('SELECT id FROM records WHERE project=?',(p,))}
        if len({x.id for x in v.samples})!=len(v.samples) or any(x.id not in ids for x in v.samples):raise HTTPException(422,'Amostra duplicada ou de outro projeto')
        if (v.figure_standard or v.figure_orientation) and sum(x.selected for x in v.samples)>120 and not v.confirm_large:raise HTTPException(422,'Confirme figura acima de 120 amostras')
    j=s.uid();t=s.now()
    with s.db() as c:c.execute('INSERT INTO jobs(id,project,kind,status,config,created,updated) VALUES(?,?,?,?,?,?,?)',(j,p,kind,'queued',v.model_dump_json(),t,t));c.execute('INSERT OR REPLACE INTO settings VALUES(?,?,?)',(p,kind,v.model_dump_json()))
    return {'id':j}
@app.get('/api/projects/{p}/jobs')
def jobs(p:str):
    project(p)
    with s.db() as c:return [dict(x) for x in c.execute('SELECT id,kind,status,created,updated,total,done,message,command,heartbeat FROM jobs WHERE project=? ORDER BY created DESC',(p,))]
@app.get('/api/jobs/{j}')
def detail(j:str):
    x=job(j);out=s.job_dir(j)/'artifacts';x['config']=json.loads(x['config']);x['ids']=json.loads(x['ids']) if x['ids'] else None
    x['artifacts']=[{'path':str(p.relative_to(out)),'bytes':p.stat().st_size} for p in sorted(out.rglob('*')) if p.is_file()] if x['status'] not in ('running','queued') else []
    with s.db() as c:x['records']=[dict(y) for y in c.execute('SELECT accession,record,error FROM job_records WHERE job=? ORDER BY accession',(j,))]
    return x
@app.post('/api/jobs/{j}/{action}')
def action(j:str,action:str):
    x=job(j)
    with s.db() as c:
        c.execute('BEGIN IMMEDIATE');x=dict(c.execute('SELECT * FROM jobs WHERE id=?',(j,)).fetchone());st=x['status']
        if action in ('pause','cancel') and st=='running':c.execute('UPDATE jobs SET command=? WHERE id=?',(action,j))
        elif action in ('pause','cancel') and st=='queued':c.execute('UPDATE jobs SET status=? WHERE id=?',('paused' if action=='pause' else 'cancelled',j))
        elif action=='resume' and st in ('paused','partial','failed','cancelled'):c.execute("UPDATE jobs SET status='queued',command='' WHERE id=?",(j,))
        else:raise HTTPException(409,'Ação não disponível para este estado')
    return {'ok':True}
@app.get('/api/jobs/{j}/artifact/{path:path}')
def artifact(j:str,path:str):
    x=job(j);base=s.job_dir(j)/'artifacts';p=(base/path).resolve()
    if x['status'] in ('running','queued') or not p.is_relative_to(base.resolve()) or not p.is_file():raise HTTPException(404)
    return FileResponse(p,filename=p.name,media_type='application/octet-stream')
@app.get('/api/jobs/{j}/preview/{path:path}')
def preview(j:str,path:str):
    x=job(j);base=s.job_dir(j)/'artifacts';p=(base/path).resolve()
    formats={'.png':'image/png','.jpg':'image/jpeg','.svg':'image/svg+xml'}
    if x['kind']!='mitobox' or x['status'] in ('running','queued') or not p.is_relative_to(base.resolve()) or not p.is_file() or p.suffix.lower() not in formats:raise HTTPException(404)
    return FileResponse(p,media_type=formats[p.suffix.lower()])
@app.get('/api/jobs/{j}/zip')
def archive(j:str):
    x=job(j);base=s.job_dir(j)/'artifacts'
    if x['status'] in ('running','queued') or not base.is_dir():raise HTTPException(409)
    fd,tmp=tempfile.mkstemp(suffix='.zip');os.close(fd)
    with zipfile.ZipFile(tmp,'w',zipfile.ZIP_DEFLATED) as z:
        for p in base.rglob('*'):
            if p.is_file():z.write(p,str(p.relative_to(base)))
    return FileResponse(tmp,filename=f'MitoScope_{j}.zip',background=BackgroundTask(os.unlink,tmp))
@app.get('/api/projects/{p}/backup')
def backup(p:str):
    project(p);fd,tmp=tempfile.mkstemp(suffix='.zip');os.close(fd)
    with zipfile.ZipFile(tmp,'w',zipfile.ZIP_DEFLATED) as z:
        for row in records(p):z.write(s.object_path(row['sha']),f"GenBank/{row['id']}_{row['filename']}")
        z.writestr('records.json',s.dump(records(p)))
        with s.db() as c:
            uploads=[dict(x) for x in c.execute('SELECT * FROM uploads WHERE project=?',(p,))]
            links=[dict(x) for x in c.execute('SELECT * FROM upload_records WHERE project=?',(p,))]
        for row in uploads:z.write(s.ROOT/'uploads'/(row['sha']+'.gbk'),f"Originals/{row['sha']}_{row['filename']}")
        z.writestr('upload_provenance.json',s.dump({'uploads':uploads,'links':links}))
        for kind in ('recover','mitobox'):z.writestr(kind+'_settings.json',s.dump(settings(p,kind)))
    return FileResponse(tmp,filename='MitoScope_project_export.zip',background=BackgroundTask(os.unlink,tmp))
app.mount('/',StaticFiles(directory=Path(__file__).parent/'web',html=True),name='web')
