import contextlib, hashlib, json, os, re, sqlite3, time, uuid
from pathlib import Path
from Bio import SeqIO
from io import StringIO
ROOT=Path(os.environ.get('MITOSCOPE_DATA','/data')).resolve()
ROOT.mkdir(parents=True,exist_ok=True)
def uid(): return uuid.uuid4().hex
def dump(x): return json.dumps(x,ensure_ascii=False,allow_nan=False)
def now():return time.time()
@contextlib.contextmanager
def db():
    c=sqlite3.connect(ROOT/'mitoscope.sqlite',timeout=30); c.row_factory=sqlite3.Row
    try:
        c.execute('PRAGMA foreign_keys=ON'); yield c; c.commit()
    except BaseException:c.rollback();raise
    finally:c.close()
def init():
    with db() as c:
        c.execute('PRAGMA journal_mode=WAL')
        c.executescript('''CREATE TABLE IF NOT EXISTS projects(id TEXT PRIMARY KEY,name TEXT NOT NULL);
        INSERT OR IGNORE INTO projects VALUES('default','Projeto principal');
        CREATE TABLE IF NOT EXISTS records(id TEXT PRIMARY KEY, project TEXT NOT NULL REFERENCES projects(id), accession TEXT, organism TEXT, sha TEXT, filename TEXT, origin TEXT, summary TEXT, created REAL, UNIQUE(project,sha));
        CREATE TABLE IF NOT EXISTS jobs(id TEXT PRIMARY KEY,project TEXT REFERENCES projects(id),kind TEXT,status TEXT,config TEXT,created REAL,updated REAL,total INTEGER DEFAULT 0,done INTEGER DEFAULT 0,message TEXT DEFAULT '',command TEXT DEFAULT '',ids TEXT DEFAULT NULL,heartbeat REAL DEFAULT 0);
        CREATE TABLE IF NOT EXISTS job_records(job TEXT REFERENCES jobs(id),accession TEXT,record TEXT REFERENCES records(id),error TEXT,PRIMARY KEY(job,accession));
        CREATE TABLE IF NOT EXISTS uploads(project TEXT REFERENCES projects(id),sha TEXT,filename TEXT,created REAL,PRIMARY KEY(project,sha));
        CREATE TABLE IF NOT EXISTS upload_records(project TEXT REFERENCES projects(id),upload_sha TEXT,record TEXT REFERENCES records(id),PRIMARY KEY(project,upload_sha,record));
        CREATE TABLE IF NOT EXISTS settings(project TEXT REFERENCES projects(id),key TEXT,value TEXT,PRIMARY KEY(project,key));
        CREATE TABLE IF NOT EXISTS worker_state(id INTEGER PRIMARY KEY CHECK(id=1),heartbeat REAL);
        ''')
    for p in ('objects','jobs','private','uploads'): (ROOT/p).mkdir(exist_ok=True)
    os.chmod(ROOT/'private',0o700)
def safe(s):
    return (re.sub(r'[^\w. -]','_',str(s),flags=re.UNICODE).strip(' .').replace(' ','_')[:120] or 'record')
def atomic(path,data):
    path.parent.mkdir(parents=True,exist_ok=True); tmp=path.with_name(path.name+'.'+uid()+'.tmp'); tmp.write_bytes(data);os.replace(tmp,path)
def object_path(sha): return ROOT/'objects'/sha[:2]/(sha+'.gbk')
def insert_record(project, data, filename, origin, summary=None):
    # A library object corresponds to exactly one GenBank record; multi-record uploads are split explicitly.
    from app.engines import recover
    records=list(SeqIO.parse(StringIO(data.decode('utf-8-sig')), 'genbank'))
    if len(records)!=1 or not len(records[0].seq):raise ValueError('Esperado um registro GenBank não vazio por objeto.')
    rec=records[0];sha=hashlib.sha256(data).hexdigest(); p=object_path(sha)
    if not p.exists():atomic(p,data)
    if summary is None:
        summary=recover.extract_record_summary(rec,{})
        summary['references']=[str(x.pubmed_id) for x in rec.annotations.get('references',[]) if getattr(x,'pubmed_id',None)]
    with db() as c:
        rid=uid(); cur=c.execute('INSERT OR IGNORE INTO records VALUES(?,?,?,?,?,?,?,?,?)',(rid,project,rec.id,rec.annotations.get('organism',rec.id),sha,safe(filename),origin,dump(summary),now()))
        created=bool(cur.rowcount)
        if not created and origin=='NCBI':
            c.execute("UPDATE records SET summary=?,origin=CASE WHEN origin='upload' THEN 'upload+NCBI' ELSE origin END WHERE project=? AND sha=?",(dump(summary),project,sha))
        row=c.execute('SELECT * FROM records WHERE project=? AND sha=?',(project,sha)).fetchone()
        return dict(row),created

def credentials():
    p=ROOT/'private'/'ncbi.json'
    return json.loads(p.read_text()) if p.exists() else {}
def save_credentials(v):
    p=ROOT/'private'/'ncbi.json'; temp=p.with_name(uid()+'.tmp');fd=os.open(temp,os.O_WRONLY|os.O_CREAT|os.O_EXCL,0o600)
    with os.fdopen(fd,'w') as f: f.write(dump(v))
    os.replace(temp,p)
def update_job(j,**fields):
    fields['updated']=now()
    with db() as c:c.execute('UPDATE jobs SET '+','.join(k+'=?' for k in fields)+' WHERE id=?',(*fields.values(),j))
def get_job(j):
    with db() as c:
        r=c.execute('SELECT * FROM jobs WHERE id=?',(j,)).fetchone()
        return dict(r) if r else None
def job_dir(j):return ROOT/'jobs'/j
