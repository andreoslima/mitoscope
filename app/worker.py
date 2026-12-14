import fcntl, threading,time,sys,traceback,hashlib,json
from app import store as s
from app.science import recover_job,mitobox_job,Interrupted,Partial

def claim():
    with s.db() as c:
        c.execute('BEGIN IMMEDIATE');r=c.execute("SELECT * FROM jobs WHERE status='queued' ORDER BY created LIMIT 1").fetchone()
        if r:
            c.execute("UPDATE jobs SET status='running',heartbeat=?,updated=?,command='',message='Iniciando' WHERE id=?",(s.now(),s.now(),r['id']));return dict(r)
def manifest(job):
    out=s.job_dir(job['id'])/'artifacts'
    if not out.is_dir():return
    items=[]
    for p in sorted(out.rglob('*')):
        if p.is_file() and p.name!='MANIFESTO_ARTEFATOS.json':
            with p.open('rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
            items.append({'path':str(p.relative_to(out)),'sha256':sha,'bytes':p.stat().st_size,'type':p.suffix.lstrip('.')})
    s.atomic(out/'MANIFESTO_ARTEFATOS.json',s.dump({'build':'1.0.0-rc.1','job':job['id'],'motor':job['kind'],'configuration':json.loads(job['config']),'artifacts':items}).encode())

def run_job(job):
    j=job['id'];stop=threading.Event()
    def beat():
        while not stop.wait(2):
            with s.db() as c:c.execute('UPDATE jobs SET heartbeat=? WHERE id=?',(s.now(),j));c.execute('INSERT OR REPLACE INTO worker_state VALUES(1,?)',(s.now(),))
    t=threading.Thread(target=beat,daemon=True);t.start()
    try:
        (recover_job if job['kind']=='recover' else mitobox_job)(job)
        manifest(job); current=s.get_job(j);cmd=current['command'];s.update_job(j,status={'pause':'paused','cancel':'cancelled'}.get(cmd,'completed'),message=(('Concluído: '+str(current['done'])+' acessos recuperados') if job['kind']=='recover' else 'Concluído') if not cmd else 'Interrompido',command='')
    except Interrupted as e:s.update_job(j,status='paused' if str(e)=='pause' else 'cancelled',message='Interrompido; resultados preservados',command='')
    except Partial as e:
        try:manifest(job)
        except Exception:pass
        s.update_job(j,status='partial',message=str(e),command='')
    except Exception as e:
        # Do not log request URLs or credentials. Local errors from validated MitoBox can be shown.
        message=str(e)[:1200] if job['kind']=='mitobox' or isinstance(e,ValueError) else type(e).__name__
        s.update_job(j,status='failed',message=message,command='');print(f'{j}: {type(e).__name__}',flush=True)
    finally:stop.set();t.join()
def main():
    s.init();lock=open(s.ROOT/'private'/'worker.lock','a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    with s.db() as c:c.execute("UPDATE jobs SET status='paused',command='',message='Interrompido por reinício; retome para continuar' WHERE status='running'")
    while True:
        with s.db() as c:c.execute('INSERT OR REPLACE INTO worker_state VALUES(1,?)',(s.now(),))
        job=claim()
        if job:run_job(job)
        else:time.sleep(.8)
if __name__=='__main__':main()
