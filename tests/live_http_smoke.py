"""Real HTTP and independent worker processes; no Docker or external network."""
import os,sys,time,tempfile,subprocess,pathlib,importlib.util,zipfile,io
import httpx
BASE=pathlib.Path(__file__).resolve().parents[1];os.chdir(BASE);sys.path.insert(0,str(BASE))
with tempfile.TemporaryDirectory(prefix='mitoscope-http-') as temp:
    env=dict(os.environ,MITOSCOPE_DATA=temp,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1');os.environ['MITOSCOPE_DATA']=temp
    spec=importlib.util.spec_from_file_location('fixture',BASE/'tests/test_mitoscope.py');f=importlib.util.module_from_spec(spec);spec.loader.exec_module(f)
    with open(BASE/'docs/http-services.txt','w') as log:
        api=subprocess.Popen([sys.executable,'-m','uvicorn','app.api:app','--host','127.0.0.1','--port','18082','--no-access-log'],env=env,stdout=log,stderr=log)
        def start_worker():return subprocess.Popen([sys.executable,'-m','app.worker'],env=env,stdout=log,stderr=log)
        worker=start_worker();client=httpx.Client(base_url='http://127.0.0.1:18082',timeout=10,trust_env=False)
        def wait(predicate,seconds=30):
            end=time.monotonic()+seconds
            while time.monotonic()<end:
                try:
                    v=predicate()
                    if v:return v
                except (httpx.HTTPError,KeyError,ValueError):pass
                time.sleep(.1)
            raise AssertionError('Timeout')
        try:
            wait(lambda:client.get('/api/health').json()['worker']=='ready')
            for path in ['/','/app.js','/style.css']:assert client.get(path).status_code==200
            files=[('files',(f'SYNTHETIC_{i}.gbk',f.data(i),'application/octet-stream')) for i in range(3)]
            results=client.post('/api/projects/default/import',files=files).json();assert all(x['status']=='importado' for x in results)
            cfg={'samples':[{'id':r['id'],'order':i+1} for i,r in enumerate(results)],'dpi':72,'format_png':True,'analytics':True,'analytics_plots':True,'analytics_summary_pdf':True}
            j=client.post('/api/projects/default/jobs/mitobox',json=cfg).json()['id']
            detail=lambda:client.get('/api/jobs/'+j).json()
            wait(lambda:detail()['status']=='running');worker.kill();worker.wait(timeout=10);assert detail()['status']=='running'
            worker=start_worker();wait(lambda:detail()['status']=='paused');assert client.post('/api/jobs/'+j+'/resume').status_code==200
            def terminal():
                v=detail();return v if v['status'] in ('completed','failed','partial') else None
            x=wait(terminal,60);assert x['status']=='completed',x['message'];assert len(x['artifacts'])>=40
            png=next(a['path'] for a in x['artifacts'] if a['path'].endswith('.png') and '01_FIGURE_STANDARD' in a['path'])
            p=client.get('/api/jobs/'+j+'/preview/'+png);assert p.status_code==200 and p.content[:8]==b'\x89PNG\r\n\x1a\n'
            z=zipfile.ZipFile(io.BytesIO(client.get('/api/jobs/'+j+'/zip').content));assert z.testzip() is None
            # Persisted data remain intact after process restart, not just object fixture.
            worker.terminate();worker.wait(timeout=10);worker=start_worker();wait(lambda:client.get('/api/health').json()['worker']=='ready');assert detail()['status']=='completed';assert len(client.get('/api/projects/default/records').json())==3
            print('PASS: real HTTP API and worker, 3 synthetic GBK, abrupt SIGKILL during MitoBox, worker restart => paused, resume => completed,',len(z.namelist()),'artifacts, PNG preview, valid ZIP and persistent records.')
        finally:
            client.close()
            for proc in (api,worker):
                if proc.poll() is None:proc.terminate()
            for proc in (api,worker):
                try:proc.wait(timeout=5)
                except subprocess.TimeoutExpired:proc.kill();proc.wait()
