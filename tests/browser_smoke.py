"""Real Chromium + API process + worker, synthetic test data only."""
import os,sys,time,tempfile,subprocess,urllib.request, pathlib, importlib.util
from playwright.sync_api import sync_playwright
BASE=pathlib.Path(__file__).resolve().parents[1];os.chdir(BASE);sys.path.insert(0,str(BASE))
# Fixture source imported with test-only storage path.
with tempfile.TemporaryDirectory(prefix='mitoscope-browser-') as temp:
    env=dict(os.environ,MITOSCOPE_DATA=temp,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    os.environ['MITOSCOPE_DATA']=temp
    spec=importlib.util.spec_from_file_location('fixture',BASE/'tests/test_mitoscope.py');f=importlib.util.module_from_spec(spec);spec.loader.exec_module(f)
    screenshot=BASE/'docs'/'screenshots';screenshot.mkdir(exist_ok=True)
    gb=pathlib.Path(temp)/'SYNTHETIC_fixture.gbk';gb.write_bytes(f.data())
    log=open(BASE/'docs/browser-services.txt','w')
    api=subprocess.Popen([sys.executable,'-m','uvicorn','app.api:app','--host','127.0.0.1','--port','18081','--no-access-log'],env=env,stdout=log,stderr=log)
    worker=subprocess.Popen([sys.executable,'-m','app.worker'],env=env,stdout=log,stderr=log)
    try:
        for _ in range(100):
            try:
                if b'"worker":"ready"' in urllib.request.urlopen('http://127.0.0.1:18081/api/health',timeout=1).read():break
            except Exception:pass
            time.sleep(.2)
        else:raise RuntimeError('Serviços não disponíveis')
        with sync_playwright() as pw:
            browser=pw.chromium.launch(executable_path='/usr/bin/chromium',headless=True,args=['--no-sandbox'])
            page=browser.new_page(viewport={'width':1440,'height':900});errors=[];page.on('pageerror',lambda err:errors.append(str(err)))
            page.goto('http://127.0.0.1:18081/');page.get_by_role('heading',name='Recover',exact=True).wait_for();page.get_by_role('button',name='Iniciar recuperação').wait_for();page.screenshot(path=str(screenshot/'01_recover_desktop.png'))
            page.get_by_role('button',name='Banco de mitogenomas').click();page.get_by_role('heading',name='Banco de mitogenomas').wait_for();page.locator('input[type=file]').first.set_input_files(str(gb));page.get_by_role('button',name='Importar arquivos').click();page.get_by_text('ZZ123450.1',exact=True).wait_for();page.screenshot(path=str(screenshot/'02_banco_fixture.png'))
            page.get_by_role('checkbox',name='Selecionar ZZ123450.1').check();page.get_by_role('button',name='Enviar ao MitoBox').click();page.get_by_role('heading',name='MitoBox',exact=True).wait_for();page.get_by_role('button',name='Gerar figuras e análises').wait_for();page.screenshot(path=str(screenshot/'03_mitobox_desktop.png'))
            page.get_by_text('DPI',exact=True).locator('input').fill('72');page.get_by_text('Figura orientada',exact=True).click();page.get_by_text('PNG',exact=True).first.click();page.get_by_role('button',name='Gerar figuras e análises').click();page.get_by_text('Concluída',exact=True).wait_for(timeout=30000);page.get_by_text('Baixar ZIP de resultados',exact=True).wait_for();page.locator('img.preview').wait_for();page.wait_for_function('document.querySelector("img.preview").naturalWidth > 0');page.screenshot(path=str(screenshot/'04_execucao_e_resultado.png'))
            # Stop and restart worker, verify persistent state and readiness.
            worker.terminate();worker.wait(timeout=10);worker=subprocess.Popen([sys.executable,'-m','app.worker'],env=env,stdout=log,stderr=log)
            page.reload();page.get_by_role('heading',name='Recover',exact=True).wait_for();page.get_by_role('button',name='Execuções',exact=False).first.click();page.get_by_text('Concluída',exact=True).wait_for()
            page.set_viewport_size({'width':390,'height':844});page.get_by_role('button',name='Menu',exact=True).click();page.get_by_role('button',name='Recover').click();page.get_by_role('heading',name='Recover',exact=True).wait_for();page.screenshot(path=str(screenshot/'05_recover_mobile.png'))
            page.get_by_role('button',name='Alternar tema').click();page.screenshot(path=str(screenshot/'06_recover_mobile_dark.png'))
            assert not errors,errors
            print('PASS: Chromium desktop + 390px, upload fixture, seleção, MitoBox, worker real, ZIP e preview, reinício, tema. 6 screenshots. Sem erros JS.')
            browser.close()
    finally:
        for proc in [api,worker]:
            if proc.poll() is None:proc.terminate()
        for proc in [api,worker]:
            try:proc.wait(timeout=5)
            except subprocess.TimeoutExpired:proc.kill();proc.wait()
        log.close()
