import os
from pathlib import Path
from playwright.sync_api import sync_playwright
import json, tempfile, threading
from http.server import ThreadingHTTPServer, SimpleHTTPRequestHandler
server=ThreadingHTTPServer(('127.0.0.1',0),SimpleHTTPRequestHandler)
threading.Thread(target=server.serve_forever,daemon=True).start()
with sync_playwright() as p:
 b=p.chromium.launch(executable_path=os.environ.get('CHROMIUM_PATH'),args=['--no-sandbox'])
 page=b.new_page(viewport={'width':1280,'height':900},accept_downloads=True)
 errors=[];page.on('pageerror',lambda e:errors.append(str(e)));page.on('dialog',lambda d:d.accept())
 page.goto(f'http://127.0.0.1:{server.server_port}/index.html')
 page.click('#demo');assert '701 points' in page.locator('#status').inner_text()
 page.select_option('#baseline','linear');page.click('#apply');page.click('#peaks');assert page.locator('#results tr').count()==3
 page.click('#integrate');assert 'Signed area' in page.locator('#area').inner_text()
 page.select_option('#baseline','als');page.click('#apply');assert 'ALS:' in page.locator('#fit').inner_text()
 for id,name in [('export','processed-spectrum.csv'),('figure','spectrum.png'),('report','spectralab-project.json')]:
    with page.expect_download() as d:page.click('#'+id)
    assert d.value.suggested_filename==name
 page.click('#save');page.reload();page.click('#restore');assert page.locator('#records option').count()==1
 files=[{'name':f'sample{i}.csv','mimeType':'text/csv','buffer':('x,y\n'+'\n'.join(f'{j},{(j+i)**2+i*j**3}' for j in range(5))).encode()} for i in range(4)]
 page.locator('#file').set_input_files(files);page.wait_for_function("document.querySelector('#records').options.length===5")
 for i in range(4):
    value=page.locator('#records option').nth(i+1).get_attribute('value');page.select_option('#records',value);page.select_option('#modality','UV-Vis');page.fill('#unit','nm');page.fill('#intensity','absorbance');page.fill('#conditions','protocol A')
    if i==3:page.select_option('#role','reference');page.fill('#provenance','Synthetic test fixture only')
    page.click('#metaSave')
 page.select_option('#records',page.locator('#records option').nth(1).get_attribute('value'))
 page.click('#batch');assert '3 compatible' in page.locator('#status').inner_text()
 page.select_option('#reference',index=1);page.click('#compare');assert 'confirm compatibility' in page.locator('#comparison').inner_text()
 page.check('#compatible');page.click('#compare');assert 'Pearson r' in page.locator('#comparison').inner_text()
 page.check('#multiConfirm');page.click('#pca');assert '3 spectra' in page.locator('#multiStatus').inner_text(),page.locator('#multiStatus').inner_text()
 with page.expect_download() as d:page.click('#multiExport')
 assert d.value.suggested_filename=='multivariate.json'
 with page.expect_download() as d:page.click('#report')
 path=d.value.path();data=json.loads(path.read_text());assert len(data['records'])==5
 page.locator('#open').set_input_files({'name':'project.json','mimeType':'application/json','buffer':json.dumps(data).encode()});page.wait_for_function("document.querySelector('#status').textContent.includes('restored')")
 assert page.locator('#records option').count()==5
 page.locator('#open').set_input_files({'name':'invalid.json','mimeType':'application/json','buffer':b'{"version":"0.5","records":[]}'})
 page.wait_for_function("document.querySelector('#status').textContent.includes('Invalid')");assert page.locator('#records option').count()==5
 page.set_viewport_size({'width':390,'height':844});assert page.evaluate('document.documentElement.scrollWidth <= innerWidth')
 assert not errors,errors
 print('Chromium HTTP: import, metadata, batch, linear/ALS, peaks, integration, CSV/PNG/JSON, local reload, reference guard and comparison, PCA/clustering, project roundtrip, invalid import atomicity, mobile overflow, no uncaught errors: passed')
 b.close()
server.shutdown()
