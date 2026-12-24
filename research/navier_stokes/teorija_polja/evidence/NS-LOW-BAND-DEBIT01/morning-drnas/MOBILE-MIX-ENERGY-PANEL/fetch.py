import json,subprocess,hashlib,concurrent.futures,zipfile
from pathlib import Path
assets=[(r['tag_name'],a) for r in json.load(open('releases.json')) if r['tag_name'] in ('zadt','zadotsona','zadom') for a in r['assets'] if a['name'].endswith('.zip')]
def fetch(pair):
 tag,a=pair;p=Path(a['name'])
 if not p.exists() or p.stat().st_size!=a['size']:
  subprocess.run(['curl','-fLsS','--retry','2','--max-time','180',a['browser_download_url'],'-o',str(p)],check=True)
 digest=hashlib.file_digest(p.open('rb'),'sha256').hexdigest()
 assert 'sha256:'+digest==a['digest']
 with zipfile.ZipFile(p) as z:
  print(tag,a['name'],digest,[(x.filename,x.file_size) for x in z.infolist()],flush=True)
 return dict(tag=tag,name=p.name,sha256=digest,bytes=p.stat().st_size,url=a['browser_download_url'])
with concurrent.futures.ThreadPoolExecutor(3) as pool:
 x=list(pool.map(fetch,assets))
print(json.dumps(x))
Path('verified_assets.json').write_text(json.dumps(x,indent=2))
