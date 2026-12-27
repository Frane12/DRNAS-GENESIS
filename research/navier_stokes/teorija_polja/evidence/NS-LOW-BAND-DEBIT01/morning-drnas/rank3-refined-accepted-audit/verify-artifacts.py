import sys,json,hashlib,zipfile,io,subprocess
for meta in json.loads(sys.argv[1]):
 raw=subprocess.check_output(['curl','-fsSL','--retry','2','--max-time','120',meta['url']])
 assert len(raw)==meta['bytes'] and hashlib.sha256(raw).hexdigest()==meta['sha'],meta['id']
 with zipfile.ZipFile(io.BytesIO(raw)) as z:
  names=[x for x in z.namelist() if not x.endswith('/')]
  mf=next(x for x in names if x.endswith('SHA256SUMS'))
  prefix=mf.rsplit('/',1)[0]+'/' if '/' in mf else '';manifest={}
  for line in z.read(mf).decode().splitlines():
   dig,name=line.split(None,1);name=name.lstrip('*').removeprefix('./');manifest[prefix+name]=dig
  assert set(manifest)==set(names)-{mf},(meta['id'],set(manifest)^set(names))
  for name,dig in manifest.items():
   with z.open(name) as f:assert hashlib.file_digest(f,'sha256').hexdigest()==dig,(meta['id'],name)
  texts={n:z.read(n).decode() for n in names if n.endswith(('.json','.csv','.txt','.log')) and z.getinfo(n).file_size<1000000}
  print(json.dumps(dict(id=meta['id'],name=meta['name'],sha=meta['sha'],bytes=len(raw),manifest=manifest,files=names,sizes={n:z.getinfo(n).file_size for n in names},texts=texts)),flush=True)
