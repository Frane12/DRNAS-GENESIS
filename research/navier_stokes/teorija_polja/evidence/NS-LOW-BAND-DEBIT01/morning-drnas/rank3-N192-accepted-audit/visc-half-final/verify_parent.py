
import zipfile,hashlib,io,json,sys,numpy as np
p=next(x for x in json.load(open(sys.argv[1])) if x['id']==17756418944)
path=sys.argv[2];sha=lambda b:hashlib.sha256(b).hexdigest()
assert sha(open(path,'rb').read())==p['zip_sha256']
with zipfile.ZipFile(path) as z:
 assert z.testzip() is None
 assert all(sha(z.read(f))==h for f,h in p['manifest'].items())
 b=z.read(p['accepted_checkpoint_path']);assert sha(b)==p['accepted_checkpoint_sha256']
 with np.load(io.BytesIO(b),allow_pickle=False) as d:
  meta={k:d[k].item() for k in ['n','cut','t','nu','J','E_loss','E0']}
 assert meta['t']==.08 and meta['n']==96 and meta['nu']==.05
 print(json.dumps(dict(parent_artifact=p['id'],zip_sha256=p['zip_sha256'],checkpoint_sha256=p['accepted_checkpoint_sha256'],file_checks=len(p['manifest']),CRC='PASS',metadata=meta),separators=(',',':')))
