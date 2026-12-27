import subprocess,sys,hashlib,zipfile,io,json,numpy as np
raw=subprocess.check_output(['curl','-fsSL','--retry','2','--max-time','240',sys.argv[1]])
z=zipfile.ZipFile(io.BytesIO(raw))
out={'zip_sha':hashlib.sha256(raw).hexdigest(),'size':len(raw),'files':z.namelist(),'sha':{}}
for n in z.namelist():
 if n.endswith('/'): continue
 out['sha'][n]=hashlib.sha256(z.read(n)).hexdigest()
 if n.endswith(('.json','.csv','SHA256SUMS')): out[n]=z.read(n).decode()
 if n.endswith('.npz'):
  a=np.load(io.BytesIO(z.read(n)),allow_pickle=False)
  out['npz']={k:a[k].item() if a[k].size==1 else [list(a[k].shape),str(a[k].dtype)] for k in a.files}
print(json.dumps(out))