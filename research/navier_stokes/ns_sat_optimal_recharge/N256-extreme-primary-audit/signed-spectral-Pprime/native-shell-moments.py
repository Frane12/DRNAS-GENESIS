import numpy as np,zipfile,io,json,hashlib,sys
path=sys.argv[1] if len(sys.argv)>1 else 'n192_artifact_audit/17764305825.zip';prefix='low-primary/'
edges=np.array([0,1,2,4,8,16,32,64,128,256,512],float)
out=[]
with zipfile.ZipFile(path) as z:
 for name,sha in [('source_anchor.npz','b3ebb7973fe258454057e7a995e957193e911425712f0c916136de57be689c2f'),('segment_00_accepted.npz','c4044b4f24b3102588c094886e6064f4397c41dafc7b44b6c1d13a959092e2df')]:
  ck=z.read(prefix+name);assert hashlib.sha256(ck).hexdigest()==sha
  with np.load(io.BytesIO(ck),allow_pickle=False) as a:
   u=a['u'];n=int(a['n']);K=int(a['cut']);nu=float(a['nu']);t=float(a['t'])
  del ck
  k=np.fft.fftfreq(n,1/n).round();kz=np.fft.rfftfreq(n,1/n).round();w=np.where((kz==0)|(kz==n/2),1.,2.)[None,:]
  W=np.zeros(len(edges)-1);A=W.copy();Z=W.copy();E=W.copy()
  for i,x in enumerate(k):
   q2=x*x+k[:,None]**2+kz[None,:]**2;p=np.sum(np.abs(u[:,i])**2,axis=0)*w
   s=np.searchsorted(edges**2,q2,side='right')-1
   for acc,power in [(W,3),(A,2),(Z,1),(E,0)]:acc+=np.bincount(s.ravel(),weights=(p*q2**power).ravel(),minlength=len(edges)-1)
  out.append(dict(t=t,sha=sha,nu=nu,shells=[dict(k_min=edges[i],k_max_exclusive=edges[i+1],E=float(E[i])/2,Z=float(Z[i]),A=float(A[i]),W=float(W[i])) for i in range(len(edges)-1)]))
print(json.dumps(out))
