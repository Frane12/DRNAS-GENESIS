import numpy as np,zipfile,io,json,hashlib,csv,math
path=__import__('sys').argv[1] if len(__import__('sys').argv)>1 else 'n192_artifact_audit/17764305825.zip';prefix='low-primary/'
with open(path,'rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()=='cedcd737f5a52cbe7c48b7235f07e6e75fb041bd486c6f85962191d7e1a68040'
out=[]
with zipfile.ZipFile(path) as z:
 rows=list(csv.DictReader(io.StringIO(z.read(prefix+'segment_00.csv').decode())))
 for key,sha in [('source_anchor.npz','b3ebb7973fe258454057e7a995e957193e911425712f0c916136de57be689c2f'),('segment_00_accepted.npz','c4044b4f24b3102588c094886e6064f4397c41dafc7b44b6c1d13a959092e2df')]:
  ck=z.read(prefix+key);assert hashlib.sha256(ck).hexdigest()==sha
  with np.load(io.BytesIO(ck),allow_pickle=False) as a:
   u=a['u'];n=int(a['n']);cut=int(a['cut']);nu=float(a['nu']);t=float(a['t'])
  del ck
  k=np.fft.fftfreq(n,1/n).round();kz=np.fft.rfftfreq(n,1/n).round()
  herm=np.where((kz==0)|(kz==n/2),1.,2.)[None,:]
  W=Wcurl=Z=A=E=leak=0.
  for i,x in enumerate(k):
   q2=x*x+k[:,None]**2+kz[None,:]**2
   p=np.sum(np.abs(u[:,i])**2,axis=0)*herm
   om=np.array([k[:,None]*u[2,i]-kz[None,:]*u[1,i],kz[None,:]*u[0,i]-x*u[2,i],x*u[1,i]-k[:,None]*u[0,i]])
   q=np.sum(np.abs(om)**2,axis=0)*herm
   W+=float(np.sum(p*q2**3));Wcurl+=float(np.sum(q*q2**2));Z+=float(np.sum(p*q2));A+=float(np.sum(p*q2*q2));E+=float(np.sum(p))/2
   mask=(abs(x)<=cut)&(np.abs(k[:,None])<=cut)&(kz[None,:]<=cut)
   leak+=float(np.sum(p,where=~mask))
  del u
  row=next(r for r in rows if abs(float(r['t'])-t)<1e-12);assert row['gate_pass']=='True'
  assert abs(W-Wcurl)<1e-11*W and abs(A-float(row['A']))<1e-9*A and abs(Z-float(row['Z']))<1e-9*Z
  v=float(row['Pprime_visc']);Dp=float(row['Dprime']);T1=-v/(2*nu);T2=T1-Dp/(2*nu)-nu*W
  sv=-4*nu*T1+2*nu*T2+2*nu**2*W
  out.append(dict(t=t,n=n,cut=cut,sha=sha,nu=nu,E=E,Z=Z,A=A,W=W,Wcurl=Wcurl,W_rel_residual=(W-Wcurl)/W,support_leak=leak,T1_inferred=T1,T2_inferred=T2,T1_minus_T2=T1-T2,T1_plus_T2=T1+T2,terms={'-4nuT1':-4*nu*T1,'2nuT2':2*nu*T2,'2nu2W':2*nu**2*W},Hprime_visc=sv,replay_Pprime_visc_minus_Dprime=v-Dp,residual=sv-(v-Dp),Pprime_visc=v,Dprime=Dp,Hprime=float(row['Hprime']),strain=float(row['Pprime_strain']),pressure=float(row['Pprime_pressure'])))
print(json.dumps(out))
