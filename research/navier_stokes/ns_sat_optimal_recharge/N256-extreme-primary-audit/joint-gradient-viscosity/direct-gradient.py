"""Same accepted fields, direct cubic gradient contractions. No dynamics.
Native periodic mean is exactly alias-free for cubic integrals since 3K<n.
Floating point verification only. T1=X+2Y, T2=Y+U.
"""
import numpy as np,scipy.fft as fft,zipfile,io,json,hashlib,sys,resource
path=sys.argv[2] if len(sys.argv)>2 else 'n192_artifact_audit/17764305825.zip';prefix='low-primary/'
tags={'.10':('source_anchor.npz','b3ebb7973fe258454057e7a995e957193e911425712f0c916136de57be689c2f'),'.11':('segment_00_accepted.npz','c4044b4f24b3102588c094886e6064f4397c41dafc7b44b6c1d13a959092e2df')}
def read(tag):
 name,sha=tags[tag]
 with zipfile.ZipFile(path) as z:
  ck=z.read(prefix+name);assert hashlib.sha256(ck).hexdigest()==sha
  with np.load(io.BytesIO(ck),allow_pickle=False) as a:
   h=a['u'];n=int(a['n']);K=int(a['cut']);nu=float(a['nu']);t=float(a['t'])
 del ck
 assert 3*K<n
 k=np.fft.fftfreq(n,1/n).round();kz=np.fft.rfftfreq(n,1/n).round()
 ks=[k[:,None,None],k[None,:,None],kz[None,None,:]]
 def inv(a):return fft.irfftn(a,s=(n,)*3,norm='forward',workers=1)
 wh=[1j*(ks[(i+1)%3]*h[(i+2)%3]-ks[(i+2)%3]*h[(i+1)%3]) for i in range(3)]
 w=[inv(x) for x in wh]
 du=[[inv(1j*ks[j]*h[i]) for j in range(3)] for i in range(3)]
 dw=[[inv(1j*ks[j]*wh[i]) for j in range(3)] for i in range(3)]
 del wh
 X=U=0.
 for a in range(0,n,8):
  s=slice(a,min(a+8,n))
  for k0 in range(3):
   for i in range(3):
    for j in range(3):
     X+=.5*float(np.sum(dw[i][k0][s]*(du[i][j][s]+du[j][i][s])*dw[j][k0][s]))/n**3
     U+=float(np.sum(dw[i][k0][s]*du[j][k0][s]*dw[i][j][s]))/n**3
 del du
 Y=0.
 for k0 in range(3):
  for i in range(3):
   for j in range(i,3):
    ds=inv(-.5*ks[k0]*(ks[j]*h[i]+ks[i]*h[j]))
    for a in range(0,n,8):
     s=slice(a,min(a+8,n));v=dw[i][k0][s]*w[j][s]
     if i!=j:v+=dw[j][k0][s]*w[i][s]
     Y+=float(np.sum(ds[s]*v))/n**3
    del ds
 return dict(t=t,n=n,cut=K,nu=nu,sha=sha,X=X,Y=Y,U=U,T1=X+2*Y,T2=Y+U,non_normal=X+Y-U,peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
if __name__=='__main__':print(json.dumps(read(sys.argv[1])),flush=True)
