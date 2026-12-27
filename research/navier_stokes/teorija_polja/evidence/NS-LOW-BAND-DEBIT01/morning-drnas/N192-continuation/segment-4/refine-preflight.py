"""No new integration. Verify one eligible N192 anchor and exact Fourier embedding into N256."""
import hashlib,sys,json
import numpy as np
from pathlib import Path
src=Path(sys.argv[1])
expected='c5e15a3e02652813351771ee3e4b97658879764c10cf2cde9d59a45b9ec75bf8'
with src.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==expected
with np.load(src,allow_pickle=False) as ck:
 h=ck['h'];n=int(ck['n']);t=float(ck['t']);nu=float(ck['nu']);M=float(ck['M']);m=int(ck['m'])
assert n==192 and t==2.8 and nu==.00265 and m==1
K=63;N=256;Knew=N//3-1
q=np.zeros((3,N,N,N//2+1),complex)
for x,X in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(N-K,N))]:
 for y,Y in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(N-K,N))]:
  q[:,X,Y,:K+1]=h[:,x,y,:K+1]*(N/n)**3
def diag(h,K):
 n=h.shape[1];k=np.fft.fftfreq(n)*n; z=np.fft.rfftfreq(n)*n
 k2=k[:,None,None]**2+k[None,:,None]**2+z[None,None,:]**2
 e=np.sum(abs(h)**2,axis=0)*np.where((z==0)|(z==n/2),1,2);w=k2*e;d=k2*w;hi=k2>(.8*K)**2
 mask=(abs(k[:,None,None])<=K)&(abs(k[None,:,None])<=K)&(abs(z[None,None,:])<=K)
 div=k[:,None,None]*h[0]+k[None,:,None]*h[1]+z[None,None,:]*h[2]
 return dict(n=n,K=K,E=.5*e.sum()/n**6,Z=.5*w.sum()/n**6,D=nu*d.sum()/n**6,tail_Z=w[hi].sum()/w.sum(),tail_D=d[hi].sum()/d.sum(),mask_leak=np.linalg.norm(h[:,~mask])/np.linalg.norm(h),relative_divergence=np.linalg.norm(div)/np.linalg.norm(h))
old=diag(h,K);new=diag(q,Knew)
assert old['tail_D']<.05 and old['tail_Z']<.01 and new['mask_leak']==0
diff={x:abs(old[x]-new[x])/old[x] for x in ('E','Z','D')}
assert max(diff.values())<2e-13
print(json.dumps(dict(source=str(src.name),source_sha256=expected,t=t,old=old,embedded=new,relative_invariant_error=diff,estimated_peak_mib=5004.16796875*(N/n)**3,old_modes_only=True),indent=2))
