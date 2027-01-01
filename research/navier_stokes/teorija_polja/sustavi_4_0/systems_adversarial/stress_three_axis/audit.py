import numpy as np,json
from pathlib import Path
from stress import Grid
D=Path(__file__).parent
def embed(a,g):
 n=a.shape[-1];ks=(np.fft.fftfreq(n)*n).round().astype(int)
 k=np.arange(-g.K,g.K+1);k=k[abs(k)<=n//2]
 b=np.zeros((3,g.N,g.N,g.N),complex)
 b[:,k[:,None,None]%g.N,k[None,:,None]%g.N,k[None,None,:]%g.N]=a[:,k[:,None,None]%n,k[None,:,None]%n,k[None,None,:]%n]
 return b
def measure(a,N,K):
 g=Grid(N,K);v=embed(a,g);u=g.real(v);w=g.real(g.curl(v));A=np.stack([g.real(1j*g.k[j]*v) for j in range(3)],axis=1)
 S=(A+A.swapaxes(0,1))/2
 q=g.hat(np.einsum('ijxyz,jixyz->xyz',A,A));adv=g.adv(u,v);qdiv=1j*np.sum(g.k*adv,axis=0)
 H=np.stack([g.real(-g.k[i]*g.k[j]*g.inv*q) for i in range(3) for j in range(3)]).reshape(3,3,N,N,N)
 M=-np.mean(w[:,None]*H*w[None,:],axis=(2,3,4))
 r=g.rhs(v,'adv',1e-5);rr=g.rhs(v,'rot',1e-5)
 return dict(N=N,K=K,q_mismatch=float(np.linalg.norm((q-qdiv)*g.mask)),pressure_axis=M.sum(axis=1).tolist(),pressure_mixed=M.tolist(),pressure_Pdot=float(M.sum()),stretch_P=float(np.mean(np.sum(w*np.einsum('ijxyz,jxyz->ixyz',S,w),axis=0))),adv_injection=float(np.real(np.vdot(v,r))+1e-5*np.sum(g.k2*abs(v)**2)),rot_injection=float(np.real(np.vdot(v,rr))+1e-5*np.sum(g.k2*abs(v)**2)),rhs_diff=float(np.linalg.norm(r-rr)),adv=r,rot=rr)
def audit():
 d=json.load(open(D/'k5_n37_rot.json'));a=np.load(D/'k5_n37_rot.npz')['states'];out=[]
 for i in [0,5,10,11,12,16]:
  s=a[i];row=d['rows'][i];vals=[measure(s,n,12) for n in (25,37,49)]
  ref=vals[-1]['rot']
  for v in vals:
   for form in ('adv','rot'):
    err=embed(v.pop(form),Grid(49,12))-ref
    v[form+'_ref_error']=float(np.linalg.norm(err)/np.linalg.norm(ref))
    v[form+'_axis_error']=(np.sqrt(np.sum(abs(err)**2,axis=(1,2,3)))/np.linalg.norm(ref)).tolist()
  out.append(dict(t=row['t'],Z=row['Z'],rows=vals))
 (D/'same_state_audit.json').write_text(json.dumps(out,indent=1))
if __name__=='__main__':audit()
