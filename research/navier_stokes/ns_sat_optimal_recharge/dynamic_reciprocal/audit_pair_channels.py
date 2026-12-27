import json,sys
from pathlib import Path
import numpy as np, scipy.fft as fft
from evolve import Grid,embed,initial,cross

def ph(k,u,sgn):
 k=np.array(k,dtype=float);r=np.linalg.norm(k);return .5*(u-k*np.dot(k,u)/r**2+sgn*1j*np.cross(k,u)/r)
def val(u,k): return u[(slice(None),)+tuple(np.asarray(k)%u.shape[-1])]
def channel(u,p,q):
 p=np.array(p);q=np.array(q);a=-p;bb=-q;c=p+q
 alpha=np.linalg.norm(a);beta=-np.linalg.norm(bb);xi=alpha;zeta=beta
 A=ph(a,val(u,a),1);B=ph(bb,val(u,bb),-1);P=ph(p,val(u,p),1);Q=ph(q,val(u,q),-1)
 X=np.cross(A,B);Y=np.cross(P,Q);o=[]
 for sig in (-1,1):
  gamma=sig*np.linalg.norm(c);F1=(alpha-gamma)*(beta-gamma);F2=(xi-gamma)*(zeta-gamma);G=np.dot(X,ph(c,Y,sig));x=(alpha-beta)*(xi-zeta)*G*F1;y=(alpha-beta)*(xi-zeta)*G*F2
  o.append(dict(sigma=sig,forward=float(x.real),reciprocal=float(y.real),imag=float((x+y).imag)))
 return dict(c=c.tolist(),helicity=o,total=float(sum(x['forward']+x['reciprocal'] for x in o)))
def audit(g,u,cut,t,label):
 h=Grid(fft.next_fast_len(4*cut+2));u=embed(u,g,h);a=h.k2*u;v=h.inv(u);om=h.inv(h.curl(u));ar=h.inv(a);b=h.nonlinear(u);adj=h.fwd(cross(om,ar))+h.curl(h.fwd(cross(ar,v)));d=np.sum((np.conj(b)*(h.k2*b+adj)).real,axis=0); ch=[]
 for p,q in [((3,0,0),(0,4,0)),((3,0,0),(0,-4,0))]:
  x=channel(u,p,q);c=np.array(x['c']);x['full_diagonal_pair_output']=float(d[tuple(c%h.n)]+d[tuple(-c%h.n)]);ch.append(x)
 return dict(label=label,t=t,channels=ch,initial_pair_channels=sum(x['total'] for x in ch),full_Pprime_N=float(d.sum()))
if __name__=='__main__':
 g=Grid(32);u=initial(g);out=[audit(g,u,9,0,'initial')]
 # base with two conjugate pairs only: verifies exact normalization against full output, not merely sign.
 u=initial(g);u[:,3,4,0]=0;u[:,-3,-4,0]=0;u[:,0,0,2]=0;u[:,0,0,-2]=0
 base=audit(g,u,9,0,'base-two-pairs');assert abs(base['initial_pair_channels']-base['full_Pprime_N'])<1e-8;out.append(base)
 for x in sys.argv[1:]:
  a=np.load(x);g=Grid(int(a['n']));out.append(audit(g,a['u'],int(a['cut']),float(a['t']),x))
 print(json.dumps(out,indent=2))
