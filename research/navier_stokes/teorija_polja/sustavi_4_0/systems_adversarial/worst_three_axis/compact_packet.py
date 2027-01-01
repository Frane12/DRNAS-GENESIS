"""One exact conceptual R3 compact solenoidal packet curl(χ A) built from a
trigonometric vector potential. Periodic sampled projections on expanded
boxes approximate that common initial datum; neither box is R3."""
from worst3d import *
from scipy.special import expit
def build(ic,baseN,box,r0,r1,out):
 d=np.load(ic);old=d['a'];oldm=d['modes'];m=json.loads(str(d['meta']));center=np.array(m['marker']);N=round(baseN*box);g=Mesh([N]*3,[1/box]*3)
 assert int(box)==box
 idx={tuple(k):i for i,k in enumerate(g.modes.T)};a=np.zeros((3,g.q.size),complex)
 for j,k in enumerate(oldm.T):
  if np.max(abs(old[:,j]))<=1e-14:continue
  i=idx.get(tuple(np.rint(k*box).astype(int)))
  if i is None:raise ValueError('initial mode omitted')
  a[:,i]=old[:,j]*np.exp(1j*k@center)
 a=g.project(a);vpot=1j*cross(g.k,a)*g.invq
 u=g.real(a);A=g.real(vpot)
 x=g.phase/g.lens[:,None,None,None];x-=g.period[:,None,None,None]*np.rint(x/g.period[:,None,None,None])
 r=np.sqrt(np.sum(x*x,axis=0));s=(r-r0)/(r1-r0);chi=np.ones(g.shape);chi[s>=1]=0;mid=(s>0)&(s<1);ss=s[mid];F=expit(-1/ss+1/(1-ss));chi[mid]=1-F
 derivative=np.zeros_like(r);derivative[mid]=-F*(1-F)*(1/ss**2+1/(1-ss)**2)/(r1-r0)
 grad=x*np.divide(derivative,r,out=np.zeros_like(r),where=r>0)
 raw=chi*u+cross(grad,A);hat=g.hat(raw);a=g.project(hat);a[:,g.q==0]=0
 E,Z=moments(g,a);volume=float(np.prod(g.period));s=Stage(g,a,1e-5)
 err=np.sqrt(np.mean(np.sum((g.real(a)-raw)**2,axis=0))/np.mean(np.sum(raw*raw,axis=0)))
 meta=dict(kind='compact_R3_embedding',parent=Path(ic).name,baseN=baseN,box=box,r0=r0,r1=r1,volume=volume,physical_E=E*volume,physical_Z=Z*volume,physical_P=P_value(g,s)*volume,relative_initial_projection_error=err,marker=[0.,0.,0.],center=center.tolist(),E=E,Z=Z,P=P_value(g,s),cov=covariance(g,a))
 save_ic(out,g,a,meta);print(out,meta,flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--ic',required=True);p.add_argument('--baseN',type=int,default=64);p.add_argument('--box',type=float,required=True);p.add_argument('--r0',type=float,default=.55);p.add_argument('--r1',type=float,default=1.5);p.add_argument('--out',required=True);build(**vars(p.parse_args()))
