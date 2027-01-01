"""Refinement of the exact alias counterexample across scale, quadrature,
signed-permutation orientations and additional non-axis Beltrami fields."""
from form_compare import *
from fractions import Fraction
from itertools import permutations,product
def rotations():
 for p in permutations(range(3)):
  for signs in product([-1,1],repeat=3):
   R=np.eye(3,dtype=int)[:,list(p)]*np.array(signs)[None,:]
   if round(np.linalg.det(R))==1:yield R
def general(grid,modes,e=None):
 modes=np.array(modes,int);n=np.linalg.norm(modes,axis=1)
 assert np.max(abs(n-n[0]))<1e-12
 if e is None:
  e=[]
  for k in modes:
   axis=np.eye(3)[np.argmin(abs(k))];v=np.cross(k,axis);e.append(v/np.linalg.norm(v))
 e=np.array(e,float)
 f=-np.cross(modes/n[:,None],e);a=np.zeros((3,grid.q.size),complex);find={tuple(k):i for i,k in enumerate(grid.modes.T)}
 for k,e0,f0 in zip(modes,e,f):
  c=(e0-1j*f0)/(2*np.sqrt(len(modes)))
  if k[2]<0:k=-k;c=c.conj()
  a[:,find[tuple(k)]]=c
  if k[2]==0:a[:,find[tuple(-k)]]=c.conj()
 return a,n[0]
def measure(grid,a,nu=1e-5):
 adv,_,an=rhs(grid,a,nu,'adv');rot,_,rn=rhs(grid,a,nu,'rot');dif=adv-rot
 u=grid.real(a);A=grid.gradient(a);q=grid.hat(np.einsum('ij...,ji...->...',A,A));div=1j*np.sum(grid.k*grid.hat(mv(A,u)),axis=0)
 w=grid.curl(a);wd=grid.curl(dif);Gdot=sym(np.einsum('ik,jk,k->ij',w,wd.conj(),grid.weight).real)
 return dict(adv_norm=float(np.sqrt(inner(grid,an,an))),rot_norm=float(np.sqrt(inner(grid,rn,rn))),rhs_defect=float(np.sqrt(inner(grid,dif,dif))),
  poisson_defect=float(np.sqrt(np.sum(grid.weight*abs(q-div)**2))),E_rate_defect=inner(grid,a,dif),Z_rate_defect=inner(grid,grid.q*a,dif),G_rate_defect=float(np.max(abs(Gdot))))
def run(out):
 records=[];family=[];orients=[];D=np.array([[1,1,0],[1,0,1],[0,1,1]]);E=np.array([[0,0,1],[0,1,0],[1,0,0]],float)
 for m in (2,3,4,6,8,12):
  for N in (2*m+1,3*m,3*m+1):
   g=Mesh([N]*3,[1.,1.,1.],limit=np.array([m]*3));a=beltrami(g,m);r=measure(g,a);r.update(m=m,N=N,K=m)
   true=[2*m,m,m];k=[2*m-N,m,m]
   if abs(k[0])<=m:
    dot=sum(x*y for x,y in zip(k,true));q=sum(x*x for x in k);project=[(Fraction(v)-Fraction(dot,q)*w)/24 for v,w in zip(true,k)]
    i={tuple(n):i for i,n in enumerate(g.modes.T)}[tuple(k)];v=rhs(g,a,1e-5,'adv')[2][:,i]
    r['alias_coefficient_theory']=[str(-z) for z in project];r['alias_coefficient_error']=float(np.max(abs(v+1j*np.array([float(z) for z in project]))))
    r['poisson_mode_mismatch_theory']=str(-Fraction(m*N,12))
   records.append(r)
 m=6
 for R in rotations():
  modes=m*D@R.T;e=E@R.T
  for N in (13,19):
   g=Mesh([N]*3,[1.,1.,1.],limit=np.array([m]*3));a,k=general(g,modes,e);r=measure(g,a);r.update(N=N,R=R.tolist(),curl_defect=float(np.sqrt(inner(g,g.curl(a)-k*a,g.curl(a)-k*a))));orients.append(r)
 additional=[('3-4-5',[[3,4,0],[3,0,4],[0,3,4]],4),('all-coordinates',[[1,2,2],[2,1,2],[2,2,1]],2),('all-coordinates-large',[[3,6,6],[6,3,6],[6,6,3]],6)]
 for name,modes,K in additional:
  for N in (2*K+1,3*K,3*K+1):
   g=Mesh([N]*3,[1.,1.,1.],limit=np.array([K]*3));a,k=general(g,modes);r=measure(g,a);r.update(name=name,N=N,K=K,kappa=k,curl_defect=float(np.sqrt(inner(g,g.curl(a)-k*a,g.curl(a)-k*a))));family.append(r)
 Path(out).write_text(json.dumps(dict(scale_records=records,orientation_records=orients,other_fields=family),separators=(',',':'),allow_nan=False))
 print('scale max coefficient err',max(r.get('alias_coefficient_error',0) for r in records),'all input orientations',len(orients),'max padded defects',max(r['rhs_defect'] for r in orients if r['N']==19),'min coarse defects',min(r['rhs_defect'] for r in orients if r['N']==13))
 for r in family:print(r['name'],r['N'],'defect',r['rhs_defect'],'rot',r['rot_norm'],'poisson',r['poisson_defect'])
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--out',required=True);run(**vars(p.parse_args()))
