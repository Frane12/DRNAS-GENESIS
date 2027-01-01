"""Objective 3x3 covariance ledger, simultaneous nuclear/positive-part budget.
Every native RK4 stage for the same pre-sheared full 3DNS path.
"""
from jojo_disjoint import *
def run(N,dt,T,nu,eps,out):
 n=np.array(N);lens=np.sqrt([3.,2.,6.]);kn=np.array(np.meshgrid(*[np.rint(np.fft.fftfreq(x,1/x)) for x in n],indexing='ij'));k=kn*lens[:,None,None,None];q=np.sum(k*k,0);mask=np.all(abs(kn)<=((n-1)//3)[:,None,None,None],axis=0)
 a=ic('pre_oblique',n,eps,1.,k,q,mask,4);cuts=[0,2,4,6,8,10,12];bm=np.array([(q>=c*c)&(q<cuts[i+1]**2)&mask if i+1<len(cuts) else (q>=c*c)&mask for i,c in enumerate(cuts)])
 C=np.sqrt(np.array([q[b].sum() for b in bm]));assert np.all(C>0)
 sym=lambda x:(x+x.swapaxes(-1,-2))/2
 def gram(X,Y):return np.array([np.real(X[:,b]@Y[:,b].conj().T) for b in bm])
 def values(a):
  R=physics.rhs(a,k,q,mask,nu);w=1j*physics.cross(k,a);nw=1j*physics.cross(k,R+nu*q*a)
  G=gram(w,w)/2;Pi=sym(gram(nw,w));D=nu*sym(gram(w*q,w))
  E=float(np.sum(abs(a)**2)/2);Z=float(np.trace(G,axis1=-1,axis2=-2).sum())
  ev=np.linalg.eigvalsh(Pi);norm=np.sum(abs(ev),axis=1);positive=np.maximum(ev,0).sum(axis=1)
  rhs=2*np.sqrt(2*E)*Z;ratio=np.linalg.norm(norm/C)/rhs
  return R,G,Pi,D,positive,norm,ratio,E,Z
 R,G,Pi,D,p,norm,ratio,E,Z=values(a);G0=G.copy();E0=E;Cpi=np.zeros_like(G);Cd=Cpi.copy();Cp=np.zeros(7);Cn=Cp.copy();rows=[];mx=0.;mr=0.
 for i in range(round(T/dt)+1):
  mx=max(mx,float(np.max(abs(G-G0-Cpi+Cd))));mr=max(mr,ratio)
  rows.append(dict(t=i*dt,E=E,Z=Z,G=G.tolist(),Pi=Pi.tolist(),D=D.tolist(),cumPi=Cpi.tolist(),cumD=Cd.tolist(),cum_positive=Cp.tolist(),cum_nuclear=Cn.tolist(),ratio=ratio))
  if i==round(T/dt):break
  b=values(a+dt*R/2);c=values(a+dt*b[0]/2);d=values(a+dt*c[0])
  for val,idx in [(Cpi,2),(Cd,3),(Cp,4),(Cn,5)]:val+=dt*([Pi,D,p,norm][idx-2]+2*b[idx]+2*c[idx]+d[idx])/6
  mr=max(mr,b[6],c[6],d[6]);a=physics.project(a+dt*(R+2*b[0]+2*c[0]+d[0])/6,k,q,mask);R,G,Pi,D,p,norm,ratio,E,Z=values(a)
  if i%100==99:print(i*dt,mx,mr,flush=True)
 budget=2*np.sqrt(2)/(3*nu)*(E0**1.5-E**1.5)
 x=dict(N=N,dt=dt,T=T,nu=nu,eps=eps,cuts=cuts,C=C.tolist(),max_tensor_closure=mx,max_all_stage_ratio=mr,joint_positive_ratio=float(np.linalg.norm(Cp/C)/budget),joint_nuclear_ratio=float(np.linalg.norm(Cn/C)/budget),energy_budget=budget,rows=rows)
 Path(out).write_text(json.dumps(x,separators=(',',':'),allow_nan=False));print('DONE',mx,mr,x['joint_positive_ratio'],x['joint_nuclear_ratio'],flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',type=int,nargs=3,default=[12,128,12]);p.add_argument('--dt',type=float,default=.01);p.add_argument('--T',type=float,default=5);p.add_argument('--nu',type=float,default=.0005);p.add_argument('--eps',type=float,default=.002);p.add_argument('--out',required=True);a=p.parse_args();run(a.N,a.dt,a.T,a.nu,a.eps,a.out)
