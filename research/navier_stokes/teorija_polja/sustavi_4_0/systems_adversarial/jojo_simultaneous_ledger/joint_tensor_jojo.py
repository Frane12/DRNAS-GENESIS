"""Simultaneous kinetic/vorticity covariance budget with one common shell price."""
from jojo_disjoint import *
def run(N,dt,T,nu,eps,out):
 n=np.array(N);lens=np.sqrt([3.,2.,6.]);kn=np.array(np.meshgrid(*[np.rint(np.fft.fftfreq(x,1/x)) for x in n],indexing='ij'));k=kn*lens[:,None,None,None];q=np.sum(k*k,0);mask=np.all(abs(kn)<=((n-1)//3)[:,None,None,None],axis=0)
 a=ic('pre_oblique',n,eps,1.,k,q,mask,4);cuts=[0,2,4,6,8,10,12];bm=np.array([(q>=c*c)&(q<cuts[i+1]**2)&mask if i+1<len(cuts) else (q>=c*c)&mask for i,c in enumerate(cuts)])
 Cz=np.sqrt(np.array([q[b].sum() for b in bm]));Ce=np.sqrt(np.array([(1/q[b&(q>0)]).sum() for b in bm]));assert np.all(Cz>0)&np.all(Ce>0)
 sym=lambda x:(x+x.swapaxes(-1,-2))/2
 def gram(X,Y):return np.array([np.real(X[:,b]@Y[:,b].conj().T) for b in bm])
 def values(a):
  R=physics.rhs(a,k,q,mask,nu);w=1j*physics.cross(k,a);Nlin=R+nu*q*a;nw=1j*physics.cross(k,Nlin)
  G=np.array([gram(a,a)/2,gram(w,w)/2]);Pi=np.array([sym(gram(Nlin,a)),sym(gram(nw,w))]);D=nu*np.array([sym(gram(a*q,a)),sym(gram(w*q,w))])
  E,Z=np.trace(G,axis1=-1,axis2=-2).sum(1);ev=np.linalg.eigvalsh(Pi);norm=np.sum(abs(ev),axis=-1)/np.array([Ce,Cz])
  common=np.maximum(norm[0],norm[1]);ratio=np.linalg.norm(common)/(2*np.sqrt(2*E)*Z)
  # pressure is in Nlin. Recover its full E covariance work independently.
  A=physics.inv(1j*a[:,None]*k[None]);qq=physics.fft(np.einsum('ij...,ji...->...',A,A))*mask;qq[0,0,0]=0
  pp=-1j*k*qq/np.where(q,q,1);pr=sym(gram(pp,a));return R,G,Pi,D,common,ratio,float(E),float(Z),pr
 R,G,Pi,D,common,ratio,E,Z,pr=values(a);G0=G.copy();E0=E;Cpi=np.zeros_like(G);Cd=Cpi.copy();Cpr=np.zeros_like(pr);Cn=np.zeros(7);rows=[];mx=np.zeros(2);mr=0.;pressure_trace=0.
 for i in range(round(T/dt)+1):
  mx=np.maximum(mx,np.max(abs(G-G0-Cpi+Cd),axis=(1,2,3)));mr=max(mr,ratio);pressure_trace=max(pressure_trace,np.max(abs(np.trace(pr,axis1=-1,axis2=-2))))
  rows.append(dict(t=i*dt,E=E,Z=Z,G=G.tolist(),Pi=Pi.tolist(),D=D.tolist(),cumPi=Cpi.tolist(),cumD=Cd.tolist(),pressure=pr.tolist(),cum_pressure=Cpr.tolist(),cum_joint=Cn.tolist(),ratio=ratio))
  if i==round(T/dt):break
  b=values(a+dt*R/2);c=values(a+dt*b[0]/2);d=values(a+dt*c[0])
  for val,idx,v in [(Cpi,2,Pi),(Cd,3,D),(Cn,4,common),(Cpr,8,pr)]:val+=dt*(v+2*b[idx]+2*c[idx]+d[idx])/6
  mr=max(mr,b[5],c[5],d[5]);a=physics.project(a+dt*(R+2*b[0]+2*c[0]+d[0])/6,k,q,mask);R,G,Pi,D,common,ratio,E,Z,pr=values(a)
  if i%100==99:print(i*dt,mx,mr,flush=True)
 budget=2*np.sqrt(2)/(3*nu)*(E0**1.5-E**1.5)
 x=dict(N=N,dt=dt,T=T,nu=nu,eps=eps,cuts=cuts,Ce=Ce.tolist(),Cz=Cz.tolist(),max_tensor_closure=mx.tolist(),max_all_stage_ratio=mr,joint_nuclear_ratio=float(np.linalg.norm(Cn)/budget),energy_budget=budget,pressure_trace=pressure_trace,rows=rows)
 Path(out).write_text(json.dumps(x,separators=(',',':'),allow_nan=False));print('DONE',mx,mr,x['joint_nuclear_ratio'],pressure_trace,flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',type=int,nargs=3,default=[12,128,12]);p.add_argument('--dt',type=float,default=.01);p.add_argument('--T',type=float,default=5);p.add_argument('--nu',type=float,default=.0005);p.add_argument('--eps',type=float,default=.002);p.add_argument('--out',required=True);a=p.parse_args();run(a.N,a.dt,a.T,a.nu,a.eps,a.out)
