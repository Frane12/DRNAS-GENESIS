"""Full 3DNS phase-zero amplitude scan, no imposed evolution or reset.
Joint covariance, exact disjoint high band and transverse phase primitives saved.
"""
from jojo_disjoint import *
def run(N,dt,T,nu,eps,out):
 n=np.array(N);lens=np.sqrt([3.,2.,6.]);kn=np.array(np.meshgrid(*[np.rint(np.fft.fftfreq(x,1/x)) for x in n],indexing='ij'));k=kn*lens[:,None,None,None];q=np.sum(k*k,0);K=(n-1)//3;mask=np.all(abs(kn)<=K[:,None,None,None],axis=0);edge=mask&np.any(abs(kn)>=.8*K[:,None,None,None],axis=0)
 a=ic('pre_oblique',n,eps,1.,k,q,mask,4);hi=q>=16;phase=np.meshgrid(*[2*np.pi*np.arange(h)/h for h in n],indexing='ij');axes=[tuple(l for l in range(3) if l!=d) for d in range(3)]
 def rv(x):return np.fft.ifftn(x,axes=(-2,-1),norm='forward')
 def p1(x,d):return np.take(x,1,axis=d+1)
 def f(a):return physics.rhs(a,k,q,mask,nu)
 rows=[];R=f(a)
 for i in range(round(T/dt)+1):
  w=1j*physics.cross(k,a);wh=w[:,hi];G=np.real(wh@wh.conj().T)/2
  H=np.zeros((3,3,2));M=H.copy()
  for d,lst in enumerate(axes):
   fh=p1(a,d);ff=rv(fh)
   for j,l in enumerate(lst):
    freq=p1(kn[l][None],d);cs=np.cos(p1(phase[l][None],d));fy=rv(1j*freq*fh)
    H[:,d,j]=np.mean(cs*np.imag(np.conj(ff)*fy),axis=(-2,-1));M[:,d,j]=np.mean(cs*cs*abs(ff)**2,axis=(-2,-1))
  z=float(np.sum(abs(w)**2)/2);rows.append(dict(t=i*dt,E=float(np.sum(abs(a)**2)/2),Z=z,Zhigh=float(np.trace(G)),G=G.tolist(),H=H.tolist(),M=M.tolist(),tail=float(np.sum(abs(w[:,edge])**2)/(2*z))))
  if i==round(T/dt):break
  b=f(a+dt*R/2);c=f(a+dt*b/2);d=f(a+dt*c);a=physics.project(a+dt*(R+2*b+2*c+d)/6,k,q,mask);R=f(a)
 x=dict(N=N,dt=dt,T=T,nu=nu,eps=eps,max_tail=max(r['tail'] for r in rows),rows=rows);Path(out).write_text(json.dumps(x,separators=(',',':'),allow_nan=False))
 t=np.array([r['t'] for r in rows]);beta=np.array([np.array(r['H'])[2,0,0]/np.array(r['M'])[2,0,0] for r in rows]);z=np.array([r['Zhigh'] for r in rows]);i=np.where(beta<0)[0][0];theta=beta[i-1]/(beta[i-1]-beta[i]);print(eps,N,'phase_zero',t[i-1]+theta*dt,'estimated Zhigh',z[i-1]+theta*(z[i]-z[i-1]),'tail',x['max_tail'],flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',type=int,nargs=3,default=[18,192,18]);p.add_argument('--dt',type=float,default=.02);p.add_argument('--T',type=float,default=2.34);p.add_argument('--nu',type=float,default=.0005);p.add_argument('--eps',type=float,default=.002);p.add_argument('--out',required=True);a=p.parse_args();run(a.N,a.dt,a.T,a.nu,a.eps,a.out)
