"""Full pressure/viscous material force vectors, componentwise Newton and
unsteady Bernoulli budgets on the *same* native 3DNS path.
Exact trigonometric interpolation at Lagrangian labels, explicit Galerkin residual.
"""
from jojo_disjoint import *
from scipy.fft import fftn,ifftn
def run(N,dt,T,nu,eps,out):
 n=np.array(N);lens=np.sqrt([3.,2.,6.]);kn=np.array(np.meshgrid(*[np.rint(np.fft.fftfreq(x,1/x)) for x in n],indexing='ij'));k=kn*lens[:,None,None,None];q=np.sum(k*k,0);L=(n-1)//3;mask=np.all(abs(kn)<=L[:,None,None,None],axis=0)
 # M >4K in every axis, exact quadratic products of retained modes.
 m=4*L+3;freq=[np.rint(np.fft.fftfreq(h,1/h)) for h in m];Kn=np.array(np.meshgrid(*freq,indexing='ij'));K=Kn*lens[:,None,None,None];Q=np.sum(K*K,0);idx=np.ix_(*[np.rint(np.fft.fftfreq(x,1/x)).astype(int)%y for x,y in zip(n,m)]);axes=(-3,-2,-1)
 def pad(a):
  x=np.zeros(a.shape[:-3]+tuple(m),complex)
  # Native input may contain zero omitted modes. N can exceed padded M for tiny axes? m>=n here.
  x[(...,)+idx]=a;return x
 def inv(x):return ifftn(x,axes=axes,norm='forward').real
 def fft(x):return fftn(x,axes=axes,norm='forward')
 def grad(x):return inv(1j*x[:,None]*K[None])
 def mv(A,u):return np.einsum('ij...,j...->i...',A,u)
 def dot(u,v):return np.sum(u*v,0)
 def ev(x,p):
  e=[np.exp(1j*p[:,l,None]*freq[l][None,:]) for l in range(3)]
  return np.einsum('pi,pj,pk,...ijk->p...',e[0],e[1],e[2],x,optimize=True).real
 phase=np.array(np.meshgrid(*[2*np.pi*np.arange(h)/h for h in m],indexing='ij'))
 weights=[np.ones(tuple(m))]+[np.prod([(1+s*np.cos(phase[l]))/2 for l,s in enumerate(sig)],axis=0) for sig in [(a,b,c) for a in [-1,1] for b in [-1,1] for c in [-1,1]]]
 # Fixed material particles, no moving-selector substitution.
 p=np.array([(x,y,z) for x in [.2,1.7] for y in [.3,1.6,3.0,4.6] for z in [.4,2.1]])
 a=ic('pre_oblique',n,eps,1.,k,q,mask,4)
 def step(a,p,details=False):
  R=physics.rhs(a,k,q,mask,nu);U=pad(a);Ut=pad(R);A=grad(U);At=grad(Ut)
  ph=fft(np.einsum('ij...,ji...->...',A,A))/np.where(Q,Q,1);ph[0,0,0]=0
  pht=2*fft(np.einsum('ij...,ji...->...',A,At))/np.where(Q,Q,1);pht[0,0,0]=0
  FP=-1j*K*ph;FV=-nu*Q*U
  F=np.concatenate([U,Ut,(1j*U[:,None]*K[None]).reshape((9,)+tuple(m)),FP,FV,ph[None],pht[None]],axis=0)
  V=ev(F,p);u=V[:,:3];ut=V[:,3:6];Ap=V[:,6:15].reshape(-1,3,3);fp=V[:,15:18];fv=V[:,18:21];pp=V[:,21];pt=V[:,22]
  adv=np.einsum('pij,pj->pi',Ap,u);acc=ut+adv;er=acc-fp-fv
  rates=np.array([fp,fv,er]);work=rates*u[None];ber=np.array([pt,np.sum(u*fv,axis=1),np.sum(u*er,axis=1)])
  result=dict(u=u.tolist(),pressure=pp.tolist(),B=(np.sum(u*u,axis=1)/2+pp).tolist(),forces=rates.tolist(),adv=adv.tolist(),ut=ut.tolist(),acc=acc.tolist(),work=work.tolist(),ber=ber.tolist())
  if details:
   uu=inv(U);r=inv(Ut);fpg=inv(FP);fvg=inv(FV);advv=mv(A,uu);accg=r+advv;err=accg-fpg-fvg
   sources=np.array([fpg,fvg,err]);scalar=np.array([dot(fpg,fpg),dot(fvg,fvg),2*dot(fpg,fvg),dot(fpg+fvg,fpg+fvg),dot(accg,accg)])
   zones=[]
   for w in weights:
    # First moments, signed component work, and shared Gram of vector forces.
    means=np.mean(sources*w,axis=(-3,-2,-1));powers=np.mean(sources*uu[None]*w,axis=(-3,-2,-1));sq=np.mean(scalar*w,axis=(-3,-2,-1))
    gram=np.array([np.mean(sources[i,:,None]*sources[j,None,:]*w,axis=(-3,-2,-1)) for i in range(3) for j in range(3)]).reshape(3,3,3,3)
    zones.append(dict(force=means.tolist(),work=powers.tolist(),sq=sq.tolist(),gram=gram.tolist()))
   result['zones']=zones
  return R,u*lens,rates,work,ber,result
 R,v,r,w,b,res=step(a,p,True);initial_u=np.array(res['u']);initial_B=np.array(res['B']);C=np.zeros_like(r);CW=np.zeros_like(w);CB=np.zeros_like(b);rows=[];mc=np.zeros(3);zmax=np.zeros(3)
 for i in range(round(T/dt)+1):
  u=np.array(res['u']);B=np.array(res['B']);mc=np.maximum(mc,[np.max(abs(u-initial_u-C.sum(0))),np.max(abs((u*u-initial_u*initial_u)/2-CW.sum(0))),np.max(abs(B-initial_B-CB.sum(0)))])
  row=dict(t=i*dt,phase=p.tolist(),cum_force=C.tolist(),cum_work=CW.tolist(),cum_B=CB.tolist(),**res);rows.append(row)
  if i==round(T/dt):break
  k2=step(a+dt*R/2,p+dt*v/2);k3=step(a+dt*k2[0]/2,p+dt*k2[1]/2);k4=step(a+dt*k3[0],p+dt*k3[1])
  C+=dt*(r+2*k2[2]+2*k3[2]+k4[2])/6;CW+=dt*(w+2*k2[3]+2*k3[3]+k4[3])/6;CB+=dt*(b+2*k2[4]+2*k3[4]+k4[4])/6
  a=physics.project(a+dt*(R+2*k2[0]+2*k3[0]+k4[0])/6,k,q,mask);p+=dt*(v+2*k2[1]+2*k3[1]+k4[1])/6
  R,v,r,w,b,res=step(a,p,True)
  if i%50==49:print((i+1)*dt,mc,flush=True)
 x=dict(N=N,dt=dt,T=T,nu=nu,eps=eps,axes='phase X,Y,Z frequencies sqrt(3),sqrt(2),sqrt(6)',sources=['pressure','viscosity','projection_residual'],bernoulli_sources=['partial_t_pressure','viscous_work','residual_work'],max_material_closure=mc.tolist(),initial_labels=rows[0]['phase'],rows=rows)
 Path(out).write_text(json.dumps(x,separators=(',',':'),allow_nan=False));print('DONE',mc,flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',type=int,nargs=3,default=[12,128,12]);p.add_argument('--dt',type=float,default=.02);p.add_argument('--T',type=float,default=5);p.add_argument('--nu',type=float,default=.0005);p.add_argument('--eps',type=float,default=.002);p.add_argument('--out',required=True);a=p.parse_args();run(a.N,a.dt,a.T,a.nu,a.eps,a.out)
