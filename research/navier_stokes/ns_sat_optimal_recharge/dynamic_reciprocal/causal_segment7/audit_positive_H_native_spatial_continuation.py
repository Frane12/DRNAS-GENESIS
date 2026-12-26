import numpy as np,zipfile,json,sys,math,hashlib
from fractions import Fraction
from concurrent.futures import ProcessPoolExecutor,as_completed
from scipy import fft
import types
from pathlib import Path
OUT=Path('spatial_continuation');OUT.mkdir(exist_ok=True)
solver=types.ModuleType("nemesis_solver")
exec("import numpy as np, scipy.fft as fft, sys, json, csv, argparse, time\nfrom pathlib import Path\nnu=1e-8\nAX=(-3,-2,-1)\ndef cross(a,b):\n return np.stack((a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]))\nclass Grid:\n def __init__(self,n,workers=2):\n  self.n=n; self.workers=workers\n  f=np.rint(fft.fftfreq(n)*n).astype(float); self.f=f\n  self.k=np.array(np.meshgrid(f,f,f,indexing='ij')); self.k2=np.sum(self.k*self.k,axis=0); self.ki=np.divide(1,self.k2,out=np.zeros_like(self.k2),where=self.k2>0)\n def fwd(self,v): return fft.fftn(v,axes=AX,norm='forward',workers=self.workers)\n def inv(self,v): return fft.ifftn(v,axes=AX,norm='forward',workers=self.workers).real\n def curl(self,v): return 1j*cross(self.k,v)\n def project(self,v): return v-self.k*(np.sum(self.k*v,axis=0)*self.ki)\n def nonlinear(self,u): return self.project(self.fwd(cross(self.inv(u),self.inv(self.curl(u)))))\ndef initial(g):\n u=np.zeros((3,g.n,g.n,g.n),complex)\n for k,v in [((3,0,0),[0,-3j,3]),((0,4,0),[-4j,0,4]),((3,4,0),[-.04j,.03j,-.05]),((0,0,2),[.002,.002j,0])]:\n  u[(slice(None),)+tuple(x%g.n for x in k)]=v;u[(slice(None),)+tuple(-x%g.n for x in k)]=np.conj(v)\n return u\ndef dot(a,b): return float(np.vdot(a,b).real)\ndef embed(u,g,h):\n out=np.zeros((3,h.n,h.n,h.n),complex); f=g.f.astype(int)%h.n\n out[np.ix_(np.arange(3),f,f,f)]=u;return out\ndef energy(u,g):\n spec=np.sum(abs(u)**2,axis=0);return .5*float(spec.sum()),float((g.k2*spec).sum()),nu*float((g.k2**2*spec).sum())\ndef diag(u,g,cut):\n h=Grid(fft.next_fast_len(4*cut+2),g.workers);u=embed(u,g,h);k=h.k;k2=h.k2\n a=k2*u;v=h.inv(u);om=h.inv(h.curl(u));ar=h.inv(a);b=h.nonlinear(u);br=h.inv(b);w=b-nu*a;wr=h.inv(w)\n E,Z,D=energy(u,h);P=dot(a,b);H=P-D\n # exact all-output continuum tangent of polynomial field: no retained-mode mask\n adj=h.fwd(cross(om,ar))+h.curl(h.fwd(cross(ar,v)))\n shells=np.sum((np.conj(b)*(k2*b+adj)).real,axis=0)\n Pn=float(shells.sum());Pt=dot(k2*w,b)+float(np.mean(np.sum(ar*(cross(wr,om)+cross(v,h.inv(h.curl(w)))),axis=0)))\n Dt=2*nu*dot(a,k2*w);Ht=Pt-Dt\n # independently reconstruct strain and pressure Hessian\n grad=np.stack([h.inv(1j*k[j]*u) for j in range(3)],axis=1) # i,j\n S=.5*(grad+grad.swapaxes(0,1));So=np.einsum('ijxyz,jxyz->ixyz',S,om)\n strain=float(np.mean(np.sum(So**2,axis=0)));pressure_source=np.einsum('ijxyz,jixyz->xyz',grad,grad);ph=h.fwd(pressure_source)*h.ki\n press=0.;iso=0.\n for i in range(3):\n  for j in range(3):\n   hp=h.inv(-k[i]*k[j]*ph);press-=float(np.mean(om[i]*om[j]*hp))\n iso=float(np.mean(np.sum(om**2,axis=0)*pressure_source/3))\n T1=0.\n for j in range(3):\n  q=h.inv(1j*k[j]*h.curl(u));T1+=float(np.mean(np.einsum('ixyz,ijxyz,jxyz->xyz',q,S,q)))\n pvisc=-2*nu*T1; Hcheck=strain+press+pvisc-Dt\n B=dot(b,b);bgrad=dot(b,k2*b);bstretch=-float(np.mean(np.einsum('ixyz,ijxyz,jxyz->xyz',br,S,br)))\n # coupled heat commutator (b'_t identity,signed)\n T=np.zeros_like(br)\n for j in range(3):T+=cross(grad[:,j],h.inv(1j*k[j]*h.curl(u)))\n bcomm=-2*nu*float(np.mean(np.sum(br*T,axis=0))); Wbprime=bstretch-nu*bgrad+bcomm\n bspec=np.sum(abs(b)**2,axis=0); bout=float(bspec[k2>cut**2].sum()/max(B,1e-300)); pshell={}\n for lo,hi in [(0,2),(2,4),(4,8),(8,16),(16,32),(32,64),(64,128),(128,256)]:pshell[f'Pn_{lo}_{hi}']=float(shells[(k2>=lo**2)&(k2<hi**2)].sum())\n return dict(E=E,Z=Z,P=P,D=D,H=H,Pprime=Pt,Dprime=Dt,Hprime=Ht,Pprime_N=Pn,Pprime_visc=Pt-Pn,strain=strain,pressure=press,pressure_iso=iso,pressure_dev=press-iso,visc_direct=pvisc,Hprime_check=Hcheck,Hprime_residual=Ht-Hcheck,B=B,bgrad=bgrad,b_stretch=bstretch,b_comm=bcomm,Wbprime=Wbprime,b_out=bout,**pshell)\ndef run(n,dt,T,gate,out,resume=None):\n g=Grid(n);cut=n//3-1; mask=g.k2<=cut**2;tail=g.k2>=(.8*cut)**2;u=initial(g); t=0.;J=0.;Jr=0.;M=energy(u,g)[1];Z0=M;steps=0;rows=[];reason='target'\n if resume:\n  a=np.load(resume); prior=json.loads(Path(resume).with_suffix('.json').read_text()); assert int(a['n'])==n and int(a['cut'])==cut and float(a['nu'])==nu and float(prior['dt'])==dt\n  u=a['u']; t=float(a['t']); d=prior['last']; J=d['J']; Jr=d['Jr']; steps=d['steps']; Z0=prior.get('Z0',prior['first']['Z']); M=prior.get('recordM',Z0*np.exp(d['L'])); assert abs(t-d['t'])<1e-14\n def tail_ratio(x):\n  spec=np.sum(abs(x)**2,axis=0)*g.k2**2;return float(spec[tail].sum()/max(spec.sum(),1e-300))\n def rhs(x):return mask*(g.nonlinear(x)-nu*g.k2*x)\n def diagrow():\n  nonlocal M\n  d=diag(u,g,cut);M=max(M,d['Z']);L=np.log(M/Z0);d.update(t=t,J=J,Jr=Jr,L=L,C=Jr/(1+L*L),tail=tail_ratio(u),steps=steps);rows.append(d);print(n,dt,round(t,8),round(d['H'],5),round(d['Hprime'],4),f'tail={d[\"tail\"]:.2e}',flush=True)\n def jrate(x):\n  E,Z,D=energy(x,g);a=g.k2*x;b=g.nonlinear(x);P=dot(a,b);H=P-D;return max(H,0)**2/Z**3,Z\n diagrow();nextobs=(np.floor(t/.001+1e-9)+1)*.001; j0=max(rows[0]['H'],0)**2/rows[0]['Z']**3;lastZ=rows[0]['Z']\n while t<T-1e-15:\n  h=min(dt,T-t);k1=rhs(u);v2=u+.5*h*k1\n  if tail_ratio(v2)>gate:reason='stage2 tail';break\n  k2=rhs(v2);v3=u+.5*h*k2\n  if tail_ratio(v3)>gate:reason='stage3 tail';break\n  k3=rhs(v3);v4=u+h*k3\n  if tail_ratio(v4)>gate:reason='stage4 tail';break\n  k4=rhs(v4);un=u+h/6*(k1+2*k2+2*k3+k4)\n  if tail_ratio(un)>gate:reason='endpoint tail';break\n  # accurate H at the retained endpoint, computed with same projection; inner product a vanishes outside support\n  j1,Z1=jrate(un);dJ=h*(j0+j1)/2;J+=dJ\n  if Z1>M:\n   # only advancing-record fraction; suppress tiny floating oscillations\n   Jr+=dJ*min(1,max(0,(Z1-M)/max(Z1-lastZ,1e-300)));M=Z1\n  u=un;t+=h;steps+=1;j0=j1;lastZ=Z1\n  if t+1e-12>=nextobs:\n   diagrow();nextobs+=.001\n  if not np.isfinite(u).all():reason='nonfinite';break\n if abs(rows[-1]['t']-t)>1e-13:diagrow()\n out=Path(out);out.mkdir(parents=True,exist_ok=True);name=f'N{n}_dt{dt:g}'\n with (out/(name+'.csv')).open('w') as f:\n  x=csv.DictWriter(f,fieldnames=rows[0]);x.writeheader();x.writerows(rows)\n np.savez_compressed(out/(name+'.npz'),u=u,t=t,nu=nu,n=n,cut=cut)\n summary=dict(n=n,cut=cut,dt=dt,target=T,accepted=t,steps=steps,gate=gate,reason=reason,Z0=Z0,recordM=M,resume=resume,first=rows[0],last=rows[-1]);(out/(name+'.json')).write_text(json.dumps(summary,indent=2));print('DONE',n,dt,t,reason,flush=True)\nif __name__=='__main__':\n p=argparse.ArgumentParser();p.add_argument('--n',type=int,required=True);p.add_argument('--dt',type=float,default=.00005);p.add_argument('--T',type=float,default=.012);p.add_argument('--gate',type=float,default=1e-4);p.add_argument('--out',default='results');p.add_argument('--resume');a=p.parse_args();run(a.n,a.dt,a.T,a.gate,a.out,a.resume)\n",solver.__dict__)
def initial(g,abc):
 b,c,e,f=abc;u=np.zeros((3,g.n,g.n,g.n),complex)
 for ax,B,C in [(1,b,c),(2,e,f)]:
  for m,A in [(0,2.),(1,(B-1j*C)/2),(-1,(B+1j*C)/2)]:
   for s in (-1,1):
    k=[m,0,0];k[ax]=s;v=np.zeros(3,complex);v[0]=A/2;v[ax]=-m*s*A/2;u[(slice(None),)+tuple(x%g.n for x in k)]+=v
 # third cross-mode, amplitude -1: divergence-free analytic Fourier coefficients
 for m in (-1,1):
  for j in (-1,1):
   for k in (-1,1):
    a=1j*m/8
    u[:,m%g.n,j%g.n,k%g.n]+=np.array([a,-m*j*a/2,-m*k*a/2])
 return u
def axis_eval(f,g,x):
 return (np.sum(f,axis=(-1,-2))@np.exp(1j*g.f*x)).real
def axial_vel(u,g,x):return float(axis_eval(u,g,x)[0])
def xyz_eval(f,g,x):
 return axis_eval(f,g,x)
def coeff(r,W,m):
 if m=="full": return r,1.,0.
 c=W*r/(W+r);cp=W*W/(W+r)**2;cpp=-2*W*W/(W+r)**3
 return (c,cp,cpp) if m=="cap" else (r-c,1-cp,-cpp)
def dh(n,r,m,mp):return m*np.eye(3)+r*mp*np.outer(n,n)
def d2(n,r,mp,mpp,v):
 a=n@v;return 2*mp*a*v+(r*mpp*a*a+mp*(v@v-a*a))*n
def component(U,V,du,dv,gpU,gpV,lapU,lapV,agU,agV,nu,W,mode,rho):
 r=np.linalg.norm(U);s=np.linalg.norm(V);nU=U/r;nV=V/s;d=U-V;q=d[0];K=np.diag([3.25,.25,.25])/rho**3;kd=K@d
 m,mp,mpp=coeff(r,W,mode);n,np1,npp=coeff(s,W,mode);A=dh(nU,r,m,mp);B=dh(nV,s,n,np1);h=m*U-n*V;J=h@d;JK=h@kd
 def force(a,b):return (A@a-B@b)@kd+h@K@(a-b)
 P=force(-gpU,-gpV);Vforce=nu*force(lapU,lapV)
 # axial material pair geometry. Retain the full turning formula even though reflected tranverse velocity ~0.
 dp=d.copy();dp[0]=0;Gkern=-3*q/rho*JK+3/rho**4*(q*h@dp+h[0]*(dp@dp))
 C=-3*1.25*q*J/rho**4
 curv=0.;loss=0.;square=0.;direct=0.
 S=(K@((A+B)/2)+((A+B)/2)@K)/2;Cmat=A-B
 for i in range(3):
  a=du[:,i];b=dv[:,i];D=a-b;m0=(a+b)/2;b0=K@Cmat@m0;inv=np.linalg.solve(S,b0)
  gamma=(d2(nU,r,mp,mpp,a)-d2(nV,s,np1,npp,b))@kd;l=.5*b0@inv;z=D+inv/2
  curv+=gamma; loss+=l; square+=2*z@S@z;direct+=2*D@K@(A@a-B@b)+gamma
 Mvis=-nu*(curv-loss);Qvis=nu*square; R=P+C+Mvis
 aa=-gpU+nu*lapU;bb=-gpV+nu*lapV
 unweighted_rate=(A@aa-B@bb)@d+h@(aa-bb)
 return dict(stock=JK,J=J,P=P,Vforce=Vforce,Gkern=Gkern,mat_rate=P+Vforce+Gkern,mat_rate_galerkin=force(agU,agV)+Gkern,C=C,Mvis=Mvis,Qvis=Qvis,loss=nu*loss,R=R,net=R-Qvis,unweighted_rate=unweighted_rate,square_error=abs(direct-(square+curv-loss))/(1+abs(direct)))
def diag(u,g,h,x,nu,group,t,rhs,lossE,initialE,tail,tailmx,record):
 pad=solver.embed(u,g,h);grad=[h.inv(1j*h.k[i]*pad) for i in range(3)]
 tr=sum(grad[i][j]*grad[j][i] for i in range(3) for j in range(3));p=h.fwd(tr)*h.ki;pg=1j*h.k*p
 vel=[xyz_eval(u,g,xj) for xj in x];du=[np.column_stack([xyz_eval(1j*g.k[i]*u,g,xj) for i in range(3)]) for xj in x]
 gpv=[xyz_eval(pg,h,xj) for xj in x];lap=[xyz_eval(-g.k2*u,g,xj) for xj in x]
 rt=rhs(u);ag=[xyz_eval(rt,g,xj)+du[j]@vel[j] for j,xj in enumerate(x)]
 a=[-gpv[j]+nu*lap[j] for j in range(2)];r=[np.linalg.norm(v) for v in vel];dr=[vel[j]@a[j]/r[j] for j in range(2)]
 rho=x[0]-x[1];assert rho>0
 spec=np.sum(abs(u)**2,axis=0);E=.5*spec.sum();Z=(g.k2*spec).sum();D=nu*(g.k2*g.k2*spec).sum();N=g.nonlinear(u);P=np.vdot(g.k2*u,N).real;H=P-D
 result=dict(t=t,x=x.tolist(),rho=rho,speed=r,dspeed=dr,q=float(vel[0][0]-vel[1][0]),E=float(E),Z=float(Z),H=float(H),tail=tail(u),tailmax=tailmx,energy_error=float(E-initialE+lossE),material_accel_err=float(max(np.max(abs(a[j]-ag[j])) for j in range(2))),axial_symmetry_residual=float(max(np.max(abs(v[1:])) for v in vel)),caps={})
 for id,W,ref in group:
  comps={m:component(vel[0],vel[1],du[0],du[1],gpv[0],gpv[1],lap[0],lap[1],ag[0],ag[1],nu,W,m,rho) for m in ['full','cap','ex']}
  ex=comps['ex'];full=comps['full'];cap=comps['cap']
  split=max(abs(cap[k]+ex[k]-full[k]) for k in ('stock','mat_rate','mat_rate_galerkin','P','Vforce','Gkern','net'))
  cross=(cap['loss']+ex['loss']-full['loss'])-(cap['Qvis']+ex['Qvis']-full['Qvis'])
  predicate=result["q"]<0 and max(dr)<0 and min(r)>W and ex["mat_rate"]>0
  result.update(gp=[float(y[0]) for y in gpv],lap=[float(y[0]) for y in lap],pressure_chord=-float(gpv[0][0]-gpv[1][0])/rho,visc_chord=nu*float(lap[0][0]-lap[1][0])/rho,b=-result["q"]/rho,Db=(result["q"]/rho)**2-(a[0][0]-a[1][0])/rho)
  # Full polynomial pressure Hessian chord, evaluated analytically in Fourier space.
  modes=h.f; ph1=np.sum(p,axis=(-1,-2)); mid=(x[0]+x[1])/2
  hessChord=float(np.real(np.sum((-modes*modes)*ph1*np.exp(1j*modes*mid)*np.sinc(modes*rho/(2*np.pi)))))
  b=result['b']; db=result['Db']; S0=ex['stock']; rate=ex['mat_rate']; q0=result['q']; du0=float(a[0][0]-a[1][0])
  r0=float(vel[0][0]);s0=float(vel[1][0]);h0=coeff(abs(r0),W,'ex')[0]*r0;h1=coeff(abs(s0),W,'ex')[0]*s0
  m0,mp0,_=coeff(abs(r0),W,'ex');m1,mp1,_=coeff(abs(s0),W,'ex')
  hc0=(m0+abs(r0)*mp0)*a[0][0]-(m1+abs(s0)*mp1)*a[1][0]
  ce=(h0-h1)/q0 if abs(q0)>1e-12 else None
  dlogce=hc0/(h0-h1)-du0/q0 if abs(q0)>1e-12 and abs(h0-h1)>1e-12 else None
  dp=vel[0]-vel[1];dp[0]=0.;angular=float(np.dot(dp,dp)/rho**2)
  theta=(angular+du0/rho)/(b*b) if b>1e-10 else None
  thetacrit=1.5+dlogce/(2*b) if b>1e-10 and dlogce is not None else None
  result.update(Theta=theta,ThetaCrit=thetacrit,Ce=ce,DlogCe=dlogce,A=rho*S0,angular=angular,hessChord=hessChord,pressureChordError=hessChord+result['pressure_chord'],signedIdentity=rate/S0-b-2*db/b-dlogce if b>1e-10 and dlogce is not None and S0>0 else None)
  dG=du[0]-du[1]
  Hps=[np.array([[float(xyz_eval(-h.k[i]*h.k[j]*p,h,xj)) for j in range(3)] for i in range(3)]) for xj in x]
  dDG=np.array([np.column_stack([xyz_eval(-g.k[i]*g.k[j]*u,g,x[0])-xyz_eval(-g.k[i]*g.k[j]*u,g,x[1]) for j in range(3)]) for i in range(3)])
  dLG=np.column_stack([xyz_eval(-1j*g.k[i]*g.k2*u,g,x[0])-xyz_eval(-1j*g.k[i]*g.k2*u,g,x[1]) for i in range(3)])
  nk=float(-np.sum(dG*(du[0]@du[0]-du[1]@du[1])));pk=float(-np.sum(dG*(Hps[0]-Hps[1])));vk=float(nu*np.sum(dG*dLG));lossk=float(nu*np.sum(dDG*dDG))
  result.update(gradK=float(.5*np.sum(dG*dG)),gradN=nk,gradP=pk,gradV=vk,gradLoss=lossk,gradDiff=vk+lossk,gradRate=nk+pk+vk)
  result['caps'][str(id)]=dict(W=W,ex=ex,cap_net=cap['net'],full_net=full['net'],split_error=split,cross_error=cross,predicate=bool(predicate))
 return result

ANCHORS=[]
TARGET=1.
def pair_run(initial_n,adapt,spatial=False):
 abc=(-1,-1,0,-1);nu=.001
 group=[(480,1.,{})]
 dt=.00025;cut=None
 def grid(n):
  g=solver.Grid(n,workers=1);c=n//3-1;h=solver.Grid(fft.next_fast_len(4*c+2),workers=1);mask=g.k2<=c*c;tailmask=g.k2>=(.8*c)**2
  def tail(u):
   a=np.sum(abs(u)**2,axis=0)*g.k2**2;return float(np.sum(a[tailmask])/max(np.sum(a),1e-300))
  rhs=lambda u:mask*(g.nonlinear(u)-nu*g.k2*u)
  vel=lambda u,x:np.array([axial_vel(u,g,xj) for xj in x])
  return g,h,c,tail,rhs,vel
 g,h,cut,tail,rhs,vel=grid(80);E0=2.84375
 states=[]
 for j,sha in enumerate(["b3e7b5951c7a2d91b8e8e7f66780253e8c8d26c03c274e130851e6da3fb7b6fd","ee266e1ad3864bdd21c3f2f708b20ecd06a365071989dbb7f5df541ad5401fcb"]):
  fname=Path('prior/pressure_tangent_results')/f't0.4960_n80_lane{j}.npz'
  z=np.load(fname);u=z['u'];x=z['x'];assert hashlib.sha256(u.tobytes()).hexdigest()==sha and int(z['n'])==80 and abs(float(z['t'])-.496)<1e-14
  loss=E0-.5*np.sum(abs(u)**2)
  states.append(dict(u=u,x=x,loss=loss,maxTail=tail(u),stepTail=tail(u)))
 print('ACTUAL_SOURCE_HASH_VERIFIED',flush=True)
 t=.496;i=0;reason='target';rows=[[],[]];events=[];transitions=[];anchor=[];turns=[[],[]];prev_derivative=[None,None];prev_stock=[None,None];max_stock=[(0.,-np.inf),(0.,-np.inf)];tail_levels=[dict(n=g.n,t0=t,maxTail=max(s['maxTail'] for s in states))]
 def getstock(s):
  x=s['x'];vs=vel(s['u'],x);r=abs(vs[0]);v=abs(vs[1]);rho=x[0]-x[1]
  assert rho>0
  W=1.;h0=vs[0]*coeff(r,W,'ex')[0];h1=vs[1]*coeff(v,W,'ex')[0]
  return float(3.25*(h0-h1)*(vs[0]-vs[1])/rho**3)
 def step(s,dt):
  u=s['u'];x=s['x'];loss=s['loss']
  if dt*cut*float(np.sum(np.sqrt(np.sum(abs(u)**2,axis=0))))>.2:return None,'CFL'
  k1=rhs(u);l1=vel(u,x);v2=u+dt*k1/2;x2=x+dt*l1/2;t2=tail(v2)
  if t2>1e-4 or not np.isfinite(v2).all():return None,'stage2 tail'
  k2=rhs(v2);l2=vel(v2,x2);v3=u+dt*k2/2;x3=x+dt*l2/2;t3=tail(v3)
  if t3>1e-4 or not np.isfinite(v3).all():return None,'stage3 tail'
  k3=rhs(v3);l3=vel(v3,x3);v4=u+dt*k3;x4=x+dt*l3;t4=tail(v4)
  if t4>1e-4 or not np.isfinite(v4).all():return None,'stage4 tail'
  k4=rhs(v4);l4=vel(v4,x4);un=u+dt*(k1+2*k2+2*k3+k4)/6;xn=x+dt*(l1+2*l2+2*l3+l4)/6;tn=tail(un)
  if tn>1e-4 or not np.isfinite(un).all():return None,'endpoint tail'
  ln=nu*dt*sum(w*np.sum(g.k2*np.sum(abs(v)**2,axis=0)) for w,v in zip([1,2,2,1],[u,v2,v3,v4]))/6
  return dict(u=un,x=xn,loss=loss+ln,maxTail=max(s['maxTail'],t2,t3,t4,tn),stepTail=max(t2,t3,t4,tn)),None
 def row(s,time):
  d=diag(s['u'],g,h,s['x'],nu,group,time,rhs,s['loss'],E0,tail,s['maxTail'],0)
  return d|dict(n=g.n,cut=cut)
 def observe():
  for j,s in enumerate(states): rows[j].append(row(s,t))
 def notify(label):
  vals=[]
  for j,s in enumerate(states):
   rr=rows[j][-1] if rows[j] and abs(rows[j][-1]['t']-t)<1e-13 else row(s,t);c=rr['caps']['480']['ex']
   vals.append(dict(dt=dt/(j+1),n=g.n,t=t,rho=rr['rho'],q=rr['q'],speed=rr['speed'],H=rr['H'],Z=rr['Z'],E=rr['E'],tail=rr['tail'],stock=c['stock'],J=c['J'],rate=c['mat_rate'],P=c['P'],V=c['Vforce'],Gkern=c['Gkern'],b=rr['b'],Db=rr['Db'],Theta=rr['Theta'],ThetaCrit=rr['ThetaCrit'],DlogCe=rr['DlogCe'],A=rr['A'],hessChord=rr['hessChord'],pressureChord=rr['pressure_chord'],viscChord=rr['visc_chord'],angular=rr['angular'],signedIdentity=rr['signedIdentity'],gradK=rr['gradK'],gradN=rr['gradN'],gradP=rr['gradP'],gradV=rr['gradV'],gradLoss=rr['gradLoss'],gradDiff=rr['gradDiff'],gradRate=rr['gradRate'],sha=hashlib.sha256(s['u'].tobytes()).hexdigest()))
  print('PROGRESS',json.dumps(dict(initial_n=initial_n,spatial=spatial,label=label,t=t,rows=vals),separators=(',',':'),default=lambda x:x.item()),flush=True)
 def export(label):
  for j,st in enumerate(states):
   np.savez_compressed(OUT/f't{t:.8f}_n{g.n}_lane{j}_{label}.npz',u=st['u'],x=st['x'],loss=st['loss'],nu=nu,t=t,n=g.n,cut=cut,dt=dt/(j+1))
  print('EXPORTED',label,t,g.n,flush=True)
 def refine(reason):
  nonlocal g,h,cut,tail,rhs,vel
  oldg=g;oldn=g.n;newn={32:48,48:64,64:80,80:96,96:128}.get(oldn)
  if newn is None:return False
  oldbounds=[tail(s['u']) for s in states];gold=oldg
  g,h,cut,tail,rhs,vel=grid(newn)
  for s in states:s['u']=solver.embed(s['u'],gold,g);s['maxTail']=max(s['maxTail'],tail(s['u']));s['stepTail']=tail(s['u'])
  transitions.append(dict(t=t,from_n=oldn,to_n=newn,reason=reason,old_tails=oldbounds,new_tails=[tail(s['u']) for s in states]))
  tail_levels.append(dict(n=newn,t0=t,maxTail=max(tail(s['u']) for s in states)))
  observe();notify('REFINE');export('refine')
  return True
 assert refine('independent N96 spatial continuation from native .496 N80')
 observe()
 for j,s in enumerate(states):prev_stock[j]=getstock(s);max_stock[j]=(0.,prev_stock[j])
 while t<TARGET-1e-13:
  a,ea=step(states[0],dt);bh,eb=step(states[1],dt/2)
  b=None
  if eb is None:b,eb=step(bh,dt/2)
  if ea or eb:
   if 'CFL' in (ea,eb) and t>=.496-1e-13:
    observe();notify('CFL_HANDOFF')
    print('DT_HALVE',json.dumps(dict(t=t,dt=dt,newdt=dt/2)),flush=True)
    dt/=2
    continue
   if adapt and 'CFL' not in (ea,eb) and refine('rejected trial not accepted: '+str((ea,eb))):continue
   reason='gate '+str((ea,eb));break
  i+=1;t=t+dt if t>=.496-1e-13 else i*dt;states=[a,b];tail_levels[-1]['maxTail']=max(tail_levels[-1]['maxTail'],a['stepTail'],b['stepTail'],bh['stepTail'])
  for j,s in enumerate(states):
   st=getstock(s);de=(st-prev_stock[j])/dt
   if st>max_stock[j][1]:max_stock[j]=(t,st)
   if prev_derivative[j] is not None and np.sign(de)!=np.sign(prev_derivative[j]) and abs(de)>1e-8 and abs(prev_derivative[j])>1e-8:
    if len(turns[j])<50:
     rr=row(s,t)
     turns[j].append(dict(t=t,bracket=[t-dt,t],from_sign=float(np.sign(prev_derivative[j])),to_sign=float(np.sign(de)),old_est=prev_derivative[j],new_est=de,row=rr));events.append((j,t));print('TURN',json.dumps(dict(initial_n=initial_n,lane=j,n=g.n,event=turns[j][-1]),default=lambda x:x.item(),separators=(',',':')),flush=True)
   prev_derivative[j]=de;prev_stock[j]=st
  if abs(t-.15)<1e-13:
   assert [hashlib.sha256(st['u'].tobytes()).hexdigest() for st in states]==["512f620208a01c79c6b9599d3e93260c23c2b53ecc8effec1aebab283fd80703","8e4bcc17df942d499bce5a51bfa36e607dcca916e5197c3b5bf82eccc299a0f2"],'native .15 endpoint hash mismatch'
   print('HASH_VERIFIED',flush=True)
  if abs(t-.496)<1e-13:
   assert [hashlib.sha256(st['u'].tobytes()).hexdigest() for st in states]==["b3e7b5951c7a2d91b8e8e7f66780253e8c8d26c03c274e130851e6da3fb7b6fd","ee266e1ad3864bdd21c3f2f708b20ecd06a365071989dbb7f5df541ad5401fcb"], 'native .496 hash mismatch'
   print('HASH0496_VERIFIED',flush=True)
   observe();notify('CFL_HANDOFF')
   print('DT_HALVE',json.dumps(dict(t=t,dt=dt,newdt=dt/2)),flush=True)
   dt=.00025
  if abs(t-.3)<1e-13:
   assert [hashlib.sha256(st['u'].tobytes()).hexdigest() for st in states]==["4c96256440263a28bdd2c3d50683be426d9716c982ebd64e5a7b1acdf9fa840a","e1417c9e83c599f03ac316b80d8c83d13625b1402fa3be5d5fd22f0c11400cf0"],'native .3 endpoint hash mismatch'
   print('HASH03_VERIFIED',flush=True)
   if spatial:refine('independent N64 same-state spatial control at .3')
   for j,s in enumerate(states):
    matches=[l for l in ANCHORS if l['n']==g.n and abs(l['dt']-dt/(j+1))<1e-13];sha=hashlib.sha256(s['u'].tobytes()).hexdigest();r=float(s['x'][0]-s['x'][1])
    if matches:assert sha==matches[0]['field_sha256'] and abs(r-matches[0]['rho'])<1e-14,(g.n,j,sha,matches)
    anchor.append(dict(n=g.n,dt=dt/(j+1),sha=sha,rho=r,verified_anchor=bool(matches)))
   observe();notify('ANCHORS')
  # Paired refinement only from verified current accepted states before a poor tail; do not extend underresolved.
  if adapt and t>.15 and g.n<128 and max(a['stepTail'],b['stepTail'],bh['stepTail'])>=4e-5:
   refine('accepted-stage prethreshold 4e-5')
  elif abs(t/.01-round(t/.01))<1e-6:observe()
  if abs(t/.05-round(t/.05))<1e-6:notify('CHECKPOINT');export('checkpoint')
  if any(s['x'][0]-s['x'][1]<1e-5 for s in states):reason='pair numerical separation guard';break
 if not rows[0] or abs(rows[0][-1]['t']-t)>1e-13:observe()
 notify('TERMINAL');export('terminal')
 return dict(initial_n=initial_n,spatial=spatial,adapt=adapt,target=TARGET,t=t,reason=reason,anchor=anchor,transitions=transitions,tail_levels=tail_levels,max_stock=max_stock,turns=turns,rows=rows,field_sha=[hashlib.sha256(s['u'].tobytes()).hexdigest() for s in states])
if __name__=="__main__":
 with ProcessPoolExecutor(max_workers=2) as pool:
  fs=[pool.submit(pair_run,n,a,sp) for n,a,sp in [(80,True,True)]]
  for f in as_completed(fs):
   o=f.result()
   # Compress full rows into compact JSON by retaining sampled observables only, all turn rows intact.
   keys=['t','rho','q','speed','dspeed','H','E','Z','tail','tailmax','energy_error','material_accel_err','axial_symmetry_residual','n','cut','gp','lap','pressure_chord','visc_chord','b','Db','Theta','ThetaCrit','Ce','DlogCe','A','angular','hessChord','pressureChordError','signedIdentity','gradK','gradN','gradP','gradV','gradLoss','gradDiff','gradRate']
   exkeys=['stock','J','P','Vforce','Gkern','mat_rate','mat_rate_galerkin','C','Mvis','Qvis','loss','R','net','unweighted_rate','square_error']
   o['trace_cols']=keys+exkeys
   o['trace']=[[[r[k] for k in keys]+[r['caps']['480']['ex'][k] for k in exkeys] for r in ll] for ll in o.pop('rows')]
   print('FINAL',json.dumps(o,separators=(',',':'),default=lambda x:x.item()),flush=True)
