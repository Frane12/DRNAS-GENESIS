"""One periodic 3DNS path: Lagrangian orientation/amplitude and Eulerian spectra.
Reproduce analytic initial tube from DRNAS_Zivot_vrtloga, with c=0 control.
Material spectral components include ALL cross terms, never treated as positive additive shares.
"""
from ring_particles import interp
from rings3d import Mesh,Stage,sym,mv,np,Path,time,json,argparse

def init(g,c):
 x,y,z=g.phase;f=2.8*np.exp(np.cos(x)+np.cos(y)-2)*(1+.8*np.cos(z));b=1.1
 u=np.array([-f*np.sin(y)-b*np.sin(x)*np.cos(z)+c*np.sin(z),f*np.sin(x)-b*np.sin(y)*np.cos(z)+c*np.cos(z),b*(np.cos(x)+np.cos(y))*np.sin(z)])
 return g.project(g.hat(u))
def points(nz,nr,nt):
 z,r,t=np.meshgrid(np.arange(nz)*2*np.pi/nz,.44*np.sqrt((np.arange(nr)+.5)/nr),np.arange(nt)*2*np.pi/nt,indexing='ij')
 return np.array([r*np.cos(t),r*np.sin(t),z]).reshape(3,-1)
def gram(w,v):return (w@v.T+v@w.T)/(2*w.shape[1])
def mass(w):return gram(w,w)/2

def stats(g,s,p,pi,M0,thresholds):
 w=interp(g,s.omega,p);S=sym(interp(g,s.A,p));vis=interp(g,g.real(-s.nu*g.q*s.w),p);st=mv(S,w)
 # exact Galerkin material derivative includes advection/projection defect.
 act=interp(g,g.real(g.curl(s.R)),p)+mv(interp(g,s.B,p),interp(g,s.u,p))
 res=act-st-vis;G=mass(w);M=np.trace(G);m=(w*w).sum(0);nn=w/np.sqrt(np.maximum(m,1e-300));nG=(nn*pi)@nn.T;eps=1e-20
 amp=[];rot=[];gdot=[];dr=[]
 for F in (st,vis,res):
  alpha=np.sum(w*F,0)/np.maximum(m,eps);Fpar=w*alpha;Fper=F-Fpar
  amp.append(gram(w,Fpar));rot.append(gram(w,Fper));gdot.append(gram(w,F));dr.append((Fper/np.sqrt(np.maximum(m,eps))))
 d=np.sum(dr,0);dstar=(d*pi)@nn.T+(nn*pi)@d.T
 # weighted best-fit rigid spin removes a common rotation, not differential spin.
 J=np.eye(3)-nG;b=np.sum(np.cross(nn.T,d.T).T*pi,axis=1);spin=np.linalg.pinv(J,rcond=1e-12)@b
 v=d-np.cross(spin,nn.T).T;orient_cost=float(np.sqrt(np.sum(pi*np.sum(v*v,0))))
 e= g.weight*np.sum(abs(s.a)**2,0)/2;en=g.q*e
 H=interp(g,s.hessian,p);press=-np.sum(w*mv(H,w),0)
 out=dict(G=G.tolist(),M=float(M),eig=(np.linalg.eigvalsh(G)/M).tolist(),fixed_eig=np.linalg.eigvalsh(nG).tolist(),amp=np.array(amp).tolist(),rot=np.array(rot).tolist(),gdot=np.array(gdot).tolist(),orientation_speed=orient_cost,pressure_Pprime=float(press.mean()),P=float(np.sum(w*st,0).mean()),V=float(np.sum(w*vis,0).mean()),E=float(e.sum()),Z=float(en.sum()),tail=float(en[g.edge].sum()/en.sum()),residual=float(np.trace(gdot[2])))
 # spectral decomposition on same material points. G=1/2 sum_ab sym<w_a,w_b>.
 # all sectors form a partition for each cutoff, with explicit LL, HH, LH derivative.
 sectors=[]; adv=-g.hat(mv(s.A,s.u));pr=-1j*g.k*s.pressure;vis_u=-s.nu*g.q*s.a;res_u=s.N-adv-pr
 for kap in thresholds:
  code=np.sum((abs(g.k)>=kap)*np.array([1,2,4])[:,None],0);mask=code[None,:]==np.arange(8)[:,None]
  wa=np.stack([interp(g,g.real(s.w*mu),p) for mu in mask]);couple=np.array([[gram(a,b)/2 for b in wa] for a in wa]);local_sum=couple.sum((0,1));L=wa[0];Hh=wa[1:].sum(0)
  # Material rate of low band and high band, including commutator [u.grad, P].
  wL=s.w*mask[0];D_L=interp(g,g.real(g.curl(s.R)*mask[0]),p)+mv(interp(g,g.gradient(wL),p),interp(g,s.u,p));D_H=act-D_L
  Gparts=np.array([mass(L),mass(Hh),gram(L,Hh)]);Rparts=np.array([gram(L,D_L),gram(Hh,D_H),gram(L,D_H)+gram(Hh,D_L)])
  # global sector velocity tensors and signed rates, pressure trace zero per sector
  def pp(v):
   x=s.a.real[:,None]*v.real+s.a.imag[:,None]*v.imag;return np.moveaxis(sym(x)@(mask*g.weight).T,-1,0)
  E_tensor=pp(s.a)/2;rates=np.array([pp(x) for x in (adv,pr,vis_u,res_u)])
  sectors.append(dict(kap=kap,E_tensor=E_tensor.tolist(),Z=(mask@en).tolist(),rates=rates.tolist(),local_cross=couple.tolist(),local_parts=Gparts.tolist(),local_rates=Rparts.tolist(),local_closure=float(np.max(abs(local_sum-G))),rate_closure=float(np.max(abs(Rparts.sum(0)-np.array(gdot).sum(0))))))
 out['sectors']=sectors;return out

def run(N,c,dt,T,sample,nz,nr,nt,out):
 g=Mesh([N]*3,[1.]*3);a=init(g,c);p=points(nz,nr,nt);s=Stage(g,a,.055);w=interp(g,s.omega,p);pi=np.sum(w*w,0);pi/=pi.sum();M0=np.sum(w*w,0).mean()/2
 t=0;rows=[];begin=time.time();i=0
 while True:
  s=Stage(g,a,.055)
  if t>=i*sample-1e-9 or t>=T-1e-9:
   i+=1;r=stats(g,s,p,pi,M0,(3,6));r['t']=t;rows.append(r);Path(out).write_text(json.dumps(dict(N=N,c=c,dt=dt,T=T,sample=sample,nz=nz,nr=nr,nt=nt,rows=rows),separators=(',',':'),allow_nan=False));print(N,c,t,r['M'],r['eig'],r['fixed_eig'],r['E'],r['Z'],time.time()-begin,flush=True)
  if t>=T-1e-9:break
  h=min(dt,T-t,i*sample-t);v1=interp(g,s.u,p);b=Stage(g,a+h*s.R/2,.055);v2=interp(g,b.u,p+h*v1/2);cc=Stage(g,a+h*b.R/2,.055);v3=interp(g,cc.u,p+h*v2/2);d=Stage(g,a+h*cc.R,.055);v4=interp(g,d.u,p+h*v3);a=g.project(a+h*(s.R+2*b.R+2*cc.R+d.R)/6);p=(p+h*(v1+2*v2+2*v3+v4)/6)%g.period[:,None];t+=h
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',type=int,required=True);p.add_argument('--c',type=float,default=.7);p.add_argument('--dt',type=float,default=.0125);p.add_argument('--T',type=float,default=2.6);p.add_argument('--sample',type=float,default=.1);p.add_argument('--nz',type=int,default=48);p.add_argument('--nr',type=int,default=5);p.add_argument('--nt',type=int,default=12);p.add_argument('--out',required=True);run(**vars(p.parse_args()))
