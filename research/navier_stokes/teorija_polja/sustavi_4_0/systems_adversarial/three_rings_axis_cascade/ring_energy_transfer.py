"""Independent native replay of the same ring velocity. Integrate exact
signed shell energy advection, pressure redistribution, viscosity and
explicit projection residue at every RK4 stage. No additional dynamics."""
from rings3d import *
def energy_terms(g,s):
 adv=-g.hat(mv(s.A,s.u));pr=-1j*g.k*s.pressure;vis=-s.nu*g.q*s.a
 res=s.N-adv-pr
 return np.stack([g.pair(s.a,z) for z in (adv,pr,vis,res)])
def run(N,nu,gamma,T,dt,cfl,sample,out):
 g=Mesh([N]*3,[1.,1.,1.]);a,_,_,meta=init(g,gamma);s=Stage(g,a,nu);base=s.masses[0].copy();I=np.zeros((4,*base.shape));rows=[];begin=time.time();t=0.;steps=0;i=0
 def save():Path(out).write_text(json.dumps(dict(N=N,nu=nu,gamma=gamma,T=T,dt=dt,cfl=cfl,sample=sample,cuts=list(CUTS),names=['advection','pressure','viscosity','projection'],meta=meta,rows=rows,steps=steps,elapsed=time.time()-begin),separators=(',',':'),allow_nan=False))
 while True:
  s=Stage(g,a,nu);r=energy_terms(g,s)
  if t>=i*sample-1e-10 or t>=T-1e-10:
   i+=1;E=s.masses[0];Z=s.masses[1];defect=E-base-I.sum(0)
   # Actual advection exchange across each cutoff; all high-high exchanges cancel.
   high=np.stack([r[:,j:].sum(1) for j in range(len(CUTS))],axis=1)
   IH=np.stack([I[:,j:].sum(1) for j in range(len(CUTS))],axis=1)
   rows.append(dict(t=t,E=float(np.trace(E,axis1=-2,axis2=-1).sum()),Z=float(np.trace(Z,axis1=-2,axis2=-1).sum()),shell_E=E.tolist(),shell_Z=Z.tolist(),
    rates=r.tolist(),integrals=I.tolist(),cut_rates=high.tolist(),cut_integrals=IH.tolist(),closure=float(np.max(abs(defect))),pressure_trace_error=float(np.max(abs(np.trace(r[1],axis1=-2,axis2=-1)))),projection=float(np.max(abs(r[3]))),global_adv_tensor=float(np.max(abs(r[0].sum(0))))));save()
   print(N,t,'hi8 adv',np.trace(high[0,4]),'cum hi8',np.trace(IH[0,4]),'pressure trace',np.trace(high[1,4]),'closure',np.max(abs(defect)),'elapsed',time.time()-begin,flush=True)
  if t>=T-1e-10:break
  speed=float(np.max(np.sum(abs(s.u)*(g.K*g.lens)[:,None,None,None],axis=0)));h=min(dt,cfl/max(speed,1e-12),.6/(nu*max(g.q)),T-t,i*sample-t)
  if h<1e-11:raise RuntimeError('step underflow')
  b0=a+h*s.R/2;b=Stage(g,b0,nu);rb=energy_terms(g,b)
  c0=a+h*b.R/2;c=Stage(g,c0,nu);rc=energy_terms(g,c)
  d0=a+h*c.R;d=Stage(g,d0,nu);rd=energy_terms(g,d)
  a=g.project(a+h*(s.R+2*b.R+2*c.R+d.R)/6);I+=h*(r+2*rb+2*rc+rd)/6;t+=h;steps+=1
 save()
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',type=int,required=True);p.add_argument('--nu',type=float,default=.005);p.add_argument('--gamma',type=float,default=3.);p.add_argument('--T',type=float,default=1.6);p.add_argument('--dt',type=float,default=.012);p.add_argument('--cfl',type=float,default=.55);p.add_argument('--sample',type=float,default=.2);p.add_argument('--out',required=True);run(**vars(p.parse_args()))
