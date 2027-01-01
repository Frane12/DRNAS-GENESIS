"""One velocity path, orthogonal disjoint Cartesian frequency sectors.
Each threshold independently partitions all retained wavevectors into 8
classes; velocity component tensor remains distinct from wavevector direction."""
from rings3d import *
THRESHOLDS=(4.,8.,12.)
NAMES=['000','X','Y','XY','Z','XZ','YZ','XYZ'] # bit x=1,y=2,z=4
def custom_pair(a,b,pool):
 p=a.real[:,None]*b.real+a.imag[:,None]*b.imag
 q=sym(p)@pool.T
 return np.moveaxis(q,-1,0)
def masks(g):
 codes=np.array([np.sum((abs(g.k)>=kap)*np.array([1,2,4])[:,None],0) for kap in THRESHOLDS])
 m=np.arange(8)[None,:,None]==codes[:,None,:]
 return m
def all_rates(g,s,pool):
 adv=-g.hat(mv(s.A,s.u));pr=-1j*g.k*s.pressure;vis=-s.nu*g.q*s.a;res=s.N-adv-pr
 terms=(adv,pr,vis,res)
 radial=np.stack([g.pair(s.a,z) for z in terms])
 sector=np.stack([custom_pair(s.a,z,pool).reshape(len(THRESHOLDS),8,3,3) for z in terms])
 return radial,sector
def donor_map(g,s,mid):
 pool=g.weight*mid
 T=[]
 for b in range(8):
  f=-g.hat(mv(g.gradient(s.a*mid[b]),s.u));T.append(custom_pair(s.a,f,pool))
 return np.stack(T,axis=1)
def run(N,nu,gamma,T,dt,cfl,sample,out):
 g=Mesh([N]*3,[1.,1.,1.]);a,_,_,meta=init(g,gamma);m=masks(g);pool=(m*g.weight).reshape(-1,g.q.size)
 s=Stage(g,a,nu);baseR=s.masses[0].copy();baseS=custom_pair(a,a,pool).reshape(len(THRESHOLDS),8,3,3)/2
 IR=np.zeros((4,*baseR.shape));IS=np.zeros((4,*baseS.shape));rows=[];begin=time.time();t=0.;steps=0;i=0
 def save():Path(out).write_text(json.dumps(dict(N=N,nu=nu,gamma=gamma,T=T,dt=dt,cfl=cfl,sample=sample,cuts=list(CUTS),thresholds=THRESHOLDS,sector_names=NAMES,term_names=['advection','pressure','viscosity','projection'],meta=meta,rows=rows,steps=steps,elapsed=time.time()-begin),separators=(',',':'),allow_nan=False))
 while True:
  s=Stage(g,a,nu);r,rs=all_rates(g,s,pool)
  if t>=i*sample-1e-10 or t>=T-1e-10:
   i+=1;E=s.masses[0];Z=s.masses[1];ES=custom_pair(a,a,pool).reshape(len(THRESHOLDS),8,3,3)/2
   T8=donor_map(g,s,m[1]);Rerr=r.sum(0)-g.pair(a,s.R);Serr=rs.sum(0)-custom_pair(a,s.R,pool).reshape(len(THRESHOLDS),8,3,3)
   # index set bits of physical wavevector; not velocity-component axes.
   row=dict(t=t,E=float(np.trace(E,axis1=-2,axis2=-1).sum()),Z=float(np.trace(Z,axis1=-2,axis2=-1).sum()),
    shell_E=E.tolist(),shell_Z=Z.tolist(),radial_rates=r.tolist(),radial_integrals=IR.tolist(),
    sector_E=ES.tolist(),sector_rates=rs.tolist(),sector_integrals=IS.tolist(),sector_donor_map_k8=T8.tolist(),
    radial_closure=float(np.max(abs(E-baseR-IR.sum(0)))),sector_closure=float(np.max(abs(ES-baseS-IS.sum(0)))),
    partition_closure=float(np.max(abs(ES.sum(1)-E.sum(0)))),RHS_radial=float(np.max(abs(Rerr))),RHS_sector=float(np.max(abs(Serr))),
    donor_antisymmetry=float(np.max(abs(T8+T8.swapaxes(0,1)))),donor_receiver_error=float(np.max(abs(T8.sum(1)-rs[0,1]))),
    pressure_trace_error=float(np.max(abs(np.trace(rs[1],axis1=-2,axis2=-1)))))
   rows.append(row);save()
   print(N,t,'k8 sector E',np.trace(ES[1],axis1=-2,axis2=-1),'k8 adv',np.trace(IS[0,1],axis1=-2,axis2=-1),'closure',row['sector_closure'],'elapsed',time.time()-begin,flush=True)
  if t>=T-1e-10:break
  speed=float(np.max(np.sum(abs(s.u)*(g.K*g.lens)[:,None,None,None],axis=0)));h=min(dt,cfl/max(speed,1e-12),.6/(nu*max(g.q)),T-t,i*sample-t)
  if h<1e-11:raise RuntimeError('step underflow')
  b0=a+h*s.R/2;b=Stage(g,b0,nu);rb,sb=all_rates(g,b,pool)
  c0=a+h*b.R/2;c=Stage(g,c0,nu);rc,sc=all_rates(g,c,pool)
  d0=a+h*c.R;d=Stage(g,d0,nu);rd,sd=all_rates(g,d,pool)
  a=g.project(a+h*(s.R+2*b.R+2*c.R+d.R)/6);IR+=h*(r+2*rb+2*rc+rd)/6;IS+=h*(rs+2*sb+2*sc+sd)/6;t+=h;steps+=1
 save()
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',type=int,required=True);p.add_argument('--nu',type=float,default=.005);p.add_argument('--gamma',type=float,default=3.);p.add_argument('--T',type=float,default=1.6);p.add_argument('--dt',type=float,default=.012);p.add_argument('--cfl',type=float,default=.55);p.add_argument('--sample',type=float,default=.2);p.add_argument('--out',required=True);run(**vars(p.parse_args()))
