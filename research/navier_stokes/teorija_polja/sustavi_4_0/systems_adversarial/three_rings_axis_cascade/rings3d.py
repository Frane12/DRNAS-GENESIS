"""Three compact R3 vortex rings embedded in a periodic full 3DNS solver.
One actual velocity, passive material tags, full pressure source/receiver,
signed shell energy transfer tensors. Native CORE dealiased Mesh/Stage."""
import os
for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[v]='1'
import numpy as np
from pathlib import Path
import json,time,argparse,sys
from scipy import fft
from scipy.integrate import quad
def integration_root():
 if os.environ.get('DRNAS_INTEGRATION'):return os.environ['DRNAS_INTEGRATION']
 if os.environ.get('DRNAS_REPO'):return str(Path(os.environ['DRNAS_REPO'])/'runtime/core/integration')
 p=Path(__file__).resolve().parent
 for r in (p,*p.parents):
  if (r/'runtime/core/integration/fluid3d/simultaneous/flow.py').exists():return str(r/'runtime/core/integration')
 return str(p)
sys.path.insert(0,integration_root())
from fluid3d.simultaneous.flow import Mesh,Stage,cross,mv,sym
from fluid3d.simultaneous import CUTS
AX=(-3,-2,-1)
def bump(s):
 return np.exp(np.divide(-1.,1-s,out=np.full_like(s,-np.inf),where=s<1))
def config(gamma=3.0):
 c=np.array([[-1.25,0.,-.20],[.625,-1.08253175,.25],[.625,1.08253175,-.05]])
 n=np.array([[1.,.2,.30],[-.4,.85,-.45],[-.6,-.75,.65]])
 n/=np.linalg.norm(n,axis=1)[:,None]
 return dict(c=c,n=n,R=.72,a=.30,gamma=np.full(3,gamma))
def init(g,gamma):
 cfg=config(gamma);pad=np.array(g.shape)*2;gp=Mesh(pad,g.lens,limit=g.K)
 x=gp.phase/g.lens[:,None,None,None];x-=g.period[:,None,None,None]*np.rint(x/g.period[:,None,None,None]);omega=np.zeros_like(x);masks=[];pts=[];rings=[]
 R=cfg['R'];a=cfg['a'];C=1/(np.pi*a*a*quad(lambda s:np.exp(-1/(1-s)),0,1,epsabs=1e-14)[0])
 for c,n,G in zip(cfg['c'],cfg['n'],cfg['gamma']):
  d=x-c[:,None,None,None];z=np.sum(d*n[:,None,None,None],0);rad=d-n[:,None,None,None]*z;rs=np.sum(rad*rad,0)
  s=((rs-R*R)/(2*R*a))**2+(z/a)**2
  om=G*C*bump(s)*cross(n[:,None,None,None],d)/R;omega+=om;rings.append(om)
  aa=a*1.35;sm=((rs-R*R)/(2*R*aa))**2+(z/aa)**2
  masks.append(6*np.e*bump(sm))
  e=np.cross(n,np.array([0.,0.,1.]));e/=np.linalg.norm(e);pts.append(c+R*e)
 masks=np.array(masks);masks/=1+masks.sum(0)
 rh=gp.hat(omega);W=g.project(rh);W[:,g.q==0]=0
 a0=g.curl(W)*g.invq # curl(curl omega/k²) = omega
 a0=g.project(a0);a0[:,g.q==0]=0
 dye=gp.hat(masks)
 error=float(np.sqrt(np.mean(np.sum((gp.real(W)-omega)**2,0))/np.mean(np.sum(omega**2,0))))
 projection=float(np.sqrt(np.sum(g.weight*np.sum(abs(W-rh)**2,0))/np.sum(g.weight*np.sum(abs(rh)**2,0))))
 # Initial exact supporting tubes do not overlap at the fine sampling grid.
 support=np.array([np.sum(o*o,0)>1e-20 for o in rings])
 overlap=float(np.mean(support.sum(0)>1))
 meta=dict(centers=cfg['c'].tolist(),normals=cfg['n'].tolist(),radius=R,core=a,circulations=cfg['gamma'].tolist(),initial_omega_reconstruction_error=error,initial_solenoidal_projection_error=projection,initial_support_overlap=overlap)
 return a0,dye,np.array(pts).T%g.period[:,None],meta
def dye_rhs(s,h):
 return -1j*np.sum(s.g.k*s.g.hat(s.g.real(h)[:,None]*s.u),axis=1)
def full_step(g,s,d,x,dt):
 r1=dye_rhs(s,d);v1=g.point(s.a,x)
 b0=s.a+dt*s.R/2;b=Stage(g,b0,s.nu);r2=dye_rhs(b,d+dt*r1/2);v2=g.point(b0,x+dt*v1/2)
 c0=s.a+dt*b.R/2;c=Stage(g,c0,s.nu);r3=dye_rhs(c,d+dt*r2/2);v3=g.point(c0,x+dt*v2/2)
 d0=s.a+dt*c.R;z=Stage(g,d0,s.nu);r4=dye_rhs(z,d+dt*r3);v4=g.point(d0,x+dt*v3)
 rk=lambda a,b,c,d:dt*(a+2*b+2*c+d)/6
 # actual RK-stage energy and enstrophy tensor rates; no projected-away source.
 ratesE=[];ratesZ=[]
 for q in (s,b,c,z):
  ratesE.append(np.stack([g.pair(q.a,q.N),g.pair(q.a,-q.nu*g.q*q.a)]))
  ratesZ.append(np.stack([g.pair(q.w,g.curl(q.N)),g.pair(q.w,-q.nu*g.q*q.w)]))
 return g.project(s.a+rk(s.R,b.R,c.R,z.R)),d+rk(r1,r2,r3,r4),(x+rk(v1,v2,v3,v4))%g.period[:,None],rk(*ratesE),rk(*ratesZ)
def spatial_centers(g,hh):
 # circular centroids of the same advected soft material tags
 mass=np.mean(hh,axis=AX);cent=[]
 for i in range(3):
  z=np.mean(hh*np.exp(1j*g.phase[i]),axis=AX)
  cent.append(np.angle(z)/g.lens[i])
 c=np.array(cent).T
 return mass,c
def pair_transfers(g,s):
 # donor band b, receiving band a; full advector u (no restricted physics).
 elements=[]
 for b in range(len(CUTS)):
  ub=s.a*g.bins[b];trans=-g.hat(mv(g.gradient(ub),s.u));elements.append(g.pair(s.a,trans))
 # shape receiver, donor, i,j. pressure separately redistributes components.
 T=np.stack(elements,axis=1)
 p=-1j*g.k*s.pressure;Pr=g.pair(s.a,p);Vi=g.pair(s.a,-s.nu*g.q*s.a)
 actual=g.pair(s.a,s.R);res=actual-T.sum(1)-Pr-Vi
 return dict(adv=T.tolist(),pressure=Pr.tolist(),viscous=Vi.tolist(),projection=res.tolist(),actual=actual.tolist(),
 antisym_error=float(np.max(abs(T+T.swapaxes(0,1)))),pressure_trace_error=float(np.max(abs(np.trace(Pr,axis1=-2,axis2=-1)))),projection_error=float(np.max(abs(res))))
def basic(g,s,d,x,t,LE,LZ,initE,initZ,pressure=False):
 dy=g.real(d);mu=np.concatenate([dy,1-dy.sum(0)[None]])
 k=np.sum(s.u*s.u,0)/2;en=np.sum(s.omega*s.omega,0)/2
 E=np.trace(s.masses[0],axis1=-2,axis2=-1).sum();Z=np.trace(s.masses[1],axis1=-2,axis2=-1).sum();tail=float(np.sum(g.weight[g.edge]*np.sum(abs(s.w[:,g.edge])**2,0))/(2*Z))
 mass,cent=spatial_centers(g,dy)
 dist=cent[:,None]-cent[None];dist-=g.period*np.rint(dist/g.period);distance=np.linalg.norm(dist,axis=-1)
 v=g.point(s.w,x);A=g.point((1j*s.a[:,None]*g.k).reshape(9,-1),x).reshape(3,3,-1);S=sym(A)
 P=np.einsum('ip,ijp,jp->p',v,S,v);q=np.einsum('ijp,jip->p',A,A)
 row=dict(t=t,E=float(E),Z=float(Z),tail=tail,zone_E=np.mean(mu*k,axis=AX).tolist(),zone_Z=np.mean(mu*en,axis=AX).tolist(),zone_mass=np.mean(mu,axis=AX).tolist(),
  material_centroids=cent.tolist(),centroid_distances=distance.tolist(),mask_min=float(mu.min()),mask_max=float(mu.max()),marker=x.tolist(),marker_P=P.tolist(),marker_q=q.tolist(),marker_m=np.sum(v*v,axis=0).tolist(),
  shell_E=s.masses[0].tolist(),shell_Z=s.masses[1].tolist(),shell_E_integrated=LE.tolist(),shell_Z_integrated=LZ.tolist(),
  shell_E_defect=float(np.max(abs(s.masses[0]-initE-LE.sum(0)))),shell_Z_defect=float(np.max(abs(s.masses[1]-initZ-LZ.sum(0)))))
 row['shell_transfer']=pair_transfers(g,s)
 if pressure:row['full']=expanded(g,s,d)
 return row
def expanded(g,s,d):
 # Exact quadrature for q mask, pressure and receiver product up to 6K.
 # No Nyquist in odd expanded dimensions.
 shape=6*g.K+3;gp=Mesh(shape,g.lens,limit=g.K);f=lambda x:fft.rfftn(x,axes=AX,norm='forward');inv=lambda h:fft.irfftn(h,s=tuple(shape),axes=AX,norm='forward')
 kk=[np.fft.fftfreq(int(n),1/int(n)) for n in shape];kk[-1]=np.fft.rfftfreq(int(shape[-1]),1/int(shape[-1]));k=np.array(np.meshgrid(*kk,indexing='ij'))*g.lens[:,None,None,None];K2=np.sum(k*k,0);iq=np.divide(1.,K2,out=np.zeros_like(K2),where=K2>0)
 wgt=np.ones(K2.shape);wgt[:,:,1:]=2
 dy=gp.real(d);M=np.concatenate([dy,1-dy.sum(0)[None]]);dt_d=dye_rhs(s,d);dyt=gp.real(dt_d);Mt=np.concatenate([dyt,-dyt.sum(0)[None]])
 gr=gp.gradient(d);Gr=np.concatenate([gr,-gr.sum(0)[None]]);lm=gp.real(-g.q*d);Lm=np.concatenate([lm,-lm.sum(0)[None]])
 u=gp.real(s.a);ut=gp.real(s.R);A=gp.gradient(s.a);S=sym(A);w=gp.real(s.w);wt=gp.real(g.curl(s.R));B=gp.gradient(s.w)
 ug=np.sum(Gr*u,axis=1);Dm=Mt+ug
 qD=np.sum(S*S,axis=(0,1));qR=-np.sum(w*w,0)/2;q=qD+qR;P=np.einsum('i...,ij...,j...->...',w,S,w)
 sources=np.concatenate([f(M*qD),f(M*qR)]);qh=sources[:4]+sources[4:];p=inv(qh*iq).sum(0)
 # Actual RHS residual on expanded state; domain pressure force from total q
 fp=inv(-1j*k*iq*qh.sum(0));fv=gp.real(-s.nu*g.q*s.a);ru=ut+mv(A,u)-fp-fv
 vw=gp.real(-s.nu*g.q*s.w);rw=wt+mv(B,u)-mv(S,w)-vw
 kin=np.sum(u*u,0)/2;en=np.sum(w*w,0)/2
 avg=lambda a:np.mean(a,axis=AX)
 e_rate=avg(Mt*kin+M*np.sum(u*ut,0));z_rate=avg(Mt*en+M*np.sum(w*wt,0))
 eb=np.stack([avg(Dm*kin),avg(p*ug),s.nu*avg(Lm*kin),-s.nu*avg(M*np.sum(A*A,axis=(0,1))),avg(M*np.sum(u*ru,0))],1)
 zb=np.stack([avg(Dm*en),avg(M*P),s.nu*avg(Lm*en),-s.nu*avg(M*np.sum(B*B,axis=(0,1))),avg(M*np.sum(w*rw,0))],1)
 # Kinetic pressure work receives signed interface flux (distinct from Hessian work).
 pw=np.stack([avg(inv(qh[i]*iq)*ug) for i in range(4)],1)
 # Hessian contraction R_{receiver,source} for both source branches simultaneously.
 out=np.zeros((4,8,3,3));traceerr=0
 for i in range(3):
  for j in range(i,3):
   rec=f(M*w[i]*w[j]);symb=-k[i]*k[j]*iq
   z=-np.einsum('rxyz,sxyz,xyz->rs',rec.conj(),sources,symb*wgt,optimize=True).real
   out[:,:,i,j]=out[:,:,j,i]=z
 rd=out[:,:4];rr=out[:,4:];total=rd+rr
 direct=-avg(np.sum(w*mv(inv(-k[:,None]*k[None,:]*iq*qh.sum(0)),w),0))
 # sum all 9 components, not just trace.
 return dict(energy_terms=eb.tolist(),enstrophy_terms=zb.tolist(),energy_rate=e_rate.tolist(),enstrophy_rate=z_rate.tolist(),
  energy_error=float(np.max(abs(e_rate-eb.sum(1)))),enstrophy_error=float(np.max(abs(z_rate-zb.sum(1)))),
  kinetic_pressure_work=pw.tolist(),kinetic_pressure_closure=float(np.max(abs(pw.sum(0)))),H_receiver_source=total.tolist(),H_deformation=rd.tolist(),H_rotation=rr.tolist(),H_total_error=float(abs(total.sum()-direct)),
  fluid_projection_rms=float(np.sqrt(avg(np.sum(ru*ru,0)))),vorticity_projection_rms=float(np.sqrt(avg(np.sum(rw*rw,0)))),mask_material_residual_rms=np.sqrt(avg(Dm*Dm)).tolist(),
  q_identity_error=float(np.max(abs(q-np.einsum('ij...,ji...->...',A,A)))))
def run(N,nu,gamma,T,dt,cfl,sample,out,pressure_stride,tail_stop):
 g=Mesh([N]*3,[1.,1.,1.]);a,d,x,meta=init(g,gamma);s=Stage(g,a,nu);initE=s.masses[0].copy();initZ=s.masses[1].copy();LE=np.zeros((2,*initE.shape));LZ=np.zeros_like(LE);t=0.;steps=0;i=0;rows=[];begin=time.time();term='time horizon'
 def save():Path(out).write_text(json.dumps(dict(N=N,nu=nu,gamma=gamma,T=T,dt=dt,cfl=cfl,sample=sample,cuts=list(CUTS),meta=meta,rows=rows,steps=steps,elapsed=time.time()-begin,term=term),separators=(',',':'),allow_nan=False))
 for iteration in range(100000):
  s=Stage(g,a,nu)
  if t>=i*sample-1e-10 or t>=T-1e-10:
   row=basic(g,s,d,x,t,LE,LZ,initE,initZ,pressure=(i%pressure_stride==0 or t>=T-1e-10));rows.append(row);i+=1
   print(N,'t',round(t,4),'E',row['E'],'Z',row['Z'],'tail',row['tail'],'centerd',row['centroid_distances'][0][1:],'mask min',row['mask_min'],'elapsed',round(time.time()-begin,1),flush=True);save()
   if row['tail']>tail_stop:term='spectral edge warning';break
  if t>=T-1e-10:break
  speed=float(np.max(np.sum(abs(s.u)*(g.K*g.lens)[:,None,None,None],axis=0)))
  h=min(dt,cfl/max(speed,1e-12),.6/(nu*max(g.q)),T-t,i*sample-t)
  if h<1e-11:raise RuntimeError('step underflow')
  a,d,x,e,z=full_step(g,s,d,x,h);LE+=e;LZ+=z;t+=h;steps+=1
 save()
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',type=int,required=True);p.add_argument('--nu',type=float,default=.005);p.add_argument('--gamma',type=float,default=3.);p.add_argument('--T',type=float,default=1.6);p.add_argument('--dt',type=float,default=.012);p.add_argument('--cfl',type=float,default=.55);p.add_argument('--sample',type=float,default=.2);p.add_argument('--pressure-stride',type=int,default=2);p.add_argument('--tail-stop',type=float,default=.12);p.add_argument('--out',required=True);run(**vars(p.parse_args()))
