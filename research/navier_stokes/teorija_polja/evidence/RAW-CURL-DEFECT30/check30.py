"""Full retained periodic NS: optimal signed curl defect and high-sector exchange."""
import json, sys
from pathlib import Path
import numpy as np
from parent27 import NS,CUTS,NU,cross
T=.05; L=1.5; R=2.; WINDOWS=[0.,.025,.04]
KINDS=['plus_shell','plus_band','mixed_shell','plus_wide','generic']
CASES=[(24,.005,s) for s in KINDS]+[(32,.005,s) for s in KINDS]+[(32,.0025,s) for s in ['plus_band','plus_wide','generic']]
def inner(a,b):return float(np.vdot(a,b).real)
def curl(m,u):return 1j*cross(m.k,u)
def helic(m,u):
 c=curl(m,u)*np.divide(1,m.r,out=np.zeros_like(m.r),where=m.r>0);return (u+c)/2,(u-c)/2
def initial(m,kind):
 if kind=='generic':return m.initial(41628)
 src=NS(16);rng=np.random.default_rng(41630);p=src.proj(src.fft(rng.normal(size=src.k.shape)));pp,pm=helic(src,p)
 mask={'plus_shell':src.s==5,'mixed_shell':src.s==5,'plus_band':(src.s==5)|(src.s==6),'plus_wide':(src.s>=1)&(src.s<=9)}[kind]
 v=(p if kind=='mixed_shell' else pp)*mask;v*=np.sqrt(2/np.sum(abs(v)**2));out=np.zeros_like(m.k,dtype=complex)
 for i,j,l in np.argwhere(mask):
  k=src.k[:,i,j,l].astype(int);out[:,k[0]%m.n,k[1]%m.n,k[2]%m.n]=v[:,i,j,l]
 return out

def run(n,dt,kind):
 m=NS(n);u=initial(m,kind);steps=round(T/dt);dt=T/steps; high=m.r>L; out=m.r>R; ir=np.divide(1,m.r,out=np.zeros_like(m.r),where=m.r>0)
 heat=np.array([m.w*ir**2*(-np.expm1(-2*NU*(T-a)*m.s))*out for a in WINDOWS]);starts=[round(a/dt) for a in WINDOWS]
 budgets=np.zeros((len(starts),len(CUTS)));caps=np.zeros_like(budgets);ledger=np.zeros(5);rows=[];defects=dict(force=0.,Qdot=0.,mean_dot=0.,P_identity=0.,high_Qdot=0.,high_mean_dot=0.,high_self_transfer=0.,helicity_ledger=0.,Q_ledger=0.,high_Q_ledger=0.,high_mean_ledger=0.,mean_ledger=0.,force_cap=0.,edge=0.);stage_checks=0
 def production(v,ze):
  vp=m.phys(ze);return float(np.mean(np.sum(vp*sum(vp[j]*m.phys(1j*m.k[j]*v) for j in range(3)),axis=0)))
 def stats(v,N,highsector=False):
  om=curl(m,v);M0=inner(v,v);M1=inner(v,om);D=inner(om,om);M3=inner(om,m.s*v);lam=M1/M0;ze=om-lam*v;Q=inner(ze,ze);Rz=inner(ze,m.s*ze);rhs=N-NU*m.s*v
  Nself=m.N(v) if highsector else N;NL=N-Nself
  F= m.proj(m.fft(cross(m.phys(v),m.phys(ze))))
  prod=production(v,ze);inj=inner(curl(m,ze)-lam*ze,NL);pred_Qdot=2*(prod+inj-NU*Rz);direct_Qdot=2*inner(ze,curl(m,rhs)-lam*rhs)
  pred_ldot=2*(inner(ze,NL)-NU*(M3-lam*D))/M0;direct_ldot=2*(inner(om,rhs)-lam*inner(v,rhs))/M0
  P=production(v,om)
  defects['force']=max(defects['force'],float(np.max(abs(F-Nself))));prefix='high_' if highsector else ''
  defects[prefix+'Qdot']=max(defects[prefix+'Qdot'],abs(pred_Qdot-direct_Qdot));defects[prefix+'mean_dot']=max(defects[prefix+'mean_dot'],abs(pred_ldot-direct_ldot));defects['P_identity']=max(defects['P_identity'],abs(P-prod));defects['high_self_transfer']=max(defects['high_self_transfer'],abs(inner(ze,Nself)))
  assert abs(pred_Qdot-direct_Qdot)<2e-10 and abs(pred_ldot-direct_ldot)<2e-10 and abs(P-prod)<2e-10
  assert np.max(abs(F-Nself))<2e-12 and abs(inner(ze,Nself))<2e-10
  assert abs(Q-(D-M1*M1/M0))<2e-10
  return dict(M0=M0,M1=M1,D=D,lambda_opt=lam,Q=Q,Q_over_D=Q/D,production=prod,viscous=NU*Rz,low_injection=inj,mean_low_source=2*inner(ze,NL)/M0,Qdot=pred_Qdot,ldot=pred_ldot,M1dot=2*inner(om,rhs)),Nself,ze
 def stage(u,t):
  nonlocal stage_checks
  N=m.N(u);v=u*high; a,_,_=stats(u,N);b,NH,ze=stats(v,N*high,True)
  # Nself may have low outputs, orthogonal to the high field in the balance.
  f2=np.sum(abs(NH)**2,axis=0);l1=float(np.sum(np.sqrt(np.sum(abs(v)**2,axis=0))))
  fcap=l1*l1*b['Q']/(2*CUTS);actual=np.sum(m.w*ir**2*f2*out,axis=(1,2,3));assert np.all(actual<=fcap+1e-12);stage_checks+=len(CUTS)
  defects['force_cap']=max(defects['force_cap'],float(max(actual/(fcap+1e-300))))
  om=curl(m,u);defects['helicity_ledger']=max(defects['helicity_ledger'],abs(a['M1dot']+2*NU*inner(om,m.s*u)))
  ep,em=helic(m,u);np_,nm=helic(m,N);minus=.5*inner(em,em);minor_src=inner(nm,nm)
  e=np.sum(abs(u)**2,axis=0);edge=float(np.sum(e*m.s**2*(np.max(abs(m.k),axis=0)>=int(n/3)-1))/max(np.sum(e*m.s**2),1e-300));defects['edge']=max(defects['edge'],edge)
  rate=np.array([a['Qdot'],a['ldot'],b['Qdot'],b['ldot'],a['M1dot']]);return N-NU*m.s*u,a,b,f2,fcap,rate,minus,minor_src
 for j in range(steps+1):
  t=j*dt; a=stage(u,t);val=np.array([a[1]['Q'],a[1]['lambda_opt'],a[2]['Q'],a[2]['lambda_opt'],a[1]['M1']]);
  if j==0:initialval=val.copy();initialminor=a[7]
  delta=np.abs(val-initialval-ledger)
  for key,err in zip(['Q_ledger','mean_ledger','high_Q_ledger','high_mean_ledger','M1_integral'],delta):defects[key]=max(defects.get(key,0.),float(err))
  rows.append(dict(t=t,full=a[1],high=a[2],Eminus=a[6],minus_force_sq=a[7]));
  if j==steps:break
  b=stage(u+dt*a[0]/2,t+dt/2);c=stage(u+dt*b[0]/2,t+dt/2);d=stage(u+dt*c[0],t+dt)
  for x,coef in zip([a,b,c,d],[1,2,2,1]):
   wt=dt*coef/6;ledger+=wt*x[5]
   for iw,ja in enumerate(starts):
    if j>=ja:budgets[iw]+=wt*np.sum(heat[iw]*x[3],axis=(1,2,3));caps[iw]+=wt*x[4]
  u=m.proj(u+dt*(a[0]+2*b[0]+2*c[0]+d[0])/6)
 assert np.all(budgets<=caps+1e-12)
 first=rows[1];growth_ratio=first['Eminus']/(.5*initialminor*dt*dt) if kind in ('plus_band','plus_wide') else None
 return dict(n=n,dt=dt,kind=kind,stage_checks=stage_checks,window_checks=len(CUTS)*len(starts),defects=defects,rows=rows,budgets=budgets.tolist(),caps=caps.tolist(),early_minus_taylor_ratio=growth_ratio)
if __name__=='__main__':
 out=dict(scope='periodic retained Galerkin; no continuum certificate; R3 OPEN',K=CUTS.tolist(),L=L,R=R,windows=WINDOWS,nu=NU,T=T,cases=[])
 inds=range(len(CASES)) if len(sys.argv)==1 else [int(i) for i in sys.argv[1:]]
 for i in inds:
  d=run(*CASES[i]);out['cases'].append(d);print({k:v for k,v in d.items() if k not in ('rows','budgets','caps')},flush=True);Path(__file__).with_name('part'+str(i)+'.json').write_text(json.dumps(d,indent=2))
