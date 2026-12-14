"""Helical geometry and terminal force Gram ledger; periodic Galerkin only."""
import json,numpy as np
from pathlib import Path
from parent27 import NS,CUTS,NU,T,cross
L,R=1.5,2.; WINDOWS=[0.,.025,.04]
CASES=[(24,.005,s) for s in ('plus_shell','mixed_shell','plus_band','generic')]+[(32,.005,s) for s in ('plus_shell','mixed_shell','plus_band','generic')]+[(32,.0025,s) for s in ('mixed_shell','generic')]
def pair_check():
 rng=np.random.default_rng(41630);n=20000
 p=rng.normal(size=(n,3))*10**rng.uniform(-2,2,(n,1));q=rng.normal(size=(n,3))*10**rng.uniform(-2,2,(n,1))
 q[:1000]*=(np.linalg.norm(p[:1000],axis=1)/np.linalg.norm(q[:1000],axis=1))[:,None];q[1000:2000]=-p[1000:2000]+1e-4*q[1000:2000]
 P=np.linalg.norm(p,axis=1);Q=np.linalg.norm(q,axis=1);k=p+q;r=np.linalg.norm(k,axis=1);ph=p/P[:,None];qh=q/Q[:,None];kh=k/r[:,None];nn=np.cross(ph,kh);ns=np.linalg.norm(nn,axis=1);ss=ns*r/Q;nn/=ns[:,None];ep=np.cross(nn,ph);eq=np.cross(nn,qh);ek=np.cross(nn,kh)
 errs=[];pe=[];out=[];same=opp=0.
 for a in [-1,1]:
  for b in [-1,1]:
   v=(ep+1j*a*nn)/np.sqrt(2);w=(eq+1j*b*nn)/np.sqrt(2);cr=np.cross(v,w);pr=cr-kh*np.sum(kh*cr,axis=1)[:,None];exact=ss[:,None]/2*(nn-1j*((a*P+b*Q)/r)[:,None]*ek);rot=(b*Q-a*P)[:,None]*pr
   adv=-1j*(np.sum(q*v,axis=1)[:,None]*w+np.sum(p*w,axis=1)[:,None]*v);adv-=kh*np.sum(kh*adv,axis=1)[:,None];errs.append(float(max(np.linalg.norm(rot-adv,axis=1)/(P+Q))));pe.append(float(max(np.linalg.norm(pr-exact,axis=1))))
   for rho in [-1,1]:
    hk=(ek+1j*rho*nn)/np.sqrt(2);pred=-1j*ss/(2*np.sqrt(2))*((a*P+b*Q)/r+rho);out.append(float(max(abs(np.sum(hk.conj()*pr,axis=1)-pred))))
   f=float(max(np.linalg.norm(rot[:1000],axis=1)/(P[:1000]+Q[:1000])))
   if a==b:same=max(same,f)
   else:opp=max(opp,f)
 print("pair diagnostics",errs,pe,out,same,opp,flush=True)
 assert max(errs)<1e-10 and max(pe)<2e-8 and max(out)<2e-8 and same<1e-14 and opp>.1
 return dict(pairs=n,helicity_pair_cases=4*n,helicity_output_cases=8*n,scaled_adv_rot=max(errs),projection_error=max(pe),output_error=max(out),equal_radius_same=same,equal_radius_opposite=opp)
def helic(m,u):
 ir=np.divide(1,m.r,out=np.zeros_like(m.r),where=m.r>0);c=1j*cross(m.k,u)*ir;return (u+c)/2,(u-c)/2
def initial(m,kind):
 if kind=='generic':return m.initial(41628)
 src=NS(16);rng=np.random.default_rng(41630);p=src.proj(src.fft(rng.normal(size=src.k.shape)));pp,pm=helic(src,p)
 v={'plus_shell':pp*(src.s==5),'mixed_shell':(pp+pm)*(src.s==5),'plus_band':pp*((src.s==5)|(src.s==6))}[kind];v*=np.sqrt(2/np.sum(abs(v)**2));out=np.zeros_like(m.k,dtype=complex)
 for i,j,l in np.argwhere(src.s<=6):
  k=src.k[:,i,j,l].astype(int);out[:,k[0]%m.n,k[1]%m.n,k[2]%m.n]=v[:,i,j,l]
 return out
def run(n,dt,kind):
 m=NS(n);u=initial(m,kind);u0=u.copy();steps=round(T/dt);dt=T/steps;starts=[round(a/dt) for a in WINDOWS];r=m.r;s=m.s;high=r>L;oh=r>R;ir=np.divide(1,r,out=np.zeros_like(r),where=r>0);shell=(s>=5)&(s<=6)
 heat=np.array([m.w*ir**2*(-np.expm1(-2*NU*(T-a)*s))*oh for a in WINDOWS]);gram=np.zeros((len(starts),len(CUTS),3,3));direct=np.zeros((len(starts),len(CUTS)));vec=np.zeros((len(starts),3,*u.shape),complex);vecfull=np.zeros((len(starts),*u.shape),complex);shellB=np.zeros_like(direct);shellCap=shellB.copy();dct=dict(helicity=0.,split=0.,advection=0.,shell_ratio=0.,edge=0.,div=0.);stage_checks=0
 def stage(u,t,independent=False):
  nonlocal stage_checks
  z=u*high;zp,zm=helic(m,z);wp=1j*cross(m.k,zp);wm=1j*cross(m.k,zm);p,mn,pp,mm=map(m.phys,[zp,zm,wp,wm]);c=m.proj(m.fft(cross(p,pp)));d=m.proj(m.fft(cross(mn,mm)));e=m.proj(m.fft(cross(p,mm)+cross(mn,pp)));fs=np.stack([c,d,e]);full=m.N(z)
  dct['split']=max(dct['split'],float(np.max(abs(full-fs.sum(axis=0)))));dct['helicity']=max(dct['helicity'],float(np.max(abs(wp-r*zp))),float(np.max(abs(wm+r*zm))));assert dct['split']<1e-10
  if independent:
   zz=m.phys(z);adv=-m.proj(m.fft(sum(zz[j]*m.phys(1j*m.k[j]*z) for j in range(3))));dct['advection']=max(dct['advection'],float(np.max(abs(full-adv))));assert dct['advection']<1e-10
  sc=zp*shell;nc=m.N(sc)*oh;dsc=np.sum(abs(sc)**2,axis=0);sf=np.sum(m.w*ir**2*np.sum(abs(nc)**2,axis=0),axis=(1,2,3));l1=float(np.sum(np.sqrt(dsc)));cap=2*((np.sqrt(6)-np.sqrt(5))/R)**2*l1*l1*np.sum(m.w*dsc,axis=(1,2,3));assert np.all(sf<=cap+1e-20);dct['shell_ratio']=max(dct['shell_ratio'],float(max(sf/(cap+1e-300))));stage_checks+=len(CUTS)
  eu=np.sum(abs(u)**2,axis=0);dct['edge']=max(dct['edge'],float(np.sum(eu*s**2*(np.max(abs(m.k),axis=0)>=int(n/3)-1))/max(np.sum(eu*s**2),1e-300)));dct['div']=max(dct['div'],float(np.max(abs(np.sum(m.k*u,axis=0)))))
  diag=dict(E=float(eu.sum()/2),N_norm=float(np.linalg.norm(full)),channel_norms=[float(np.linalg.norm(x)) for x in fs],helicity_plus=float(np.sum(abs(zp)**2)/max(np.sum(abs(z)**2),1e-300)),shell_force=sf.tolist(),shell_cap=cap.tolist())
  dens=np.empty((3,3,*s.shape))
  for i in range(3):
   for j in range(i,3):dens[i,j]=dens[j,i]=np.sum((fs[i].conj()*fs[j]).real,axis=0)
  return m.N(u)-NU*s*u,fs*oh,full*oh,dens,np.sum(abs(full)**2,axis=0),sf,cap,diag
 for j in range(steps+1):
  t=j*dt;a=stage(u,t,independent=j in (0,steps))
  if j==0:initial_diag=a[-1]
  if j==steps:final_diag=a[-1];break
  b=stage(u+.5*dt*a[0],t+.5*dt);c=stage(u+.5*dt*b[0],t+.5*dt);d=stage(u+dt*c[0],t+dt)
  for jw,ja in enumerate(starts):
   if j<ja:continue
   for val,coef,tt in zip([a,b,c,d],[1,2,2,1],[t,t+dt/2,t+dt/2,t+dt]):
    f=coef*dt/6;th=np.exp(-NU*(T-tt)*s);vec[jw]+=f*th*val[1];vecfull[jw]+=f*th*val[2];gram[jw]+=f*np.einsum('kxyz,ijxyz->kij',heat[jw],val[3]);direct[jw]+=f*np.sum(heat[jw]*val[4],axis=(1,2,3));shellB[jw]+=f*val[5];shellCap[jw]+=f*val[6]
  u=m.proj(u+dt*(a[0]+2*b[0]+2*c[0]+d[0])/6)
 rows=[];dct['gram']=0.;dct['vector_split']=0.
 for j,a in enumerate(WINDOWS):
  B=gram[j].sum(axis=(1,2));diag=np.diagonal(gram[j],axis1=1,axis2=2);ds=diag.sum(axis=1);Bvec=np.sum(m.w*np.sum(abs(vecfull[j])**2,axis=0),axis=(1,2,3));parts=np.stack([np.sum(m.w*np.sum(abs(v)**2,axis=0),axis=(1,2,3)) for v in vec[j]],axis=1);delta=vecfull[j]-vec[j].sum(axis=0);dct['vector_split']=max(dct['vector_split'],float(np.sqrt(max(np.sum(m.w*np.sum(abs(delta)**2,axis=0),axis=(1,2,3))))));dct['gram']=max(dct['gram'],float(max(abs(B-direct[j]))));assert np.all(Bvec<=B/(2*NU)+1e-12);assert np.all(parts<=diag/(2*NU)+1e-12);assert np.min(np.linalg.eigvalsh(gram[j]))>-1e-12;assert dct['gram']<1e-12
  rows.append(dict(a=a,K=CUTS.tolist(),gram=gram[j].tolist(),budget=B.tolist(),diagonal_budget=diag.tolist(),cross_budget=(B-ds).tolist(),budget_over_diagonal=np.divide(B,ds,out=np.zeros_like(B),where=ds>1e-25).tolist(),vector_norm=np.sqrt(Bvec).tolist(),shell_unheated_budget=shellB[j].tolist(),shell_unheated_cap=shellCap[j].tolist()))
 he=float(np.linalg.norm(u-np.exp(-NU*T*s)*u0)) if kind=='plus_shell' else None
 if he is not None:assert he<1e-8
 return dict(n=n,dt=dt,kind=kind,initial=initial_diag,final=final_diag,stage_checks=stage_checks,window_checks=len(CUTS)*len(starts),defects=dct,pure_shell_heat_error=he,rows=rows)
if __name__=='__main__':
 out=dict(scope='periodic retained Galerkin; R3 OPEN',pair=pair_check(),cases=[]);print(out['pair'],flush=True)
 for case in CASES:
  d=run(*case);out['cases'].append(d);print({k:v for k,v in d.items() if k!='rows'},flush=True);Path(__file__).with_name('result.json').write_text(json.dumps(out,indent=2))
