"""Sampled signed transverse/parallel exchange, no evolution, accepted rank3 NPZ.
Full pressure from padded quadratic Lamb field. All integral values spatial means
on (0,2π)^3, matching source normalization. Non-smooth masks evaluated by grid quadrature.
"""
import numpy as np, scipy.fft as fft, zipfile, io, hashlib, csv, json, pathlib, sys, resource
def cr(a,b,i):
 j=(i+1)%3;k=(i+2)%3
 return a[j]*b[k]-a[k]*b[j]
def inner(a,b):
 return float(np.sum(a*b))
def dot(a,b):
 d=a[0]*b[0];d+=a[1]*b[1];d+=a[2]*b[2];return d
def keys(n):
 k=np.fft.fftfreq(n,1/n).round();z=np.fft.rfftfreq(n,1/n).round()
 return [k[:,None,None],k[None,:,None],z[None,None,:]]
def embed(u,n,K,m):
 q=np.zeros((m,m,m//2+1),complex)
 for x,X in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(m-K,m))]:
  for y,Y in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(m-K,m))]:
   q[X,Y,:K+1]=u[x,y,:K+1]
 return q
def audit(h,n,K,nu,Ereported,Zreported,Hreported,m,N):
 assert m>4*K and m%2==0
 ks=keys(m);k2=sum(x*x for x in ks);weights_fft=np.where((ks[2]==0)|(ks[2]==m/2),1.,2.)
 def inv(x):return fft.irfftn(x,s=(m,)*3,norm='forward',workers=1)
 def fw(x):return fft.rfftn(x,norm='forward',workers=1)
 uh=[embed(x,n,K,m) for x in h];wh=[1j*cr(ks,uh,i) for i in range(3)]
 u=[inv(x) for x in uh];om=[inv(x) for x in wh]
 u2=dot(u,u);r2=dot(om,om);g=dot(u,om)
 E=.5*float(u2.mean());Z=float(r2.mean())
 assert abs(E-Ereported)<1e-8*E and abs(Z-Zreported)<1e-8*Z
 ell=2*nu*nu*N/E
 # Compute full quadratic Lamb field one component at a time (retain no full L array).
 L2=np.zeros_like(u2);kl=np.zeros_like(uh[0]);P=A2=0.
 for i in range(3):
  li=cr(u,om,i);L2+=li*li;lh=fw(li);del li
  kl+=ks[i]*lh
  P+=float(np.sum((uh[i].conj()*lh).real*k2*weights_fft))
  A2+=float(np.sum((np.abs(uh[i])**2)*k2*k2*weights_fft))
  del lh
 H=P-nu*A2
 assert abs(H-Hreported)<1e-7*max(1.,abs(Hreported))
 chi=L2-ell*r2
 eta=(u2-ell)*r2
 slabs=[slice(i,min(i+8,m)) for i in range(0,m,8)]
 polerr=max(float(np.max(np.abs(eta[s]-chi[s]-g[s]**2))) for s in slabs)/max(1.,float(np.max(np.abs(eta))))
 B=chi>0;C=eta>0;CB=C&~B;A=~C
 assert not np.any(B&~C)
 regions={'B':B,'C_minus_B':CB,'C':C,'outside_C':A}
 weights={k:float(np.mean(v)) for k,v in regions.items()}
 def integr(x):return {k:float(np.sum(x,where=v))/x.size for k,v in regions.items()}
 SB=integr(chi)['B']/N**2;SC=integr(eta)['C']/N**2
 SPar=sum(float(np.sum(np.minimum(g[s]**2,np.maximum(eta[s],0)))) for s in slabs)/m**3/N**2
 fractions={k:v/Z for k,v in integr(r2).items()}
 BB=integr(L2)['B'];del chi,eta,L2
 Hb=Misb=0.;meanfreq=Z/(2*E)
 for i in range(3):
  ci=inv(k2*uh[i])-meanfreq*u[i];li=cr(u,om,i)
  for s in slabs:
   Hb+=float(np.sum(li[s]*ci[s]-nu*ci[s]*ci[s],where=B[s]))/m**3
   Misb+=nu*float(np.sum((ci[s]-li[s]/(2*nu))**2,where=B[s]))/m**3
  del ci,li
 d0=nu*Z*Z/(2*E);Kexc=H-d0;Q=H/d0
 mismatch=dict(B_B=BB,Mismatch_B=Misb,delta_B=4*nu*Misb/BB,H_B=Hb,K_upper=Hb-d0,Kactual=Kexc,d0=d0,loose_term=N**2*SB/(4*nu),identity_res=(Hb-d0)-(N**2*SB/(4*nu)-d0*(1-fractions['B'])-Misb))
 gamma=nu*Z/E;rho_p=2*Kexc/Z;ell_p=ell*(rho_p+2*gamma)
 kl=np.divide(kl,k2,out=kl,where=k2>0);kl[0,0,0]=0
 p=-1j*kl-fw(.5*u2);del kl
 src={}
 def addblock(name,x,s):
  if name not in src:src[name]={k:0. for k in regions}
  for k,mask in regions.items():src[name][k]+=float(np.sum(x,where=mask[s]))/m**3
 for i in range(3):
  dp=inv(1j*ks[i]*p)
  for s in slabs:
   addblock('eta_pressure',-2*r2[s]*u[i][s]*dp[s],s)
   addblock('g_pressure',-2*g[s]*om[i][s]*dp[s],s)
   addblock('chi_pressure',(-2*r2[s]*u[i][s]+2*g[s]*om[i][s])*dp[s],s)
  del dp
 del p
 # Each gradient axis reconstructed in full, with every signed contraction
 # accumulated in thin slabs to avoid simultaneous full-volume temporaries.
 aqtot=np.zeros_like(u2);artot=np.zeros_like(u2);dotamp=np.zeros_like(u2)
 for j in range(3):
  du=[inv(1j*ks[j]*uh[i]) for i in range(3)]
  dw=[inv(1j*ks[j]*wh[i]) for i in range(3)]
  for s in slabs:
   us=[x[s] for x in u];os=[x[s] for x in om];ds=[x[s] for x in du];ws=[x[s] for x in dw]
   rr=r2[s];gg=g[s];uu=u2[s];gs=gg*gg
   du2=dot(ds,ds);dw2=dot(ws,ws);du_dw=dot(ds,ws)
   # Sω=(∇u)ω exactly, since Ωω=0; accumulate linear in derivative axis j.
   ow=dot(os,ds)*os[j];uw=dot(us,ds)*os[j]
   gr=np.divide(gs,rr,out=np.zeros_like(rr),where=rr>0)
   addblock('chi_aligned',2*ow*(uu-ell-gr),s)
   addblock('g_aligned',2*ow*gr,s)
   rot=2*(gg*uw-gr*ow)
   addblock('chi_rot',-rot,s);addblock('g_rot',rot,s)
   addblock('eta_aligned',2*(uu-ell)*ow,s)
   addblock('eta_visc_u_diag',-2*nu*rr*du2,s)
   addblock('eta_visc_omega_diag',-2*nu*(uu-ell)*dw2,s)
   duq=dot(us,ds);dwr=dot(os,ws)
   aq=np.divide(duq*duq,uu,out=np.zeros_like(uu),where=uu>0)
   ar=np.divide(dwr*dwr,rr,out=np.zeros_like(rr),where=rr>0)
   aqtot[s]+=aq;artot[s]+=ar;dotamp[s]+=np.divide(duq*dwr,np.sqrt(uu*rr),out=np.zeros_like(uu),where=(uu*rr)>0)
   addblock('eta_visc_u_direction',-2*nu*rr*(du2-aq),s)
   addblock('eta_visc_u_amplitude',-2*nu*rr*aq,s)
   addblock('eta_visc_omega_direction',-2*nu*(uu-ell)*(dw2-ar),s)
   addblock('eta_visc_omega_amplitude',-2*nu*(uu-ell)*ar,s)
   addblock('eta_visc_mixed_amplitude',-8*nu*duq*dwr,s)
   addblock('g_visc_mixed',-4*nu*gg*du_dw,s)
   addblock('g_visc_grad',-2*nu*(dot(ds,os)+dot(us,ws))**2,s)
   addblock('chi_visc_cut_diag',2*nu*ell*dw2,s)
   for i in range(3):
    addblock('chi_visc_mixed_cross',-4*nu*cr(us,os,i)*cr(ds,ws,i),s)
    addblock('chi_visc_grad_L',-2*nu*(cr(ds,os,i)+cr(us,ws,i))**2,s)
  del du,dw
 # Amplitude anti-alignment sectors on C, exact sampled local sign checks.
 anti={name:dict(volume=0.,enstrophy_fraction=0.,amp_diffusion=0.,positive_amp_volume=0.) for name in ['weak_half','weak_remaining','open_strong']}
 for s in slabs:
  uu=u2[s];rr=r2[s];ss=uu-ell;aq=aqtot[s];ar=artot[s];da=dotamp[s];cc=np.divide(-da,np.sqrt(aq*ar),out=np.zeros_like(da),where=aq*ar>0)
  thresh=np.sqrt(np.maximum(ss,0))/np.sqrt(np.maximum(uu,1e-300));quad=rr*aq+ss*ar+4*np.sqrt(uu*rr)*da;damp=-2*nu*quad/N**2
  masks={'weak_half':C[s]&(cc<=thresh/4),'weak_remaining':C[s]&(cc>thresh/4)&(cc<=thresh/2),'open_strong':C[s]&(cc>thresh/2)}
  for name,mask in masks.items():
   anti[name]['volume']+=float(np.count_nonzero(mask))/m**3;anti[name]['enstrophy_fraction']+=float(np.sum(rr,where=mask))/m**3/Z;anti[name]['amp_diffusion']+=float(np.sum(damp,where=mask))/m**3;anti[name]['positive_amp_volume']+=float(np.count_nonzero(mask&(damp>1e-12)))/m**3
 names_chi=['chi_pressure','chi_aligned','chi_rot','chi_visc_mixed_cross','chi_visc_grad_L','chi_visc_cut_diag']
 names_g=['g_pressure','g_aligned','g_rot','g_visc_mixed','g_visc_grad']
 names_eta=['eta_pressure','eta_aligned','eta_visc_u_diag','eta_visc_omega_diag','eta_visc_mixed_amplitude']
 total={k:{'Qchi':sum(src[x][k] for x in names_chi)/N**2,'Qg2':sum(src[x][k] for x in names_g)/N**2,'Qeta':sum(src[x][k] for x in names_eta)/N**2} for k in regions}
 for k,x in total.items():x['identity_residual']=x['Qeta']-x['Qchi']-x['Qg2']
 normsrc={name:{k:z/N**2 for k,z in v.items()} for name,v in src.items()}
 theta=[]
 for th in [0.,.25,.5,.75,1.]:
  Sth=SB+th*SPar;sourceB=total['B']['Qchi']+th*total['B']['Qg2'];sourceCB=th*total['C_minus_B']['Qeta'];source=sourceB+sourceCB
  norm_sink=2*(rho_p+gamma)*Sth
  cutoff_sink=ell_p/N**2*Z*(fractions['B']+th*fractions['C_minus_B'])
  theta.append(dict(theta=th,S=Sth,source_B=sourceB,source_C_minus_B=sourceCB,source=source,normalization_sink=norm_sink,cutoff_sink=cutoff_sink,interior_minus_sinks=source-norm_sink-cutoff_sink,jp=Kexc**2/Z**3,stock_bound=Z*Sth**2/(16*nu**2)))
 return dict(m=m,n=n,cut=K,nu=nu,E=E,Z=Z,H=H,P=P,D=nu*A2,K_excess=Kexc,Q=Q,N=N,ell=ell,rho_prime_sample=rho_p,gamma=gamma,ell_prime_sample=ell_p,volumes=weights,enstrophy_fractions=fractions,anti_alignment=anti,mismatch_B=mismatch,stocks={'S_B':SB,'S_parallel':SPar,'S_C':SC,'stock_identity_residual':SC-SB-SPar},polynomial_identity_relative_max=polerr,raw_source=src,normalized_source=normsrc,total_sources=total,theta=theta,peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
if __name__=='__main__':
 path=pathlib.Path(sys.argv[1]);lane=sys.argv[2];m=int(sys.argv[3])
 with zipfile.ZipFile(path) as z:
  report=json.loads(z.read(lane+'/report.json'));segment=report['segments'][-1];tag='segment_%02d'%(len(report['segments'])-1);accepted=segment['accepted_last']
  ckbytes=z.read(lane+'/'+tag+'_accepted.npz');assert hashlib.sha256(ckbytes).hexdigest()==segment['checkpoint_sha256']
  with np.load(io.BytesIO(ckbytes),allow_pickle=False) as ck:
   h=ck['u']; n=int(ck['n']);K=int(ck['cut']);nu=float(ck['nu']);t=float(ck['t'])
  del ckbytes
  rows=[]
  for i in range(len(report['segments'])):
   rows.extend(r for r in csv.DictReader(io.StringIO(z.read(lane+'/segment_%02d.csv'%i).decode())) if r['gate_pass']=='True')
  prod=[float(r['E'])*float(r['Z']) for r in rows]
  assert all(y>=x-1e-8 for x,y in zip(prod,prod[1:]))
  E=float(accepted['E']);Z=float(accepted['Z']);H=float(accepted['H']);N=max(prod)/E
  r=audit(h,n,K,nu,E,Z,H,m,N);r.update(lane=lane,t=t,artifact=path.name,checkpoint_sha256=segment['checkpoint_sha256'],sampled_record_products=prod)
  print(json.dumps(r),flush=True)
