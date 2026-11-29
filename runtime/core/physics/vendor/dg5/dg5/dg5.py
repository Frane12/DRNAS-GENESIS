"""DG5 standalone: generated adiabatic unified fluids, DESI BAO profile,
controlled late-time subhorizon growth audit. No full cosmological likelihood."""
import json, hashlib, time, csv
from pathlib import Path
import numpy as np
from scipy.linalg import block_diag
from scipy.optimize import minimize_scalar
from scipy.integrate import solve_ivp
from numpy.polynomial.legendre import leggauss
P=Path(__file__).resolve().parent; start=time.time()
ob=.049; ou=1-ob; om=.315; B0=(om-ob)/ou; H0=67.4; c=299792.458; sig8=.811
prev=json.loads((P/'dg4_evidence.json').read_text()); assert prev['checks']['exact_background'] and prev['selected_all']=='LambdaCDM'
# F=rho/rho_u0, Q=-dF/dln(a), cs2=dp/drho. p/rho_u0=-F+Q/3.
def state(f,t,m,B,a):
    f,t,m,B,a=np.broadcast_arrays(f,t,m,B,a); F=np.empty_like(a,dtype=float); Q=F.copy(); S=F.copy()
    ix=f==0; e=3*(1+t[ix]); v=B[ix]*a[ix]**(-e); F[ix]=1-B[ix]+v; Q[ix]=e*v; S[ix]=t[ix]
    ix=f==1; e=1+t[ix]; v=(B[ix]*a[ix]**-3)**e; A=1-B[ix]**e; h=v+A; F[ix]=h**(1/e); Q[ix]=3*F[ix]*v/h; S[ix]=t[ix]*A/h
    ix=f==2; v=B[ix]*a[ix]**-3; u=t[ix]*a[ix]**(-m[ix]); F[ix]=1-B[ix]-t[ix]+v+u; Q[ix]=3*v+m[ix]*u; S[ix]=m[ix]*(m[ix]-3)*u/(3*Q[ix]); return F,Q,S
# Public DESI DR2 Table 4, verified against source, same as DG4.
d=np.loadtxt(P/'desi_dr2.csv',delimiter=',',skiprows=2); z=d[:,0]; y=[];cov=[]
for _,v,s,h,u,r in d:
    y.append(v)
    if u:y.append(h);cov.append([[s*s,r*s*u],[r*s*u,u*u]])
    else:cov.append([[s*s]])
y=np.array(y); C=block_diag(*cov); W=np.linalg.inv(C); n,w=leggauss(48); zq=z[:,None]*(n+1)/2; wq=z[:,None]*w/2

def bao(f,t,m,B):
    def E(z):
        a=1/(1+z); F,_,_=state(f,t,m,B,a); e=ob*a**-3+ou*F
        if np.any(F<=0) or np.any(e<=0):return None
        return np.sqrt(e)
    ez=E(z); eq=E(zq)
    if ez is None or eq is None:return 1e30,0.
    dh=1/ez; dm=np.sum(wq/eq,axis=1); s=np.empty(len(y));s[0]=(z[0]*dh[0]*dm[0]**2)**(1/3);s[1::2]=dm[1:];s[2::2]=dh[1:]; A=float(s@W@y/(s@W@s)); r=A*s-y
    return float(r@W@r),A
amp=np.unique(np.r_[np.geomspace(1e-9,1e-2,29),.03,.1,.3,.8]); specs=[(0,0.,0.)]
for f in (0,1):specs += [(f,float(s*t),0.) for t in amp for s in [-1,1]]
for m in [.5,1.,1.5,2.,2.5,3.5,4.,4.5,5.,6.]:specs += [(2,float(s*t),m) for t in amp for s in [-1,1]]
f,t,m=np.array(specs).T; f=f.astype(int); N=len(f); eps=1e-12
# Fixed reference matter density in growth audit; independently profile B in BAO.
agrid=np.geomspace(.02,1,500); F,Q,S=state(f[:,None],t[:,None],m[:,None],B0,agrid[None,:]);
ok=(np.all(np.isfinite(F)&np.isfinite(Q)&np.isfinite(S),axis=1)&(F.min(axis=1)>0)&(Q.min(axis=1)>0)&(S.min(axis=1)>=-eps)&(S.max(axis=1)<=1+eps))
Fe,Qe,Se=state(f,t,m,B0,.001); early=ok&(np.abs(Fe/(B0*1e9)-1)<=.05)&(np.abs(-1+Qe/(3*Fe))<=.01)&(Se>=-eps)&(Se<=1+eps)
rows=[]; family=['affine','Chaplygin','density-sum']
for i,(ff,tt,mm) in enumerate(specs):
    ch,A=bao(ff,tt,mm,B0)
    fit=minimize_scalar(lambda b:bao(ff,tt,mm,b)[0],bounds=(.15,.45),method='bounded',options={'xatol':1e-7})
    fq,aq=bao(ff,tt,mm,fit.x)
    rows.append(dict(id=i,family=family[ff],t=tt,m=mm,bao_chi2_fixed=ch,bao_A_fixed=A,bao_chi2_profile=fq,bao_B_profile=float(fit.x),bao_A_profile=aq,stable_sampled=bool(ok[i]),early_guard=bool(early[i]),cs2_today=float(S[i,-1]),cs2_max=float(np.max(S[i])),early_density_ratio=float(Fe[i]/(B0*1e9))))
print('Generated',N,'stable',int(ok.sum()),'early pass',int(early.sum()),flush=True)
ids=np.flatnonzero(early); ff=f[ids,None]; tt=t[ids,None]; mm=m[ids,None]; ks=np.array([.02,.05,.1,.2]); kphys=ks*H0/100; a0=.02; x0=np.log(a0)
# D_u=delta_u/(1+w), prime d/dln a; linear subhorizon adiabatic fluid.
# D_b''=-(2+H'/H)D_b'+source; D_u''=-(2+H'/H-3cs2)D_u' -cs2*(ck/aH)^2*D_u+source.
# source=3/2 (Omega_b D_b + Omega_u(1+w)D_u). Same initial amplitudes and velocities.
def coeff(x):
    a=np.exp(x); F,Q,S=state(ff,tt,mm,B0,a); eb=ob*a**-3; E2=eb+ou*F; h=-.5*(3*eb+ou*Q)/E2
    return 2+h, np.maximum(S,0), 1.5*eb/E2, .5*ou*Q/E2, (c*kphys[None,:]/(a*H0*np.sqrt(E2)))**2

def deriv(v,co):
    fr,s,gb,gu,kk=co; db,vb,du,vu=v; g=gb*db+gu*du
    return np.array([vb,-fr*vb+g,vu,-(fr-3*s)*vu-s*kk*du+g])
bz,by,bst,bsy=np.loadtxt(P/'boss_dr12.csv',delimiter=',',skiprows=2).T
endpoints=sorted(np.r_[-np.log1p(bz),0.]); maxfreq=max(float(np.sqrt(np.max(co[1]*co[-1]))) for co in [coeff(x) for x in np.linspace(x0,0,300)])
step=min(.004,.20/max(maxfreq,1.)); print('growth models',len(ids),'max frequency',maxfreq,'step',step,flush=True)
def integrate(step):
    v=np.ones((4,len(ids),len(ks)))*a0; x=x0; saved=[]
    for end in endpoints:
        nn=int(np.ceil((end-x)/step)); h=(end-x)/nn; c0=coeff(x)
        for j in range(nn):
            cm=coeff(x+h/2); ce=coeff(x+h); k1=deriv(v,c0); k2=deriv(v+h*k1/2,cm); k3=deriv(v+h*k2/2,cm); k4=deriv(v+h*k3,ce); v=v+h*(k1+2*k2+2*k3+k4)/6; x+=h;c0=ce
        x=end; saved.append(v.copy())
    return np.array(saved)
coarse=integrate(step); fine=integrate(step/2); ref=fine[-1,0,0,0]; assert ids[0]==0
# Gravitating density contrast numerator, relative to LCDM at a=1, same IC.
F1,Q1,S1=state(ff,tt,mm,B0,1.); source=ob*fine[-1,0]+ou*Q1/3*fine[-1,2]; ratios=source/source[0]; b_ratio=fine[-1,0]/ref
# BOSS velocity proxy ONLY, not a scale-dependent RSD likelihood.
proxy=(sig8*fine[:-1,1]/ref)[::-1]; residual=(proxy-by[:,None,None])/np.hypot(bst,bsy)[:,None,None]
err=np.max(np.abs(fine-coarse),axis=(0,1,3))/ref
def lcdm(x,v):
    a=np.exp(x); q=om*a**-3/(om*a**-3+1-om);return [v[1],-(2-1.5*q)*v[1]+1.5*q*v[0]]
exact=solve_ivp(lcdm,(x0,0),[a0,a0],rtol=1e-12,atol=1e-13).y[0,-1]
for j,i in enumerate(ids):
    r=rows[i]; fu0,fu1,fu2=state(f[i],t[i],m[i],B0,np.geomspace(1,10,400)); fu=bool(np.all(np.isfinite(fu0)&np.isfinite(fu1)&np.isfinite(fu2)&(fu0>0)&(fu1>0)&(fu2>=-eps)&(fu2<=1+eps)))
    delta=float(np.max(np.abs(ratios[j]-1))); r.update(source_ratio=ratios[j].tolist(),baryon_ratio=b_ratio[j].tolist(),max_source_deviation=delta,growth_5pct=bool(delta<=.05),growth_1pct=bool(delta<=.01),boss_proxy=proxy[:,j,:].tolist(),boss_max_marginal_residual=float(np.max(np.abs(residual[:,j,:]))),rk_error=float(err[j]),future_guard=fu)
base=rows[0]; viable=[r for r in rows if r.get('growth_5pct') and r['bao_chi2_fixed']<=base['bao_chi2_fixed']+4 and r['rk_error']<1e-4]
byfam={}
for nm in family:
    vv=[r for r in viable if r['family']==nm]; rr=[r for r in rows if r['family']==nm and r.get('early_guard')]; byfam[nm]={'generated':sum(r['family']==nm for r in rows),'stable':sum(r['family']==nm and r['stable_sampled'] for r in rows),'early':len(rr),'viable':len(vv),'max_cs_viable':max(vv,key=lambda r:r['cs2_today']) if vv else None,'best_BAO_stable':min(rr,key=lambda r:r['bao_chi2_profile']) if rr else None,'best_BAO_all':min([r for r in rows if r['family']==nm],key=lambda r:r['bao_chi2_profile'])}
# Verify affine P(X)=K X^n-rho_L, n=(1+s)/(2s), with log X(a)=-6s ln a.
s=np.array([1e-8,1e-5,.01,.3]); n=(1+s)/(2*s); a=np.geomspace(.02,1,100); xlog=-6*s[:,None]*np.log(a); term=s[:,None]*B0*np.exp(n[:,None]*xlog); pr=term-(1-B0); rh=(2*n[:,None]-1)*term+(1-B0); rf,rq,rs=state(0,s[:,None],0,B0,a)
checks={'dg4_memory_loaded':True,'positive_BAO_covariance':bool(np.linalg.eigvalsh(C).min()>0),'lcdm_growth_reference':bool(abs(ref/exact-1)<1e-8),'lcdm_k_independence':bool(np.max(np.abs(fine[-1,:,0,:]-fine[-1,:,0,:1]))<1e-12),'rk4_convergence_viable':all(r['rk_error']<1e-4 for r in viable),'affine_lagrangian_density':bool(np.max(np.abs(rh/rf-1))<1e-12),'affine_lagrangian_pressure':bool(np.max(np.abs(pr-(-rf+rq/3))/rf)<1e-12),'all_finite_growth':bool(np.all(np.isfinite(fine)))}
assert all(checks.values()),checks
report=dict(settings={'omega_b':ob,'omega_m_ref':om,'H0':H0,'initial_a':a0,'sigma8_ref':sig8,'k_h_Mpc':ks.tolist(),'growth_tolerance':.05,'bao_delta_chi2_tolerance_fixed':4,'rk4_step':step,'early_guard':'5% density relative to dust reference at a=.001; |w|<=.01; illustrative, not CMB'},source_hashes={name:hashlib.sha256((P/name).read_bytes()).hexdigest() for name in ['desi_dr2.csv','boss_dr12.csv','dg4_evidence.json']},counts={'generated':N,'stable_sampled':int(ok.sum()),'early_guard':int(early.sum()),'viable':len(viable),'nontrivial_viable':len(viable)-1},checks=checks,baseline=base,by_family=byfam,best_bao_all=min(rows,key=lambda r:r['bao_chi2_profile']),best_bao_viable=min(viable,key=lambda r:r['bao_chi2_fixed']),max_cs_viable=max(viable,key=lambda r:r['cs2_today']),future_fail_viable=sum(not r['future_guard'] for r in viable),max_cs_1pct=max([r for r in viable if r['growth_1pct']],key=lambda r:r['cs2_today']),results=rows,elapsed_s=time.time()-start)
(P/'results.json').write_text(json.dumps(report,indent=2,allow_nan=False));
with open(P/'candidates.csv','w') as file:
    keys=list(dict.fromkeys(k for r in rows for k in r)); wr=csv.DictWriter(file,fieldnames=keys);wr.writeheader();wr.writerows(rows)
lines=['# DG5 – lekcija generirana iz rezultata',f'Ispitao sam {N} kombinacija iz 3 ljudski definirane obitelji. {ok.sum()} prolazi uzorkovanu stabilnost; {early.sum()} i rani uvjet; {len(viable)} uključujući kontrolu prolazi ilustrativni BAO/rast prag. Nije statistička granica.',f'ΛCDM kontrola: χ²={base["bao_chi2_profile"]:.5f} (slobodna B), {base["bao_chi2_fixed"]:.5f} (fiksna B). BAO najbolje od svih: {report["best_bao_all"]["family"]} t={report["best_bao_all"]["t"]:.5g}, χ²={report["best_bao_all"]["bao_chi2_profile"]:.5f}.',f'Najveći današnji cs²/c² među prolaznim kandidatima iznosi {report["max_cs_viable"]["cs2_today"]:.5g}; obitelj {report["max_cs_viable"]["family"]}. {report["future_fail_viable"]} danas prolaznih kandidata ne prolazi uzorkovani budući uvjet do a=10.', 'Zaključak: p≈konst. i vrlo nizak gradijent tlaka omogućuju objedinjeni fluid koji oponaša ΛCDM. Negativni cs², veliki tlak i buduće povrede uvjeta entalpije su protudokazi za odgovarajuće pretpostavke. Uspjeh blizu ΛCDM ne dokazuje zajedničku mikrofiziku.', 'Za glatko polje P(X) s konačnim P_X, P_XX i nenultom entalpijom egzaktni cs²=0 nije regularna realizacija. Za s>0 afina obitelj ima formalnu realizaciju P(X)=K X^[(1+s)/(2s)]−rho_L, što ne objašnjava vrijednost rho_L. Kvantna stabilnost i snažna sprega nisu provjerene.', 'Granice: zanemareno zračenje, ravni FLRW, početne perturbacije postavljene jednako pri a=.02; subhorizontna linearna adijabatska aproksimacija, četiri k moda; k=.2 h/Mpc je stres-test, danas može biti nelinearan. BOSS je samo uvjetna usporedba brzinskog proxyja (ne likelihood); BAO profilirana amplituda i zaokružena blok-kovarijanca; pragovi 5% i Δχ²=4 proizvoljni, ne granice pouzdanosti. Nema CMB, SN, leća, galaktičkih rotacija ili punog Boltzmann solvera. Nema nove neovisne opservacijske validacije.']
(P/'lesson.md').write_text('\n\n'.join(lines)+'\n');print('Counts',report['counts'],'Checks',checks);print('Families',[(k,v['generated'],v['stable'],v['early'],v['viable']) for k,v in byfam.items()]);
for key in ['baseline','best_bao_all','best_bao_viable','max_cs_viable','max_cs_1pct','future_fail_viable']:print(key,report[key])
print('Elapsed',time.time()-start,flush=True)
