"""DRNAS CORE research: periodic concentration clock; not a continuum proof."""
import argparse, csv, json, math, os, sys
from pathlib import Path
import numpy as np
from scipy import fft
p=argparse.ArgumentParser()
p.add_argument('--n',type=int,required=True)
p.add_argument('--dt',type=float,required=True)
p.add_argument('--nu',type=float,required=True)
p.add_argument('--T',type=float,default=1.2)
p.add_argument('--sample',type=float,default=.01)
p.add_argument('--out',required=True)
p.add_argument('--family',choices=['reference','perturbed','multiscale','reversed'],default='reference')
a=p.parse_args()
N,dt,nu=a.n,a.dt,a.nu
out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
axes=(-3,-2,-1)
def ks(n):
    k=fft.fftfreq(n,1/n)
    return k[:,None,None],k[None,:,None],fft.rfftfreq(n,1/n)[None,None,:]
K=ks(N);q=sum(k*k for k in K);safe=np.where(q>0,q,1)
mask=(abs(K[0])<N/3)&(abs(K[1])<N/3)&(abs(K[2])<N/3)
weight=np.ones(N//2+1);weight[1:-1]=2
V=(2*np.pi)**3
def ft(a):return fft.rfftn(a,axes=axes,workers=2)
def ir(a,n=N):return fft.irfftn(a,s=(n,n,n),axes=axes,workers=2)
def project(U):
    d=sum(K[i]*U[i] for i in range(3))/safe
    for i in range(3):U[i]-=K[i]*d
    U*=mask
    return U
def curl(U):
    return [1j*(K[(i+1)%3]*U[(i+2)%3]-K[(i+2)%3]*U[(i+1)%3]) for i in range(3)]
def inner(U,W,k2=1):
    return V*sum(float(np.sum(np.real(np.conj(U[i])*W[i])*k2*weight,dtype=np.float64)) for i in range(3))/N**6
def rhs(U):
    u=ir(U);w=np.array([ir(x) for x in curl(U)])
    vmax=sum(float(np.max(abs(x))) for x in u)
    R=np.array([ft(u[(i+1)%3]*w[(i+2)%3]-u[(i+2)%3]*w[(i+1)%3]) for i in range(3)])
    return project(R)-nu*q*U,vmax
# Exact same initial reference family and rotational RK4 kernel as FULL-MECHANISM03.
x=2*np.pi*np.arange(N)/N
u=np.empty((3,N,N,N))
u[0]=-1.2*np.sin(x)[None,None,:]
u[1]=-4*np.sin(x)[:,None,None]
u[2]=-4*np.sin(x)[None,:,None]-4*np.sin(x[:,None]+x[None,:])[:,:,None]
if a.family=='perturbed':
    u[0]+=.6*np.sin(x)[None,:,None]
    u[1]+=.6*np.sin(x)[None,None,:]
    u[2]+=.6*np.sin(x)[:,None,None]
if a.family=='multiscale':
    u[0]+=1.2*np.sin(2*x[:,None]+3*x[None,:])[None,:,:]
    u[1]+=1.1*np.cos(3*x[:,None]+2*x[None,:])[:,None,:]
    u[2]+=1.0*np.sin(2*x[:,None]+3*x[None,:])[:,:,None]
if a.family=='reversed':u=-u
U=project(ft(u));del u
# Padded physical grid for cubic terms. Eigenvalue masks are not bandlimited.
n=3*N//2
def phys(a):
    off=(n-N)//2
    b=np.zeros((n,n,n//2+1),complex)
    b[off:off+N,off:off+N,:N//2+1]=np.fft.fftshift(a,axes=(0,1))
    b=np.fft.ifftshift(b,axes=(0,1));b*=(n/N)**3
    return ir(b,n)

# All budgets are physical integrals on T^3, not volume averages.
# c=(lambda2(S))_+, threshold a0*W, H=int(c-threshold)_+^2, L=H/sqrt(W).
# M_(2 threshold) <= 4H <= 4M_threshold.  Hence I_(2 alpha)<=16 J_H<=16 I_alpha.
Lk=ks(n);Lq=sum(k*k for k in Lk);Lsafe=np.where(Lq>0,Lq,1)
names=('self','rotation','pressure','viscosity','advection','truncation','threshold','normalization')
# Pressure source = |S|^2 - |Omega|^2, with each zero mode removed.
# Bands are on the pressure OUTPUT modes (not input advector modes).
band_masks=(Lq<=4,(Lq>4)&(Lq<=16),(Lq>16)&(Lq<=64),Lq>64)
band_names=('k0_2','k2_4','k4_8','k8_inf')
pw=np.ones(n//2+1);pw[1:-1]=2
if n%2:pw[-1]=2
def spec_pair(a,b,region=1):
    return float(V*np.sum(np.real(np.conj(a)*b)*pw*region,dtype=np.float64)/n**6)
pressure_keys=('pressure_strain','pressure_rotation','pressure_isotropic','pressure_tidal')+tuple(f'pressure_{src}_{band}' for src in ('S','O') for band in band_names)

alphas=(.01,.025,.05,.1)
def contract(A,e):
    return np.einsum('...i,...ij,...j->...',e,A,e,optimize=True)
def physical_strain(U):
    A=np.empty((n,n,n,3,3))
    for i in range(3):
        for j in range(3):A[...,i,j]=phys(1j*K[j]*U[i])
    return A
def diagnostics(U,D,R,W,Z,Q,F,t,sigma):
    A=physical_strain(U);S=(A+A.swapaxes(-1,-2))*.5
    ev,evec=np.linalg.eigh(S);lam=ev[...,1];e=evec[...,1]
    gap=np.minimum(lam-ev[...,0],ev[...,2]-lam)
    sourceS=np.sum(S*S,axis=(-2,-1));del evec,S
    Om=(A-A.swapaxes(-1,-2))*.5
    om_e=np.einsum('...ij,...j->...i',Om,e,optimize=True)
    rot=np.sum(om_e*om_e,axis=-1);sourceO=-np.sum(Om*Om,axis=(-2,-1));del Om,om_e
    self_term=-lam**2
    source=np.einsum('...ij,...ji->...',A,A,optimize=True);del A
    src_defect=float(np.max(abs(source-sourceS-sourceO))/max(1.,np.max(abs(source))))
    fs=ft(sourceS);fo=ft(sourceO)
    fs[0,0,0]=0;fo[0,0,0]=0
    ph=ft(source)/Lsafe;ph[0,0,0]=0
    del source,sourceS,sourceO
    pressure=np.zeros_like(lam)
    visc=np.zeros_like(lam);adv=np.zeros_like(lam);direct=np.zeros_like(lam)
    vel=[phys(U[i]) for i in range(3)]
    for i in range(3):
        for j in range(i,3):
            c=(1 if i==j else 2)*e[...,i]*e[...,j]
            s=.5j*(K[j]*U[i]+K[i]*U[j])
            ds=.5j*(K[j]*D[i]+K[i]*D[j])
            pressure+=c*ir(Lk[i]*Lk[j]*ph,n)
            visc+=c*phys(-nu*q*s)
            direct+=c*phys(ds)
            for k in range(3):adv-=c*vel[k]*phys(1j*K[k]*s)
    del ph,vel
    trunc=direct-(self_term+rot+pressure+visc+adv)
    y=math.log(R/Z0)
    active=F>0 and Z>=R*(1-1e-12)
    Wdot=(2+y)*F if active else 0.
    res=dict(t=t,E=.5*inner(U,U),Z=Z,R=R,y=y,W=W,Wdot=Wdot,F=F,Q=Q,sigma=sigma,active=int(active),
        max_gap_degeneracy_fraction=0.,source_defect=src_defect)
    for alpha in alphas:
        label=str(alpha);a0=alpha/V;cut=a0*W
        h=np.maximum(lam-cut,0)
        H=float(V*np.mean(h*h));ell=H/math.sqrt(W)
        M=float(V*np.mean(lam*lam*(lam>cut)))
        M2=float(V*np.mean(lam*lam*(lam>2*cut)))
        assert M2<=4*H+1e-9*max(1,M2) and H<=M+1e-9*max(1,M)
        def weighted(x):return float(2*V*np.mean(h*x)/math.sqrt(W))
        d=dict(self=weighted(self_term),rotation=weighted(rot),pressure=weighted(pressure),
               viscosity=weighted(visc),advection=weighted(adv),truncation=weighted(trunc),
               threshold=-weighted(a0*Wdot),normalization=-.5*Wdot/W*ell)
        direct_rate=weighted(direct)+d['threshold']+d['normalization']
        # Self-adjoint Hessian-Poisson multiplier paired with the concentration tensor.
        # This gives the complete spatially nonlocal pressure work without assuming its sign.
        dual=np.zeros_like(fs)
        gate=2*h/math.sqrt(W)
        for i in range(3):
            for j in range(i,3):
                dual+=(1 if i==j else 2)*Lk[i]*Lk[j]/Lsafe*ft(gate*e[...,i]*e[...,j])
        dual[0,0,0]=0
        ps=spec_pair(dual,fs);po=spec_pair(dual,fo)
        iso=spec_pair(ft(gate),fs+fo)/3
        parts=dict(pressure_strain=ps,pressure_rotation=po,pressure_isotropic=iso,pressure_tidal=ps+po-iso)
        for name,src in (('S',fs),('O',fo)):
            for band,region in zip(band_names,band_masks):
                parts[f'pressure_{name}_{band}']=spec_pair(dual,src,region)
        spectral_sum=sum(parts[f'pressure_{name}_{band}'] for name in ('S','O') for band in band_names)
        defect=max(abs(ps+po-d['pressure']),abs(spectral_sum-d['pressure']))/max(1.,abs(d['pressure']),abs(ps)+abs(po))
        # A sufficient candidate is a uniform (same-trajectory) integral bound for positive renewal.
        # The pointwise excess/Z below is only a numerical diagnostic for a stronger candidate.
        net=d['self']+d['rotation']+d['pressure']+d['viscosity']
        res.update({f'{key}_{label}':value for key,value in parts.items()})
        res.update({f'pressure_split_defect_{label}':defect,
                    f'net_physical_{label}':net,
                    f'excess_per_Z_{label}':max(0.,net)/max(Z,1e-30),
                    f'full_excess_per_Z_{label}':max(0.,direct_rate)/max(Z,1e-30),
                    f'pressure_cauchy_ratio_{label}':abs(ps+po)/max(1e-30,math.sqrt(max(0.,spec_pair(dual,dual)*spec_pair(fs+fo,fs+fo))))})
        del dual,gate
        gapweight=float(V*np.mean(h*h*(gap<1e-8*np.maximum(1,abs(lam))))/max(H,1e-30))
        res['max_gap_degeneracy_fraction']=max(res['max_gap_degeneracy_fraction'],gapweight)
        res.update({f'L_{label}':ell,f'K2_{label}':M*M/W,f'L2_{label}':ell*ell,
                    f'direct_{label}':direct_rate,f'gapweight_{label}':gapweight,
                    f'budget_defect_{label}':abs(sum(d.values())-direct_rate)/max(1.,abs(direct_rate),sum(abs(v) for v in d.values()))})
        res.update({f'{k}_{label}':v for k,v in d.items()})
    return res
Z0=.5*inner(U,U,q);R=Z0;sigma=0;prevZ=Z0
rows=[];trace=[];steps=round(a.T/dt);stride=max(1,round(a.sample/dt))
for j in range(steps+1):
    D,vmax=rhs(U)
    E=.5*inner(U,U);Z=.5*inner(U,U,q);Q=inner(U,U,q*q);F=inner(U,D,q)
    if j:sigma+=.5*dt*(Z+prevZ)
    prevZ=Z;R=max(R,Z);W=R*(1+math.log(R/Z0))
    cfl=dt*vmax/(2*np.pi/N);tail=inner(U,U,q>=((N/4)**2))/(2*E)
    ztail=inner(U,U,q*(q>=((N/4)**2)))/max(2*Z,1e-30)
    qtail=inner(U,U,q*q*(q>=((N/4)**2)))/max(Q,1e-30)
    trace.append(dict(t=j*dt,E=E,Z=Z,Q=Q,F=F,R=R,sigma=sigma,cfl=cfl,tail=tail,Ztail=ztail,Qtail=qtail))
    assert np.isfinite(F) and cfl<.8
    if j%stride==0 or j==steps:
        row=diagnostics(U,D,R,W,Z,Q,F,j*dt,sigma);rows.append(row)
        if j%(10*stride)==0:
            print("renewal",N,nu,a.family,j*dt,"F",F, {k:row[k+'_0.025'] for k in ('L','direct','rotation','pressure','viscosity','truncation')},flush=True)
    if j==steps:break
    B,_=rhs(U+.5*dt*D);C,_=rhs(U+.5*dt*B);H,_=rhs(U+dt*C)
    U=project(U+dt/6*(D+2*B+2*C+H))
def write(name,data):
    with (out/name).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
write('renewal.csv',rows);write('trace.csv',trace)
def integral(v,x):
    return float(sum(.5*(b+c)*(s-r) for b,c,r,s in zip(v,v[1:],x,x[1:])))
T=[r['t'] for r in rows];Sg=[r['sigma'] for r in rows]
peak=next((x['t']+dt*x['F']/(x['F']-y['F']) for x,y in zip(trace,trace[1:]) if x['F']>0>=y['F']),None)
summary=dict(scope='periodic Galerkin, eigenvalue quadrature and sampled finite audit; R3 UNKNOWN',
             N=N,dt=dt,nu=nu,family=a.family,peak=peak,Rratio=R/Z0,sigma=sigma,
             energy_closure=abs(trace[-1]['E']-trace[0]['E']+2*nu*sigma)/trace[0]['E'],
             max_tail=max(x['tail'] for x in trace),max_Ztail=max(x['Ztail'] for x in trace),
             max_Qtail=max(x['Qtail'] for x in trace),max_cfl=max(x['cfl'] for x in trace),
             max_source_defect=max(x['source_defect'] for x in rows),
             resolution_warning=bool(max(x['Qtail'] for x in trace)>.02),results={})
for alpha in alphas:
    k=str(alpha)
    def analyze(rr):
        if len(rr)<2:return None
        ts=[r['t'] for r in rr];ss=[r['sigma'] for r in rr]
        ell=[r['L_'+k] for r in rr];dr=[r['direct_'+k] for r in rr]
        linc=sum(max(0,b-a) for a,b in zip(ell,ell[1:]))
        # Keep signed totals and separate positive work. No assumed viscosity/pressure sign.
        budget={term:dict(signed=integral([r[term+'_'+k] for r in rr],ts),
                   positive=integral([max(0,r[term+'_'+k]) for r in rr],ts),
                   negative=integral([min(0,r[term+'_'+k]) for r in rr],ts)) for term in names}
        pressure_budget={term:dict(signed=integral([r[term+'_'+k] for r in rr],ts),
                      positive=integral([max(0.,r[term+'_'+k]) for r in rr],ts),
                      negative=integral([min(0.,r[term+'_'+k]) for r in rr],ts)) for term in pressure_keys}
        residual=abs(ell[-1]-ell[0]-integral(dr,ts))
        pos=integral([max(0,v) for v in dr],ts)
        return dict(start=ts[0],end=ts[-1],J_H=integral([v*v for v in ell],ss),
            J_M=integral([r['K2_'+k] for r in rr],ss),
            sampled_positive_increments=linc,integrated_positive_rate=pos,
            energy_clock=ss[-1]-ss[0],renewal_per_energy_clock=pos/max(ss[-1]-ss[0],1e-30),
            delta_L=ell[-1]-ell[0],time_closure_absolute=residual,
            time_closure_relative=residual/max(1e-12,pos,sum(abs(b-a) for a,b in zip(ell,ell[1:]))),
            max_gap_weight=max(r['gapweight_'+k] for r in rr),
            max_budget_defect=max(r['budget_defect_'+k] for r in rr),budget=budget,
            pressure_budget=pressure_budget,
            max_pressure_split_defect=max(r['pressure_split_defect_'+k] for r in rr),
            max_excess_per_Z=max(r['excess_per_Z_'+k] for r in rr),
            max_full_excess_per_Z=max(r['full_excess_per_Z_'+k] for r in rr),
            max_pressure_cauchy_ratio=max(r['pressure_cauchy_ratio_'+k] for r in rr),
            positive_physical_excess=integral([max(0.,r['net_physical_'+k]) for r in rr],ts),
            pressure_opposes_rotation_count=sum(r['pressure_'+k]<-1e-9 and r['rotation_'+k]>1e-9 for r in rr),
            positive_pressure_without_rotation_count=sum(r['pressure_'+k]>1e-9 and r['rotation_'+k]<=1e-9 for r in rr))
    post=[r for r in rows if peak is not None and r['t']>=peak]
    summary['results'][k]=dict(full=analyze(rows),post_peak=analyze(post),
        post_peak_positive_rate_negative_F_count=sum(r['F']<0 and r['direct_'+k]>1e-9 for r in post),
        viscosity_positive_active_count=sum(r['viscosity_'+k]>1e-9 and r['L_'+k]>1e-12 for r in rows))
(out/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary),flush=True)
assert summary['energy_closure']<.005
assert summary['max_source_defect']<1e-9
assert max(v['full']['max_pressure_split_defect'] for v in summary['results'].values())<1e-8
assert max(v['full']['max_budget_defect'] for v in summary['results'].values())<1e-8
