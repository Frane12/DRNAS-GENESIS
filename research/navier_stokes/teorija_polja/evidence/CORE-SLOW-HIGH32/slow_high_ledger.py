"""CORE SLOW-HIGH32: targeted signed pressure ledger on finite periodic Galerkin paths.
Initial field and RK4 from EVENT26; independent timestep scale on identical grids.
No continuum/R3 certificate. All spatial scalars are periodic means.
"""
import numpy as np, json, os
N=int(os.environ['N']); Re=float(os.environ['RE']); nu=.015
family=os.environ['FAMILY']; seed=int(os.environ['SEED']); rng=np.random.default_rng(seed)
protocol=os.environ['PROTOCOL']
k=np.fft.fftfreq(N)*N
K=np.array(np.meshgrid(k,k,k,indexing='ij')); K2=np.sum(K*K,axis=0)
mask=(np.max(abs(K),axis=0)<N/3)&(K2>0); safe=np.where(K2>0,K2,1)
ax=(1,2,3)
def fft(u): return np.fft.fftn(u,axes=ax,norm='forward')
def inv(u): return np.fft.ifftn(u,axes=ax,norm='forward').real
def proj(u): return (u-K*np.sum(K*u,axis=0)/safe)*mask
def cross(a,b): return np.cross(a,b,axisa=0,axisb=0,axisc=0)
def curl(u): return 1j*cross(K,u)
def nl(u): return proj(fft(cross(inv(u),inv(curl(u)))))
def rhs(u): return nl(u)-nu*K2*u
def peak(u): return float(np.sqrt(np.sum(u*u,axis=0)).max())
def l1(u): return float(np.sqrt(np.sum(abs(u)**2,axis=0)).sum())
def dot(u,v): return float(np.real(np.vdot(u,v)))
def energy(u): return np.sum(abs(u)**2,axis=0)/2
x=2*np.pi*np.arange(N)/N-np.pi
X,Y,Z=np.meshgrid(x,x,x,indexing='ij')
def random_modes(count,kmin,kmax,amp_power=1.):
    # Fixed analytic trigonometric polynomial, independent of grid.
    w=np.zeros((3,N,N,N))
    for j in range(count):
        while True:
            m=rng.integers(-kmax,kmax+1,size=3)
            if kmin<=np.linalg.norm(m)<=kmax: break
        m2=float(m@m)
        a=rng.normal(size=3); a-=m*(a@m)/m2
        b=rng.normal(size=3); b-=m*(b@m)/m2
        phase=m[0]*X+m[1]*Y+m[2]*Z
        w+=(a[:,None,None,None]*np.cos(phase)+b[:,None,None,None]*np.sin(phase))/m2**(amp_power/2)
    return w
is_impulse=family.startswith('impulse-')
radius=np.sqrt(X*X+Y*Y+Z*Z)
if is_impulse:
    width=.45
    g=np.exp((np.cos(X)+np.cos(Y)+np.cos(Z)-3)/width**2)
    A=np.stack([0*g,0*g,g]) if family=='impulse-axial' else np.stack([.45*g*np.sin(Z)/width,.35*g*np.sin(X)/width,g])
    u=proj(curl(fft(A)))
elif family=='taylor-green':
    w=np.stack([np.sin(X)*np.cos(Y)*np.cos(Z),-np.cos(X)*np.sin(Y)*np.cos(Z),np.zeros_like(X)])
    w+=.08*random_modes(12,1,4,1.)
    u=proj(fft(w))
elif family=='abc-mixed':
    w=np.stack([np.sin(Z)+.8*np.cos(Y),.9*np.sin(X)+np.cos(Z),.8*np.sin(Y)+.9*np.cos(X)])
    w+=.35*random_modes(16,2,5,1.5)
    u=proj(fft(w))
elif family=='vortex-packets':
    A=np.zeros((3,N,N,N))
    for j in range(6):
        c=rng.uniform(-1.5,1.5,3); width=rng.uniform(.25,.65)
        g=np.exp((np.cos(X-c[0])+np.cos(Y-c[1])+np.cos(Z-c[2])-3)/width**2)
        A+=rng.normal(size=3)[:,None,None,None]*g
    u=proj(curl(fft(A)))
elif family=='anisotropic-sheets':
    A=np.stack([np.exp(12*(np.cos(Y)-1))*np.sin(X+Z),
        np.exp(9*(np.cos(Z-.4)-1))*np.cos(2*X+Y),
        np.exp(14*(np.cos(X+.2)-1))*np.sin(Y-2*Z)])
    A+=.04*random_modes(16,2,7,1.)
    u=proj(curl(fft(A)))
elif family=='random-low':
    u=proj(fft(random_modes(36,1,4,1.)))
elif family=='random-multiscale':
    w=random_modes(24,1,4,1.)+1.4*random_modes(36,5,9,.5)+.7*random_modes(24,10,14,.5)
    u=proj(fft(w))
else: raise ValueError(family)
a2=np.sum(abs(u)**2,axis=0)
ell=float(np.sqrt(a2.sum()/np.sum(K2*a2)))
# For impulses keep the analytic amplitude fixed across grids.
if is_impulse:
    u*=Re*nu
else:
    u*= (Re*nu/ell)/peak(inv(u))
U=peak(inv(u)); T=4*ell/U
Re_nominal=Re; Re=U*ell/nu
assert np.isfinite(T) and T>0

dt_scale=float(os.environ.get('DT_SCALE','1'))
tau_end=float(os.environ.get('TAU_END','12'))
samples=int(os.environ.get('SAMPLES','288'))
assert dt_scale>0 and tau_end>0 and samples>=2 and samples%2==0
assert protocol=='direct' and family in ('abc-mixed','taylor-green')
# The already audited EVENT26 direct branches: TG negative, ABC positive.
sign=-1 if family=='taylor-green' else 1
u=sign*u
E0=float(energy(inv(u)).mean())
Q0=float(np.mean(energy(inv(u))**2))
Y0=float(np.sum(K2*np.sum(abs(u)**2,axis=0)))
m0=U/4
K0=1/ell
Kmag=np.sqrt(K2)
kmax=float(Kmag[mask].max())
tail_mask=mask & (np.max(abs(K),axis=0)>=2*N/9)
rows=[]
def pair(a,b):
    return float(np.real(np.vdot(a,b)))
def scalarfft(z):
    return np.fft.fftn(z,norm='forward')
def stress_div(ur,weight):
    ans=np.zeros_like(u)
    for i in range(3):
        for j in range(i,3):
            f=scalarfft(weight*ur[i]*ur[j])
            ans[i]+=1j*K[j]*f
            if i!=j:
                ans[j]+=1j*K[i]*f
    return ans*mask
def audit(t,uh):
    ur=inv(uh); e=energy(ur); E=float(e.mean()); Q=float(np.mean(e*e))
    grad=np.stack([inv(1j*K[j]*uh) for j in range(3)],axis=1)
    grad2=np.sum(grad*grad,axis=(0,1)); Y=float(grad2.mean())
    ge=np.einsum('ixyz,ijxyz->jxyz',ur,grad)
    G=float(np.mean(np.sum(ge*ge,axis=0))); W=float(np.mean(e*grad2))
    directional=np.sum(ur*ge,axis=0); dh=scalarfft(directional)
    phi=fft(e*ur)
    adv=np.einsum('jxyz,ijxyz->ixyz',ur,grad)
    ph=1j*np.sum(K*fft(adv),axis=0)/safe*mask
    P=pair(dh,ph)
    pgrad=-pair(phi,1j*K*ph)
    edot=np.sum(ur*inv(rhs(uh)),axis=0)
    R0=Q+Q0
    direct=2*float(np.mean(e*edot))/R0
    Dg=2*nu*G/R0; Dw=2*nu*W/R0
    J=2*P/R0-Dg-Dw
    spe=np.sum(abs(uh)**2,axis=0)
    q= np.fft.ifftn(ph,norm='forward').real+2*e/3
    q-=q.mean()
    Pq=float(np.mean(q*directional)); B=float(np.mean(q*q))
    Kg=max(Pq,0)**2/(B*G) if B*G>0 else 0.
    m=m0*np.sqrt(1+Y/Y0)
    speed=np.sqrt(2*e)
    clip=np.maximum(1-m/np.maximum(speed,1e-300),0.)**2
    divF=stress_div(ur,clip)
    pF=1j*np.sum(K*divF,axis=0)/safe
    trans=divF-K*np.sum(K*divF,axis=0)/safe
    Pm=pair(dh,ph-pF)
    contact=pair(phi,divF)
    panel=[]
    for factor in (0.5,1.0,2.0):
        cutoff=factor*K0*(1+Y/Y0)**.25*(1+Q/Q0)**.125
        hi=mask & (Kmag>cutoff); lo=mask & ~hi
        PL=pair(dh,pF*hi); Plo=pair(dh,pF*lo)
        PLgrad=-pair(phi,1j*K*pF*hi)
        PT=-pair(phi,trans*hi)
        low_transport=pair(phi,divF*lo)
        bridge=PLgrad-PT+low_transport-contact
        split=P-Pm-Plo-PL
        assert abs(split)<=1e-10*max(1.,abs(P),abs(Pm),abs(Plo),abs(PL))
        assert abs(bridge)<=1e-10*max(1.,abs(PLgrad),abs(PT),abs(low_transport),abs(contact))
        panel.append(dict(factor=factor,cutoff=float(cutoff),cutoff_over_max=float(cutoff/kmax),
            Pm=Pm,Plo=Plo,Phi_L=PL,Phi_T=PT,Phi_Lgrad=PLgrad,
            low_transport=low_transport,contact=contact,split_error=split,bridge_error=bridge,
            IBP_high=PL-PLgrad,slow=2*(Pm+Plo)/R0,high_net_L=2*PL/R0-Dg-Dw,
            high_net_T=2*PT/R0-Dg-Dw,abs_slow=2*(abs(Pm)+abs(Plo))/R0))
    assert G<=2*W+1e-10*max(1.,G,W)
    rows.append(dict(t=float(t),E=E,Q=Q,Y=Y,G=G,W=W,P=P,Pgrad=pgrad,Kg=Kg,Pq=Pq,
        gauge_defect=Pq-P,direct_A=direct,physical_A=J,numerical_A=direct-J,Dg=Dg,Dw=Dw,
        epsilon_rate=2*nu*(G+W)/Q,m=float(m),active_volume_fraction=float(np.mean(speed>m)),
        active_energy_fraction=float(np.mean(e*(speed>m))/E),tail_enstrophy=float(np.sum((K2*spe)[tail_mask])/np.sum(K2*spe)),
        div_rel=float(np.sqrt(np.sum(abs(np.sum(K*uh,axis=0))**2)/np.sum(K2*spe))),panel=panel))
duration=tau_end*ell/U
steps=0; t=0.; audit(t,u)
for target in np.linspace(0,duration,samples+1)[1:]:
    while t<target-1e-13:
        dt=min(dt_scale*min(.012,.35/(N*max(peak(inv(u)),1e-12)),.6/(nu*K2[mask].max())),target-t)
        a=rhs(u); b=rhs(u+dt*a/2); c=rhs(u+dt*b/2); d=rhs(u+dt*c)
        u=proj(u+dt*(a+2*b+2*c+d)/6); t+=dt; steps+=1
    t=float(target); audit(t,u)
ts=np.array([v['t'] for v in rows]); assert len(ts)==samples+1
E=np.array([v['E'] for v in rows]); Q=np.array([v['Q'] for v in rows]); Y=np.array([v['Y'] for v in rows])
r=np.maximum.accumulate(np.log(Y/Y0)); A=np.log((Q+Q0)/(2*Q0))
def series(key): return np.array([v[key] for v in rows])
def pseries(i,key): return np.array([v['panel'][i][key] for v in rows])
def integral(z): return float(np.trapezoid(z,x=ts))
def weighted(z,L):
    # Piecewise-linear sampled record and rate; product integrated exactly on
    # subintervals split at L and 2L. This is not a continuous record certificate.
    total=0.
    for j in range(len(ts)-1):
        ra,rb=r[j:j+2]
        cuts=[0.,1.]
        if rb>ra:
            cuts+= [(b-ra)/(rb-ra) for b in (L,2*L) if ra<b<rb]
        cuts.sort()
        for a,b in zip(cuts[:-1],cuts[1:]):
            w=lambda f: np.clip((2*L-ra-f*(rb-ra))/L,0,1)
            g=lambda f: w(f)*(z[j]+f*(z[j+1]-z[j]))
            total+=(ts[j+1]-ts[j])*(b-a)*(g(a)+4*g((a+b)/2)+g(b))/6
    return float(total)
def first_time(level):
    j=int(np.searchsorted(r,level,side='left'))
    if j==0:return float(ts[0])
    f=(level-r[j-1])/(r[j]-r[j-1])
    return float(ts[j-1]+f*(ts[j]-ts[j-1]))
def record_average(L):
    total=0.
    for j in range(len(r)-1):
        if r[j+1]<=r[j]:continue
        lo=max(L,r[j]); hi=min(2*L,r[j+1])
        if hi<=lo:continue
        f=lambda x:A[j]+(x-r[j])*(A[j+1]-A[j])/(r[j+1]-r[j])
        total+=(hi-lo)*(f(lo)+f(hi))/2
    return float(total/L)
blocks=[]
for L in (.05,.1,np.log(2)/2,np.log(2),np.log(2)*2):
    if r[-1]<2*L: blocks.append(dict(L=float(L),reached=False)); continue
    aa=first_time(L); bb=first_time(2*L)
    energy_cost=float(np.interp(aa,ts,E)-np.interp(bb,ts,E))
    z=dict(L=float(L),reached=True,energy_cost=energy_cost,Abar=record_average(L),
           physical=weighted(series('physical_A'),L),direct=weighted(series('direct_A'),L),
           numerical=weighted(series('numerical_A'),L),Dg=weighted(series('Dg'),L),Dw=weighted(series('Dw'),L),
           M=weighted(series('m')**2,L),panels=[])
    for i in range(3):
        H=weighted(pseries(i,'high_net_L'),L); S=weighted(pseries(i,'slow'),L)
        z['panels'].append(dict(factor=rows[0]['panel'][i]['factor'],H_net=H,S=S,
            H_net_T=weighted(pseries(i,'high_net_T'),L),abs_S=weighted(pseries(i,'abs_slow'),L),
            arithmetic_split=z['physical']-H-S))
    blocks.append(z)
summary=dict(family=family,grid=N,Re=Re,sign=sign,seed=seed,nu=nu,ell=ell,U=U,
    dt_scale=dt_scale,tau_end=tau_end,samples=len(rows),steps=steps,E_ratio=float(E[-1]/E0),
    Q_ratio=float(Q[-1]/Q0),Y_ratio=float(Y[-1]/Y0),max_record=float(r[-1]),
    tail_max=float(series('tail_enstrophy').max()),epsilon_final=integral(series('epsilon_rate')),
    energy_residual=float((E[-1]-E0+nu*integral(Y))/E0),A_endpoint=float(A[-1]),
    A_quadrature_defect=float(A[-1]-integral(series('direct_A'))),
    A_physical=integral(series('physical_A')),A_numerical=integral(series('numerical_A')),
    max_pressure_IBP=float(np.max(abs(series('P')-series('Pgrad')))),
    panels=[dict(factor=rows[0]['panel'][i]['factor'],
      high_net=integral(pseries(i,'high_net_L')),slow=integral(pseries(i,'slow')),
      max_contact=float(np.max(abs(pseries(i,'contact')))),max_IBP=float(np.max(abs(pseries(i,'IBP_high')))),
      max_split=float(np.max(abs(pseries(i,'split_error')))),max_bridge=float(np.max(abs(pseries(i,'bridge_error')))),
      max_cutoff_ratio=float(np.max(pseries(i,'cutoff_over_max')))) for i in range(3)],blocks=blocks,
    scope='Periodic means. Same finite Galerkin RK4 as EVENT26, direct branches. Clipped stress evaluated on original collocation grid; contact and IBP errors retained. No padded quadrature, no R3 constants or continuum certification.')
with open('slow-high32.json','w') as f:json.dump(dict(summary=summary,records=rows),f,allow_nan=False)
print('SLOW_HIGH32_FINAL',json.dumps(summary,allow_nan=False))
