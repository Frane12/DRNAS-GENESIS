
import numpy as np, json, math, sys, hashlib
from scipy.fft import fftn, ifftn, fftfreq
from scipy.optimize import brentq
from scipy.interpolate import CubicHermiteSpline
from math import comb, factorial
SEED=20261230
MODES=[(1,0,0),(0,1,0),(0,0,1),(1,-1,0),(1,0,-1),(0,1,1),(1,1,-1),(2,-1,1)]
rng=np.random.default_rng(SEED)
coefs=[]
for k in MODES:
    k=np.array(k);z=rng.integers(-4,5,3)+1j*rng.integers(-4,5,3)
    z=z-k*np.dot(k,z)/np.dot(k,k)
    coefs.append(z)
coefs=np.array(coefs);coefs/=np.sqrt(2*np.sum(abs(coefs)**2))
# No future data: choose the sign that gives positive initial production, and set viscosity to a fixed fraction of P/A2.
def grid(n):
    k=np.meshgrid(*[fftfreq(n,1/n)]*3,indexing='ij',sparse=True)
    k2=sum(q*q for q in k);cut=np.ones((n,n,n),bool)
    for q in k:cut &= abs(q)<n/3
    return k,k2,cut
def fft(a):return fftn(a,axes=(-3,-2,-1),workers=2)
def inv(a):return ifftn(a,axes=(-3,-2,-1),workers=2).real
def cross(a,b):return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
def curl(a,k):return 1j*np.array([k[1]*a[2]-k[2]*a[1],k[2]*a[0]-k[0]*a[2],k[0]*a[1]-k[1]*a[0]])
def proj(a,k,k2):
    d=sum(k[i]*a[i] for i in range(3))/np.where(k2==0,1,k2)
    return a-np.array([q*d for q in k])
def initial(n):
    a=np.zeros((3,n,n,n),complex)
    for k,z in zip(MODES,coefs):
        a[(slice(None),*tuple(np.array(k)%n))]=z*n**3
        a[(slice(None),*tuple(-np.array(k)%n))]=np.conj(z)*n**3
    return a
def inner(a,b):return float(np.vdot(a,b).real/np.prod(a.shape[-3:])**2)
def rhs(a,k,k2,cut,nu):return proj(fft(cross(inv(a),inv(curl(a,k)))),k,k2)*cut-nu*k2*a

k,k2,cut=grid(48);a=initial(48);P=inner(k2*a,rhs(a,k,k2,cut,0.));A=inner(k2*a,k2*a)
if P<0:coefs*=-1;P=-P
nu=.5*P/A
assert nu>0
a=initial(48); j=[a];u=[inv(a)];o=[inv(curl(a,k))];Nder=[]
for m in range(5):
    N=proj(fft(sum(comb(m,l)*cross(u[l],o[m-l]) for l in range(m+1))),k,k2)*cut
    Nder.append(N);v=N-nu*k2*j[m]; j.append(v);u.append(inv(v));o.append(inv(curl(v,k)))
Z=[sum(comb(m,l)*inner(k2*j[l],j[m-l]) for l in range(m+1)) for m in range(6)]
# Exact mode support for every source jet (orders 0..4, convolution sums up to 6 initial modes).
SUP=set(tuple(k) for k in MODES)|set(tuple(-x for x in k) for k in MODES)
allS=set(SUP);S=set(SUP)
for i in range(5):
    S={tuple(x+y for x,y in zip(p,q)) for p in S for q in SUP};allS|=S
modes=np.array(sorted(allS),int).T;ix=tuple(modes[i]%48 for i in range(3));rho2=np.sum(modes*modes,axis=0)
a0=a[(slice(None),*ix)]/48**3
Nd=np.array([N[(slice(None),*ix)]/48**3 for N in Nder]); norm=np.sum(abs(Nd[0])**2,axis=0)
omega_raw=np.imag(np.sum(np.conj(Nd[0])*Nd[1],axis=0))/(norm+1e-8*np.max(norm));omega=np.clip(omega_raw,-10,10);g=1j*omega
T=.6;times=[0.05,0.1,0.2,0.3,0.4,0.5,0.6]
from numpy.polynomial.legendre import leggauss
nodes,weights=leggauss(48)
def freeze(g):
    return [sum(comb(m,l)*(-g)**(m-l)*Nd[l] for l in range(m+1))/factorial(m) for m in range(5)]
def srcpred(t,g,C):return np.exp(g*t)*sum(c*t**m for m,c in enumerate(C))
def inst(a,N):
    Z=float(np.sum(rho2*np.sum(abs(a)**2,axis=0)))
    P=float(np.sum(rho2*np.real(np.sum(np.conj(a)*N,axis=0))))
    A=float(np.sum(rho2**2*np.sum(abs(a)**2,axis=0)))
    B=float(np.sum(rho2*np.sqrt(np.sum(abs(a)**2,axis=0)*np.sum(abs(N)**2,axis=0))))
    return dict(Z=Z,rate=2*(P-nu*A),P=P,viscous=nu*A,B=B,kappa=P/B if B else 0.)
def fieldpred(t,g,C):
    # For frozen model, exact heat evolution integrated by fixed 48-point Gauss in s.
    q=np.exp(-nu*rho2*t)*a0
    for s,w in zip((nodes+1)*t/2,weights*t/2):
        q+=w*np.exp(-nu*rho2*(t-s))*srcpred(s,g,C)
    return q,srcpred(t,g,C)
Cphase=freeze(g);Cplain=freeze(0j)
polycoef=[Z[m+1]/factorial(m) for m in range(5)]
pred={}
for t in times:
    pA,pN=fieldpred(t,g,Cphase);qA,qN=fieldpred(t,0j,Cplain)
    pred[str(t)]={'phase':inst(pA,pN),'plain_heat':inst(qA,qN),'global_Taylor':{'Z':float(Z[0]+sum(c*t**(m+1)/(m+1) for m,c in enumerate(polycoef))),'rate':float(np.polynomial.polynomial.polyval(t,polycoef))}}
# Test predicted downward rate root on fixed time grid t_j=j*T/120; bracket and refine using predictor alone.
from scipy.optimize import brentq
# restrict expensive phase and heat source calculations to support modes, cheap.
root={}
for name,rate in [('phase',lambda t:inst(*fieldpred(t,g,Cphase))['rate']),('plain_heat',lambda t:inst(*fieldpred(t,0j,Cplain))['rate']),('global_Taylor',lambda t:float(np.polynomial.polynomial.polyval(t,polycoef)))]:
    dtgrid=np.linspace(0,T,121);vals=[rate(t) for t in dtgrid]
    br=[(x,y) for x,y,a1,a2 in zip(dtgrid[:-1],dtgrid[1:],vals[:-1],vals[1:]) if a1>0 and a2<=0]
    root[name]=float(brentq(rate,*br[0])) if br else None
lock={'scope':'unforced periodic [0,2pi]^3 spatial means, Galerkin numerical forecast; no rigorous Taylor remainder','seed':SEED,'modes':MODES,'coefficients_real_imag':[[[float(v.real),float(v.imag)] for v in x] for x in coefs],'nu':nu,'normalization':'U0=1; sign chosen from initial P only; nu=P/(2 A2); no future evolution inspected','P0':P,'A20':A,'Z_jets':Z,'source_model':'Nhat(t)=exp(i omega t) sum_m C_m t^m, C_m=(sum_l binom(m,l)(-i omega)^(m-l)N^(l))/m!, m<=4. omega=clip(Im<N,Nt>/(||N||^2+1e-8 max||N||^2),-10,10). Heat Duhamel, fixed Gauss48. Plain control omega=0. Global quartic Zprime Taylor. Exact jet compatibility at origin; no later source data.','source_support_modes':int(len(rho2)),'omega_max_raw':float(np.max(abs(omega_raw))),'omega_clipped_modes':int(np.sum(abs(omega_raw)>10)),'t_horizon':T,'times':times,'predictions':pred,'predicted_downward_roots':root,'primary':'source-specific phase model; plain heat polynomial and global Taylor fixed comparators','evolution_lanes':[[24,0.004],[24,0.002],[36,0.002],[48,0.002]],'method':'RK4 strict 2/3 cut, full pressure projection, roots from native Z and Zprime Hermite, no restart','tolerance':'relative H2 < 1e-6 controls; numerical only if gate fails'}
digest=hashlib.sha256(json.dumps(lock,sort_keys=True,separators=(',',':')).encode()).hexdigest()
print('LOCK_SHA256',digest,flush=True)
print('LOCK_JSON',json.dumps(lock,sort_keys=True,separators=(',',':')),flush=True)
if len(sys.argv)<2 or sys.argv[1]!='evolve':sys.exit(0)
assert digest=="fe7133bfea98f8015d281d8f2d83c2a343264ade96426ae976442a7f7d3eec4b"
def pressure_diagnostics(a,k,k2,cut):
    n=a.shape[-1];m=2*n;K,K2,_=grid(m)
    ix=[np.rint(np.broadcast_to(q,(n,n,n))[cut]).astype(int)%m for q in k]
    aa=np.zeros((3,m,m,m),complex);aa[(slice(None),*ix)]=a[:,cut]*(m/n)**3
    u=inv(aa);grad=np.array([inv(1j*q*aa) for q in K])
    GG=np.einsum('i...,ij...->j...',u,grad);Gh=fft(GG)
    p=fft(np.einsum('ij...,ji...->...',grad,grad))/np.where(K2==0,1,K2);p[0,0,0]=0
    pg=np.array([inv(1j*q*p) for q in K]);pg2=inv(proj(Gh,K,K2)-Gh)
    Pn=-inner(K2*aa,Gh)
    # P Galerkin exact contraction unaffected by high modes due projection
    E=inner(aa,aa);z=inner(K2*aa,aa);A=inner(K2*aa,K2*aa)
    deformation=(grad+np.swapaxes(grad,0,1))/2
    omega=inv(curl(aa,K));stretch=np.mean(np.einsum('i...,ij...,j...->...',omega,deformation,omega))
    return dict(pressure_rms=float(np.sqrt(np.mean(inv(p)**2))),poisson_leray_rel_defect=float(np.sqrt(np.mean(np.sum((pg-pg2)**2,axis=0)))/np.sqrt(np.mean(np.sum(pg2**2,axis=0)))), P=Pn,viscous=nu*A,enstrophy=z,energy=E,stretching=float(stretch),stretching_defect=float(stretch-Pn),div_rms=float(np.sqrt(np.mean(inv(sum(1j*q*aa[i] for i,q in enumerate(K)))**2))))
def project_ref(a,nref=48):
    n=a.shape[-1];k,k2,cut=grid(n)
    ix=[np.rint(np.broadcast_to(q,(n,n,n))[cut]).astype(int)%nref for q in k]
    aa=np.zeros((3,nref,nref,nref),complex);aa[(slice(None),*ix)]=a[:,cut]*(nref/n)**3
    return aa

Kref,K2ref,refcut=grid(48)
stored={}; summaries={}
for n,dt in lock['evolution_lanes']:
    k,k2,cut=grid(n);a=initial(n);steps=round(T/dt);hs=[];tsn=[round(t/dt) for t in times];rec=[]
    tag=f'N{n}_dt{dt}'; ia=0; prev_a=None; prev_v=None
    for i in range(steps+1):
        v=rhs(a,k,k2,cut,nu);Zt=inner(k2*a,a);Zp=2*inner(k2*a,v);U=inner(a,a);hs.append([i*dt,Zt,Zp,U])
        # Correct evaluation time without changing trajectory or any locked forecast:
        # exact node if possible, otherwise cubic Hermite state between adjacent RK4 native nodes.
        while ia<len(times) and times[ia] <= i*dt+1e-12:
            t=times[ia];ia+=1
            if abs(t-i*dt)<1e-12:at=a
            else:
                x=(t-(i-1)*dt)/dt
                at=(2*x**3-3*x**2+1)*prev_a+dt*(x**3-2*x**2+x)*prev_v+(-2*x**3+3*x**2)*a+dt*(x**3-x**2)*v
            aa=project_ref(at);stored[(tag,t)]=aa
            vt=rhs(at,k,k2,cut,nu)
            d=dict(t=t,Z=inner(k2*at,at),Zprime=2*inner(k2*at,vt),U=inner(at,at),interpolated=abs(t-i*dt)>1e-12)
            if n==48 and t in [0.2,0.6]:d['pressure']=pressure_diagnostics(at,k,k2,cut)
            rec.append(d)
        if i==steps:break
        prev_a=a.copy();prev_v=v.copy()
        v2=rhs(a+dt*v/2,k,k2,cut,nu);v3=rhs(a+dt*v2/2,k,k2,cut,nu);v4=rhs(a+dt*v3,k,k2,cut,nu)
        a+=dt*(v+2*v2+2*v3+v4)/6
    hs=np.array(hs);s=CubicHermiteSpline(hs[:,0],hs[:,1],hs[:,2])
    roots=[float(x) for x in s.derivative().roots(extrapolate=False) if x>0 and x<T and s.derivative()(max(0,x-1e-6))>0 and s.derivative()(min(T,x+1e-6))<0]
    energy_def=float(np.max(abs(hs[:,3]-1+2*nu*np.r_[0,np.cumsum((hs[1:,1]+hs[:-1,1])*dt/2)])))
    summaries[tag]=dict(downward_root=min(roots) if roots else None,smallest_Zprime=float(np.min(hs[:,2])),samples=rec,energy_defect_trapezoid=energy_def)
    print('LANE',tag,json.dumps(summaries[tag]),flush=True)
comparisons={}
for tag1,tag2 in [('N24_dt0.004','N24_dt0.002'),('N24_dt0.002','N36_dt0.002'),('N36_dt0.002','N48_dt0.002')]:
    rr=[]
    for t in times:
        a1,a2=stored[tag1,t],stored[tag2,t]
        aerr=float(np.sqrt(inner((1+K2ref)*(a1-a2),(1+K2ref)*(a1-a2))/inner((1+K2ref)*a2,(1+K2ref)*a2)))
        rr.append(dict(t=t,relative_H2=aerr))
    comparisons[tag1+' vs '+tag2]=rr
actual=summaries['N48_dt0.002']
loss=[]
def lifted(c):
    a=np.zeros((3,48,48,48),complex);a[(slice(None),*ix)]=c*48**3
    return a
def metrics(a,N):
    Z=inner(K2ref*a,a);P=inner(K2ref*a,N);A=inner(K2ref*a,K2ref*a)
    B=float(np.sum(K2ref*np.sqrt(np.sum(abs(a)**2,axis=0)*np.sum(abs(N)**2,axis=0)))/48**6)
    return dict(Z=Z,rate=2*(P-nu*A),P=P,viscous=nu*A,B=B,kappa=P/B)
for d in actual['samples']:
    t=d['t']; aa=stored[('N48_dt0.002',t)];NN=rhs(aa,Kref,K2ref,refcut,0.)
    ma=metrics(aa,NN); row=dict(t=t,actual=ma)
    for name,g0,C in [('phase',g,Cphase),('plain_heat',0j,Cplain)]:
        ap,npred=map(lifted,fieldpred(t,g0,C));mp=metrics(ap,npred)
        kA=ma['kappa'];kP=mp['kappa']; P_amp=(mp['B']-ma['B'])*kA; P_coh=mp['B']*(kP-kA)
        state_term=2*inner(K2ref*(ap-aa),npred);source_term=2*inner(K2ref*aa,npred-NN);visc_term=-2*(mp['viscous']-ma['viscous'])
        relsource=float(np.sqrt(inner(K2ref*(npred-NN),npred-NN)/inner(K2ref*NN,NN)))
        res=npred-rhs(ap,Kref,K2ref,refcut,0.)
        closure_mismatch=float(np.sqrt(inner(K2ref*res,res)/inner(K2ref*NN,NN)))
        row[name]=dict(**mp,rate_rel_error=abs(mp['rate']-ma['rate'])/abs(ma['rate']),Z_rel_error=abs(mp['Z']-ma['Z'])/ma['Z'],P_amplitude_error=P_amp,P_coherence_error=P_coh,P_split_defect=mp['P']-ma['P']-P_amp-P_coh,rate_state_term=state_term,rate_source_term=source_term,rate_visc_term=visc_term,rate_split_defect=mp['rate']-ma['rate']-state_term-source_term-visc_term,relative_source_error=relsource,relative_source_PDE_residual=closure_mismatch)
    q=pred[str(t)]['global_Taylor'];row['global_Taylor']=dict(**q,rate_rel_error=abs(q['rate']-ma['rate'])/abs(ma['rate']),Z_rel_error=abs(q['Z']-ma['Z'])/ma['Z'])
    loss.append(row)
result=dict(lock_sha=digest,comparisons=comparisons,actual=actual['downward_root'],forecast_loss=loss,lanes=summaries)
print('RESULT_JSON',json.dumps(result,sort_keys=True),flush=True)
