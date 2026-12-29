
import numpy as np, json, math, sys, hashlib
from scipy.fft import fftn, ifftn, fftfreq
from scipy.optimize import brentq
from scipy.interpolate import CubicHermiteSpline
from math import comb, factorial
SEED=20261229
MODES=[(1,0,0),(0,1,0),(1,1,0),(0,0,1),(1,0,1),(0,1,1),(1,1,1),(2,1,-1)]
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
nu=.25*P/A
assert nu>0
a=initial(48)
# Pressure independently from exact quadratic source; full gradient and Poisson agree.
u=inv(a);grad=np.array([inv(1j*q*a) for q in k]);prs=fft(np.einsum('ij...,ji...->...',grad,grad))/np.where(k2==0,1,k2);prs[0,0,0]=0
G=np.einsum('i...,ij...->j...',u,grad);Gh=fft(G);prgrad=np.array([inv(1j*q*prs) for q in k]);projgrad=inv(proj(Gh,k,k2)-Gh)
pdef=np.sqrt(np.mean(np.sum((prgrad-projgrad)**2,axis=0)))/np.sqrt(np.mean(np.sum(prgrad**2,axis=0)))
def jets(a,k,k2,cut,nu,njet):
    j=[a];u=[inv(a)];o=[inv(curl(a,k))]
    for m in range(njet):
        z=sum(comb(m,l)*cross(u[l],o[m-l]) for l in range(m+1))
        v=proj(fft(z),k,k2)*cut-nu*k2*j[m]
        j.append(v);u.append(inv(v));o.append(inv(curl(v,k)))
    zd=[sum(comb(m,l)*inner(k2*j[l],j[m-l]) for l in range(m+1)) for m in range(njet+1)]
    return zd
Z=jets(a,k,k2,cut,nu,5)
# Fourier support of n-th derivative <= 2(n+1); the 48 grid cut admits 12 at order 5.
T=.6;times=[0.05,0.1,0.2,0.3,0.4,0.5,0.6]
pred={}
for deg in range(1,5):
    q=np.array([Z[m+1]/factorial(m) for m in range(deg+1)])
    roots=np.polynomial.polynomial.polyroots(q)
    r=sorted([float(x.real) for x in roots if abs(x.imag)<1e-10 and 0<x.real<=T and np.polynomial.polynomial.polyval(max(0,x.real-1e-6),q)>0 and np.polynomial.polynomial.polyval(x.real+1e-6,q)<0])
    pred[str(deg)]={'first_downward_rate_root':r[0] if r else None,'rate':{str(t):float(np.polynomial.polynomial.polyval(t,q)) for t in times},'Z':{str(t):float(Z[0]+sum(q[m]*t**(m+1)/(m+1) for m in range(deg+1))) for t in times}}
lock={'scope':'unforced incompressible periodic [0,2pi]^3 spatial means, Fourier-Galerkin numerical paths; no theorem or rigorous Taylor remainder','seed':SEED,'modes':MODES,'coefficients_real_imag':[[[float(v.real),float(v.imag)] for v in x] for x in coefs],'nu':nu,'normalization':'U0=1; sign chosen from initial P only; nu=P/(4 A2); no future evolution inspected','P0':P,'A20':A,'Z_derivatives_0_through_5':Z,'pressure0_rms':float(np.sqrt(np.mean(inv(prs)**2))),'pressure_gradient_defect':float(pdef),'T':T,'times':times,'predictions':pred,'primary':'degree 4 polynomial of Z prime chosen before integration; others diagnostic','evolution_lanes':[[24,0.002],[24,0.001],[36,0.001],[48,0.001]],'method':'RK4, strict 2/3 cut, rotational Leray RHS, no restart; first observed downward zero from Hermite derivative of Z on native time steps','tolerance':'relative H2 < 1e-6 controls; no strict temporal root certificate'}
digest=hashlib.sha256(json.dumps(lock,sort_keys=True,separators=(',',':')).encode()).hexdigest()
print('LOCK_SHA256',digest,flush=True)
print('LOCK_JSON',json.dumps(lock,sort_keys=True,separators=(',',':')),flush=True)
if len(sys.argv)<2 or sys.argv[1]!='evolve':sys.exit(0)

assert digest=="4226f3ccfbb7c96721ca59dc16ef5b37ae90aad553626878c3e592d9875e1703"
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
Kref,K2ref,_=grid(48)
stored={}; summaries={}
for n,dt in lock['evolution_lanes']:
    k,k2,cut=grid(n);a=initial(n);steps=round(T/dt);hs=[];tsn=[round(t/dt) for t in times];rec=[]
    tag=f'N{n}_dt{dt}'
    for i in range(steps+1):
        v=rhs(a,k,k2,cut,nu);Zt=inner(k2*a,a);Zp=2*inner(k2*a,v);U=inner(a,a);hs.append([i*dt,Zt,Zp,U])
        if i in tsn:
            t=round(i*dt,6)
            aa=project_ref(a);stored[(tag,t)]=aa
            d=dict(t=t,Z=Zt,Zprime=Zp,U=U)
            if n==48 and t in [0.2,0.6]:d['pressure']=pressure_diagnostics(a,k,k2,cut)
            rec.append(d)
        if i==steps:break
        v2=rhs(a+dt*v/2,k,k2,cut,nu);v3=rhs(a+dt*v2/2,k,k2,cut,nu);v4=rhs(a+dt*v3,k,k2,cut,nu)
        a+=dt*(v+2*v2+2*v3+v4)/6
    hs=np.array(hs);s=CubicHermiteSpline(hs[:,0],hs[:,1],hs[:,2])
    roots=[float(x) for x in s.derivative().roots(extrapolate=False) if x>0 and x<T and s.derivative()(max(0,x-1e-6))>0 and s.derivative()(min(T,x+1e-6))<0]
    energy_def=float(np.max(abs(hs[:,3]-1+2*nu*np.r_[0,np.cumsum((hs[1:,1]+hs[:-1,1])*dt/2)])))
    summaries[tag]=dict(downward_root=min(roots) if roots else None,smallest_Zprime=float(np.min(hs[:,2])),samples=rec,energy_defect_trapezoid=energy_def)
    print('LANE',tag,json.dumps(summaries[tag]),flush=True)
comparisons={}
for tag1,tag2 in [('N24_dt0.002','N24_dt0.001'),('N24_dt0.001','N36_dt0.001'),('N36_dt0.001','N48_dt0.001')]:
    rr=[]
    for t in times:
        a1,a2=stored[tag1,t],stored[tag2,t]
        aerr=float(np.sqrt(inner((1+K2ref)*(a1-a2),(1+K2ref)*(a1-a2))/inner((1+K2ref)*a2,(1+K2ref)*a2)))
        rr.append(dict(t=t,relative_H2=aerr))
    comparisons[tag1+' vs '+tag2]=rr
actual=summaries['N48_dt0.001']
loss=[]
for d in actual['samples']:
    t=d['t'];q=pred['4'];loss.append(dict(t=t,Z_pred=q['Z'][str(t)],Z_actual=d['Z'],Z_relative_error=abs(q['Z'][str(t)]-d['Z'])/d['Z'],rate_pred=q['rate'][str(t)],rate_actual=d['Zprime'],rate_relative_error=abs(q['rate'][str(t)]-d['Zprime'])/max(abs(d['Zprime']),1e-300)))
result=dict(lock_sha=digest,comparisons=comparisons,actual=actual['downward_root'],forecast_loss=loss,lanes=summaries)
print('RESULT_JSON',json.dumps(result,sort_keys=True),flush=True)
