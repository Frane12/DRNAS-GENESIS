"""Pressure-source tail and critical velocity moment audit. Periodic Galerkin runs; not a whole-space certificate."""
import argparse,csv,json
from pathlib import Path
import numpy as np
from scipy import fft
from scipy.ndimage import map_coordinates
p=argparse.ArgumentParser()
p.add_argument('--n',type=int,default=96)
p.add_argument('--dt',type=float,default=.001)
p.add_argument('--nu',type=float,default=.08)
p.add_argument('--T',type=float,default=1.5)
p.add_argument('--sample',type=float,default=.02)
p.add_argument('--out',default='packet-output')
p.add_argument('--seeds',type=int,choices=[6,10],default=6)
a=p.parse_args()
N=a.n; nu=a.nu; assert nu>0; dx=2*np.pi/N; out=Path(a.out);out.mkdir(exist_ok=True,parents=True)
x=np.arange(N)*dx
X=[x[:,None,None],x[None,:,None],x[None,None,:]]
k=fft.fftfreq(N,1/N); K=[k[:,None,None],k[None,:,None],fft.rfftfreq(N,1/N)[None,None,:]]
q=sum(v*v for v in K); safe=np.where(q>0,q,1)
mask=np.logical_and.reduce(np.broadcast_arrays(*[abs(v)<N/3 for v in K]))
def ft(v):return fft.rfftn(v,axes=(-3,-2,-1),workers=2)
def ir(v):return fft.irfftn(v,s=(N,N,N),axes=(-3,-2,-1),workers=2)
def project(v):
    v=v.copy(); d=sum(K[i]*v[i] for i in range(3))/safe
    for i in range(3):v[i]-=K[i]*d
    return v*mask
def curl(v):return np.array([1j*(K[(i+1)%3]*v[(i+2)%3]-K[(i+2)%3]*v[(i+1)%3]) for i in range(3)])
def cross(u,w):return np.array([u[(i+1)%3]*w[(i+2)%3]-u[(i+2)%3]*w[(i+1)%3] for i in range(3)])
def rhs(U):
    u=ir(U);w=ir(curl(U))
    return project(ft(cross(u,w)))-nu*q*U
def vel(u,C):
    return np.array([map_coordinates(v,(C/dx).T,order=1,mode='grid-wrap') for v in u]).T
def avg(x):return float(np.mean(x))
C=np.array([[1.1,1.3,1.5],[3.1,1.1,2.1],[5.,1.8,4.4],[1.5,4.5,4.2],[3.5,4.2,1.2],[5.2,4.8,2.9]])
directions=np.array([[1.,0,0],[0,1,1],[0,0,-1],[1,-1,0],[0,1,0],[-1,0,1]])
amps=[1.,-.9,1.1,.8,-1.2,1.]
if a.seeds==10:
    C=np.vstack([C,[[2.1,2.9,3.8],[5.7,3.2,1.3],[.6,5.6,5.4],[3.6,.6,5.5]]])
    directions=np.vstack([directions,[[1.,1.,-1.],[-1.,0.,1.],[0.,-1.,1.],[1.,-1.,1.]]])
    amps+= [.7,-.85,.9,-.65]
directions/=np.linalg.norm(directions,axis=1)[:,None]
A=np.zeros((3,N,N,N))
for c,d,amp in zip(C,directions,amps):
    g=np.exp(sum(np.cos(X[j]-c[j])-1 for j in range(3))/.65**2)
    A+=amp*d[:,None,None,None]*g
U=project(curl(ft(A))); del A
U*=np.sqrt(12.36/(.5*avg(np.sum(ir(U)**2,axis=0))))



# Full complex FFT on a padded diagnostic grid. The evolution remains the original
# strict 2/3 projected rotational RK4. Pressure from all resolved quadratic modes.
def embed(v,m):
    vh=fft.fftshift(fft.fftn(v,axes=(-3,-2,-1),workers=2),axes=(-3,-2,-1))
    j=(m-N)//2
    padded=np.zeros(v.shape[:-3]+(m,m,m),complex)
    padded[...,j:j+N,j:j+N,j:j+N]=vh*(m/N)**3
    return fft.ifftshift(padded,axes=(-3,-2,-1))
def fftm(v):return fft.fftn(v,axes=(-3,-2,-1),workers=2)
def irm(v):return fft.ifftn(v,axes=(-3,-2,-1),workers=2).real
def write(name,data):
    if data:
        with (out/name).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
Z0=.5*avg(np.sum(ir(curl(U))**2,axis=0))
speed0=np.sqrt(2*12.36)
def diagnostic(U,t,m):
    box=(2*np.pi)**3; cell=box/m**3
    def integ(v):return float(cell*np.sum(v))
    k=fft.fftfreq(m,1/m)
    Kp=[k[:,None,None],k[None,:,None],k[None,None,:]]
    qp=sum(v*v for v in Kp); safeq=np.where(qp>0,qp,1)
    Up=embed(ir(U),m); ut=irm(embed(ir(rhs(U)),m)); u=irm(Up)
    speed2=np.sum(u*u,axis=0); speed=np.sqrt(speed2)
    xi=np.divide(u,speed[None],out=np.zeros_like(u),where=speed[None]>0)
    grad2=np.zeros_like(speed); gradq2=np.zeros_like(speed); flux=np.zeros_like(speed)
    adv=np.zeros_like(u); divergence=np.zeros_like(speed)
    for j in range(3):
        du=irm(1j*Kp[j]*Up); dq=np.sum(xi*du,axis=0)
        grad2+=np.sum(du*du,axis=0); gradq2+=dq*dq
        flux+=u[j]*dq; adv+=u[j]*du; divergence+=du[j]
    E=.5*integ(speed2); Z=.5*integ(grad2); K3=integ(speed**3); W=integ(speed2**2)
    D3=integ(speed*(grad2+gradq2))
    def pressure_hat(region):
        ph=np.zeros((m,m,m),complex)
        for i in range(3):
            for j in range(i,3):
                src=u[i]*u[j]
                if region is not None:src=src*region
                ph-=(1 if i==j else 2)*Kp[i]*Kp[j]*fftm(src)/safeq
        ph[0,0,0]=0
        return ph
    ph=pressure_hat(None); pressure=irm(ph)
    P3=integ(pressure*flux)
    pgrad=np.array([irm(1j*Kp[j]*ph) for j in range(3)])
    lap=irm(-qp*Up)
    physical=-adv-pgrad+nu*lap
    test=speed[None]*u
    def work(v):return integ(np.sum(test*v,axis=0))
    actual=work(ut); projection=work(ut-physical)
    advwork=work(-adv); pressure_work=work(-pgrad); diffwork=work(nu*lap)
    pquad=pressure_work-P3; dquad=diffwork+nu*D3
    defect=actual-(P3-nu*D3+projection+advwork+pquad+dquad)
    assert abs(defect)<1e-8*max(1.,abs(actual),abs(P3),nu*D3)
    weights=np.ones(N//2+1);weights[1:-1]=2
    power=np.sum(abs(U)**2,axis=0)*weights
    tail=float(np.sum(q*q*power*(q>=(N/4)**2))/max(np.sum(q*q*power),1e-300))
    rows=[]
    for alpha in [.5,1.,2.,4.,8.]:
        # U^2 proportional to global Z, with a data-dependent fixed length conversion.
        cutoff=alpha*speed0*np.sqrt(Z/(box*Z0))
        high=speed>cutoff
        hh=pressure_hat(high)
        pl=pressure_hat(~high)
        hp=irm(hh); lp=irm(pl)
        P_h=integ(hp*flux);P_l=integ(lp*flux)
        tail3=integ(speed**3*high); tail2=integ(speed2*high);tail4=integ(speed2**2*high)
        Veff=tail2**2/tail4 if tail4>0 else 0.
        assert abs(P_h+P_l-P3)<1e-8*max(1.,abs(P3),abs(P_h),abs(P_l))
        assert tail3<=np.sqrt(tail2*tail4)+1e-8*max(1.,tail3)
        rec=dict(t=t,N=N,m=m,nu=nu,seeds=a.seeds,alpha=alpha,E=E,Z=Z,K3=K3,W=W,Veff_global=(2*E)**2/W,
                 D3=D3,P3=P3,P_h=P_h,P_l=P_l,K3dot=3*actual,physical_K3dot=3*(P3-nu*D3),
                 projection=projection,advection_quadrature=advwork,pressure_quadrature=pquad,diffusion_quadrature=dquad,
                 corrected_defect=defect,pressure_split_error=P_h+P_l-P3,divergence_max=float(np.max(abs(divergence))),
                 cutoff=float(cutoff),tail3=tail3,tail3_over_K3=tail3/K3,tail_norm_over_nu=tail3**(1/3)/nu,tail_volume=integ(high),
                 tail_energy=tail2/2,tail_Veff=Veff,tail3upper=float(np.sqrt(tail2*tail4)),
                 high_signed_excess=max(0.,P_h-nu*D3/2),high_to_viscous=P_h/(nu*D3),tailQ=tail)
        assert np.isfinite(list(rec.values())).all(),rec
        rows.append(rec)
    return rows
rows=[];t=0.;step=0;next_sample=0.;max_cfl=0.
while True:
    if t+1e-10>=next_sample or t>=a.T-1e-10:
        batch=diagnostic(U,t,3*N//2)
        # Compare base-grid quadrature of the same state at every sampled time.
        batch+=diagnostic(U,t,N)
        rows.extend(batch);write('pressure.csv',rows)
        for rec in batch:print('PRESSURE_TAIL',json.dumps(rec),flush=True)
        next_sample+=a.sample
    if t>=a.T-1e-10:break
    u=ir(U);speed=sum(np.max(abs(v)) for v in u)
    h=min(a.dt,.55*dx/max(speed,1e-12),.5/(nu*np.max(q[mask])),a.T-t,next_sample-t)
    max_cfl=max(max_cfl,h*speed/dx)
    r1=rhs(U);r2=rhs(U+h*r1/2);r3=rhs(U+h*r2/2);r4=rhs(U+h*r3)
    U=project(U+h*(r1+2*r2+2*r3+r4)/6);t+=h;step+=1
    assert np.isfinite(U).all()
summary=dict(N=N,nu=nu,T=t,steps=step,seeds=a.seeds,rows=len(rows),max_cfl=float(max_cfl),
             max_tailQ=max(x['tailQ'] for x in rows),max_corrected_defect=max(abs(x['corrected_defect']) for x in rows),
             max_pressure_split_error=max(abs(x['pressure_split_error']) for x in rows),
             scope='finite periodic diagnostic; padded physical pressure, masked-source quadrature and Galerkin residual explicit; no R3 certificate')
(out/'summary.json').write_text(json.dumps(summary,indent=2));print('SUMMARY',json.dumps(summary),flush=True)
