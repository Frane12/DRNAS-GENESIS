"""Six localized initial swirl seeds, one full periodic NS velocity field.
Moving soft regions are diagnostics, not identities of persistent vortex tubes.
No forcing, no prescribed turnover, no R3 proof.
Invariant strain spectral budget, vortex-axis transverse strain and antisymmetric regional enstrophy flux.
The masks are a soft partition, not individually identified vortex tubes. No continuum or causal proof."""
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
p.add_argument('--out',default='six-output')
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
directions/=np.linalg.norm(directions,axis=1)[:,None]
A=np.zeros((3,N,N,N))
for c,d,amp in zip(C,directions,[1.,-.9,1.1,.8,-1.2,1.]):
    g=np.exp(sum(np.cos(X[j]-c[j])-1 for j in range(3))/.65**2)
    A+=amp*d[:,None,None,None]*g
U=project(curl(ft(A))); del A
U*=np.sqrt(12.36/(.5*avg(np.sum(ir(U)**2,axis=0))))

# PACKETS36 diagnostics; fixed periodic Galerkin evolution, no regional identity claim.
# All extensive observables here use volume means. Near shells use the free-space kernel
# with minimum-image displacement < pi, not a reconstruction of the entire periodic kernel.
from itertools import permutations
def avg(x):return float(np.mean(x))
def six_eps():
    for a0,b0,c0 in permutations(range(3)):
        yield a0,b0,c0,1 if (a0,b0,c0) in [(0,1,2),(1,2,0),(2,0,1)] else -1
eps=list(six_eps())
jgrid=np.fft.fftfreq(N)*2*np.pi
Xr=np.broadcast_arrays(jgrid[:,None,None],jgrid[None,:,None],jgrid[None,None,:])
dist=np.sqrt(sum(xx*xx for xx in Xr))
def near_integral(hh,lo,hi):
    # Circular convolution, with cell-volume factor and zero self cell.
    keep=(dist>lo)&(dist<=hi)&(dist>0)
    fac=np.divide(3*dx**3/(4*np.pi),dist**5,out=np.zeros_like(dist),where=keep)
    hat=ft(hh); total=0.
    # Parseval convention: ir(fft(K)*fft(f)) = discrete convolution.
    for i in range(3):
        for l in range(3):
            kern=ft(fac*Xr[i]*Xr[l])
            for j,ll,c,sgn in eps:
                if ll==l:
                    total+=sgn*avg(hh[i]*hh[j]*ir(kern*hat[c]))
    return total
def full_strain_source(hh,om):
    H=ft(hh); uh=curl(H)/safe;uh[:,q==0]=0
    return sum(avg(om[j]*np.sum(om*ir(1j*K[j]*uh),axis=0)) for j in range(3))
def getZ(U):return .5*avg(np.sum(ir(curl(U))**2,axis=0))
def write(name,data):
    if data:
        with (out/name).open('w') as f:
            wr=csv.DictWriter(f,fieldnames=list(data[0]));wr.writeheader();wr.writerows(data)
def diagnostic(U,t,M,Z0):
    W=curl(U); om=ir(W); u=ir(U); wt=ir(curl(rhs(U)))
    mag=np.sqrt(np.sum(om*om,axis=0)); Z=.5*avg(mag**2)
    xi=np.divide(om,mag[None],out=np.zeros_like(om),where=mag[None]>0)
    zdot=avg(np.sum(om*wt,axis=0)); Mdot=max(0.,zdot) if Z>=M*(1-1e-10) else 0.
    prod=np.zeros_like(mag); gm=np.zeros_like(mag); gd=np.zeros_like(mag); adv=np.zeros_like(om)
    for j in range(3):
        dw=ir(1j*K[j]*W); dm=np.sum(xi*dw,axis=0)
        gm+=dm**2; gd+=np.sum((dw-xi*dm)**2,axis=0)
        adv+=u[j]*dw
        prod+=om[j]*np.sum(om*ir(1j*K[j]*U),axis=0)
    Q=avg(gm+gd); lapw=ir(-q*W)
    stretch=np.zeros_like(om)
    for j in range(3):stretch+=om[j]*ir(1j*K[j]*U)
    projection=wt-(stretch-adv+nu*lapw)
    weight=np.ones(N//2+1);weight[1:-1]=2
    power=np.sum(abs(U)**2,axis=0)*weight
    tail=float(np.sum(q*q*power*(q>=(N/4)**2))/max(np.sum(q*q*power),1e-300))
    rows=[]
    for alpha in [.25,.5,1.]:
        b=alpha*np.sqrt(2/Z0); B=b*M; w=np.maximum(mag-B,0); active=mag>B
        frac=np.divide(w,mag,out=np.zeros_like(w),where=mag>0)
        Tb=.5*avg(w*w); Pb=avg(frac*prod); Db=nu*avg(active*gm+frac*gd)
        Gb=avg(active*gm+frac**2*gd); Jb=b*Mdot*avg(w)
        actual=avg(w*np.sum(xi*wt,axis=0))-Jb
        proj=avg(w*np.sum(xi*projection,axis=0))
        # Sampled pointwise diffusion vs continuum integrated-by-parts expression.
        diff_quad=nu*avg(w*np.sum(xi*lapw,axis=0))+Db
        adv_quad=-avg(w*np.sum(xi*adv,axis=0))
        defect=actual-(Pb-Db-Jb+proj+diff_quad+adv_quad)
        HH=om*(mag>2*B)[None]
        Zh=.5*avg(np.sum(HH*HH,axis=0))
        HHfull=full_strain_source(HH,HH)
        # R0 is a diagnostic reference, not a fitted theorem constant.
        R=min(1.5,.85*(Tb/Z0)*(Z0/M)**(4/3))
        # r parameter uses C_N=1 ONLY as diagnostic; no analytic constant claim.
        r=min(R,nu**2/(4*max(Tb,1e-300)))
        near=near_integral(HH,0,r)
        intermediate=near_integral(HH,r,R)
        fixed_near=near_integral(HH,0,.35)
        fixed_mid=near_integral(HH,.35,.85)
        # Record empty/subgrid shell explicitly, not a certificate of absorption.
        rec=dict(t=t,alpha=alpha,E=.5*avg(np.sum(u*u,axis=0)),Z=Z,M=M,F=zdot,P=avg(prod),Q=Q,tailQ=tail,
                 Tb=Tb,Zh=Zh,Pb=Pb,Db=Db,Gb=Gb,Jb=Jb,Tbdot=actual,projection=proj,
                 diffusion_quadrature=diff_quad,advection_quadrature=adv_quad,corrected_defect=defect,
                 HHfull=HHfull,r=r,R=R,r_over_dx=r/dx,R_over_dx=R/dx,
                 near=near,intermediate=intermediate,fixed_near=fixed_near,fixed_mid=fixed_mid,
                 diagnostic_excess=max(0.,intermediate-nu*Q+Db/2),
                 fixed_shell_excess=max(0.,fixed_mid-nu*Q+Db/2))
        assert np.isfinite(list(rec.values())).all(),rec
        assert abs(defect)<1e-8*max(1.,abs(actual),abs(Pb),Db),rec
        assert -1e-10<=nu*Gb<=Db+1e-9 and Db<=nu*Q+1e-9,rec
        rows.append(rec)
    return rows
rows=[];t=0.;step=0;next_sample=0.;Z0=getZ(U);M=Z0;max_cfl=0.
while True:
    Z=getZ(U);M=max(M,Z)
    if t+1e-10>=next_sample or t>=a.T-1e-10:
        batch=diagnostic(U,t,M,Z0);rows.extend(batch);write('tail.csv',rows)
        for rec in batch:print('EXTREME',json.dumps(rec),flush=True)
        next_sample+=a.sample
    if t>=a.T-1e-10:break
    u=ir(U);speed=sum(np.max(abs(v)) for v in u)
    h=min(a.dt,.55*dx/max(speed,1e-12),.5/(nu*np.max(q[mask])),a.T-t,next_sample-t)
    max_cfl=max(max_cfl,h*speed/dx)
    r1=rhs(U);r2=rhs(U+h*r1/2);r3=rhs(U+h*r2/2);r4=rhs(U+h*r3)
    U=project(U+h*(r1+2*r2+2*r3+r4)/6);t+=h;step+=1
    assert np.isfinite(U).all()
summary=dict(N=N,nu=nu,T=t,steps=step,rows=len(rows),max_cfl=float(max_cfl),
             max_tailQ=max(v['tailQ'] for v in rows),
             max_corrected_defect=max(abs(v['corrected_defect']) for v in rows),
             max_projection=max(abs(v['projection']) for v in rows),
             max_diffusion_quadrature=max(abs(v['diffusion_quadrature']) for v in rows),
             max_advection_quadrature=max(abs(v['advection_quadrature']) for v in rows),
             scope='finite periodic diagnostics; C_N=1 diagnostic only; free-space near shell quadrature; no R3 certificate')
(out/'summary.json').write_text(json.dumps(summary,indent=2));print('SUMMARY',json.dumps(summary),flush=True)
