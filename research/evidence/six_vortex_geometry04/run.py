"""Six localized initial swirl seeds, one full periodic NS velocity field.
Moving soft regions are diagnostics, not identities of persistent vortex tubes.
No forcing, no prescribed turnover, no R3 proof."""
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
initial_C=C.copy()

# Exact geometric split of weighted instantaneous stretching, plus pressure and diffusion.
# Same six-seed flow as SIX-VORTEX02, not a new initial family.
def write(name,data):
    if data:
        with (out/name).open('w') as f:
            wr=csv.DictWriter(f,fieldnames=list(data[0]));wr.writeheader();wr.writerows(data)
def geometry(U,C,t):
    W=curl(U); w=ir(W); u=ir(U); R=rhs(U)
    z=np.sum(w*w,axis=0); E=.5*avg(np.sum(u*u,axis=0)); Z=.5*avg(z)
    wt=ir(curl(R)); F=avg(np.sum(w*wt,axis=0))
    gu=np.array([ir(1j*K[j]*U) for j in range(3)])
    # gu[j,i]=partial_j u_i
    S=.5*(gu+gu.swapaxes(0,1))
    Sw=np.einsum('ijxyz,jxyz->ixyz',S,w,optimize=True)
    pfield=np.sum(w*Sw,axis=0); P=avg(pfield)
    lapw=ir(-q*W); gw=np.array([ir(1j*K[j]*W) for j in range(3)])
    Q=avg(np.sum(gw*gw,axis=(0,1))); del gw
    # Pressure Hessian from the exact resolved quadratic source; pressure Fourier projection.
    # Strict de-alias cut on the base grid; report the Galerkin identity defect.
    ph=ft(np.einsum('ijxyz,jixyz->xyz',gu,gu,optimize=True))/safe
    ph[0,0,0]=0
    ph*=mask
    press=np.zeros_like(z); ds=np.zeros_like(z)
    for i in range(3):
        for j in range(i,3):
            factor=1 if i==j else 2
            press-=factor*w[i]*w[j]*ir(-K[i]*K[j]*ph)
            ds+=factor*nu*w[i]*w[j]*ir(-.5j*q*(K[i]*U[j]+K[j]*U[i]))
    stretch=np.sum(Sw*Sw,axis=0)
    dw=2*nu*np.sum(lapw*Sw,axis=0)
    sr=.5*np.array([ir(1j*K[j]*R) for j in range(3)])
    sr=sr+sr.swapaxes(0,1)
    actual_pdot=avg(2*np.sum(wt*Sw,axis=0)+np.einsum('ixyz,ijxyz,jxyz->xyz',w,sr,w,optimize=True))
    pdot=avg(stretch+press+ds+dw)
    del gu,sr,Sw,wt,lapw,ph
    wf=w.reshape(3,-1).T; sf=S.reshape(3,3,-1).transpose(2,0,1); m=z.ravel()
    raw=np.array([np.exp(sum(np.cos(X[j]-c[j])-1 for j in range(3))/.85**2) for c in C])
    den=raw.sum(axis=0)+.06
    masks=np.vstack([np.ones((1,N**3)),(raw/den).reshape(6,-1),(.06/den).reshape(1,-1)])
    del raw,den
    total=np.zeros((8,3)); align=np.zeros((8,3)); eigen=np.zeros((8,3)); norm=np.zeros(8); neg=np.zeros(8)
    for k0 in range(0,N**3,32768):
        sl=slice(k0,min(k0+32768,N**3)); ss=sf[sl]; ww=wf[sl]; mm=m[sl]
        lam,vec=np.linalg.eigh(ss)
        comp=np.einsum('nki,nk->ni',vec,ww,optimize=True)**2
        mw=masks[:,sl]
        total+=mw@(lam*comp);align+=mw@comp;eigen+=mw@(lam*mm[:,None])
        norm+=mw@(mm*np.sqrt(np.sum(ss*ss,axis=(1,2))))
        neg+=mw@(mm*((lam*comp).sum(axis=1)<0))
    rows=[]
    for i,b in enumerate(masks):
        mass=float(b@m)
        if mass<=0:continue
        L=eigen[i]/mass; Wt=align[i]/mass; J=total[i]/mass
        eff=float(J.sum());gap=float(L[2]-eff)
        rec=dict(t=t,region=i,E=E,Z=Z,F=F,nuQ=nu*Q,
            weighted_Z=mass/(2*N**3),lambda_min=L[0],lambda_mid=L[1],lambda_max=L[2],
            align_min=Wt[0],align_mid=Wt[1],align_max=Wt[2],
            contribution_min=J[0],contribution_mid=J[1],contribution_max=J[2],
            effective_stretch=eff,geometry_gap=gap,mean_strain_norm=norm[i]/mass,
            negative_stretch_weight=neg[i]/mass,efficiency=eff/L[2] if L[2]>0 else 0.,
            stretch_pdot=float(b@stretch.ravel()/N**3),pressure_pdot=float(b@press.ravel()/N**3),
            strain_diffusion_pdot=float(b@ds.ravel()/N**3),omega_diffusion_pdot=float(b@dw.ravel()/N**3),
            pdot_global=actual_pdot,pdot_global_residual=actual_pdot-pdot,
            production_global=P)
        rows.append(rec)
    assert abs(rows[0]['effective_stretch']*2*Z-P)<1e-8*max(1,abs(P))
    return rows
rows=[];t=0.;next_sample=0.;step=0;max_cfl=0.
while True:
    if t+1e-10>=next_sample or t>=a.T-1e-10:
        batch=geometry(U,C,t);rows.extend(batch);write('geometry.csv',rows)
        g=batch[0]
        print('GEOMETRY',json.dumps({k:g[k] for k in ('t','E','Z','F','production_global','nuQ','lambda_max','geometry_gap','effective_stretch','align_min','align_mid','align_max','pressure_pdot','stretch_pdot','strain_diffusion_pdot','omega_diffusion_pdot','pdot_global','pdot_global_residual')}),flush=True)
        next_sample+=a.sample
    if t>=a.T-1e-10:break
    u=ir(U);speed=sum(np.max(abs(v)) for v in u)
    h=min(a.dt,.55*dx/max(speed,1e-12),.5/(nu*np.max(q[mask])),a.T-t,next_sample-t)
    max_cfl=max(max_cfl,h*speed/dx)
    r1=rhs(U);c1=vel(u,C)
    v=U+h*r1/2;c=C+h*c1/2;r2=rhs(v);c2=vel(ir(v),c%(2*np.pi))
    v=U+h*r2/2;c=C+h*c2/2;r3=rhs(v);c3=vel(ir(v),c%(2*np.pi))
    v=U+h*r3;c=C+h*c3;r4=rhs(v);c4=vel(ir(v),c%(2*np.pi))
    U=project(U+h*(r1+2*r2+2*r3+r4)/6);C=(C+h*(c1+2*c2+2*c3+c4)/6)%(2*np.pi)
    t+=h;step+=1
    if not np.all(np.isfinite(U)):raise RuntimeError('nonfinite')
g=rows[::8]
summary=dict(N=N,nu=nu,T=t,steps=step,max_cfl=float(max_cfl),samples=len(g),max_pdot_defect=max(abs(v['pdot_global_residual']) for v in g),scope='periodic Galerkin, base-grid pressure projection and geometric diagnostics, no continuum claim')
(out/'summary.json').write_text(json.dumps(summary,indent=2));print('SUMMARY',json.dumps(summary),flush=True)
