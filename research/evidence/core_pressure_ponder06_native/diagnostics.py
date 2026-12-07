"""Actual periodic Galerkin NS diagnostics; finite resolution, not continuum proof."""
import numpy as np, json, pathlib
out=pathlib.Path("pressure-ponder-output");out.mkdir(exist_ok=True)
axes=(-3,-2,-1)
def fft(x):return np.fft.fftn(x,axes=axes)
def real(x):return np.fft.ifftn(x,axes=axes).real
def cross(a,b):return np.cross(a,b,axisa=0,axisb=0,axisc=0)
def dot(a,b):return np.sum(a*b,axis=0)
def solve(n,nu,eps,T=.8,dt=.004):
    k=np.stack(np.meshgrid(*[np.fft.fftfreq(n,1/n)]*3,indexing='ij'))
    k2=dot(k,k);safe=np.where(k2==0,1,k2)
    mask=np.all(np.abs(k)<n/3,axis=0)
    def project(h):return (h-k*dot(k,h)/safe)*mask
    def curl(h):return 1j*cross(k,h)
    def rhs(h):return project(fft(cross(real(h),real(curl(h)))))-nu*k2*h
    x,y,z=np.meshgrid(*[np.arange(n)*2*np.pi/n]*3,indexing='ij')
    a=1.2*(1+eps);b=4.
    h=project(fft(np.stack([-a*np.sin(z),-b*np.sin(x),-b*(np.sin(y)+np.sin(x+y))])))
    def grad(h):return np.stack([real(1j*k[j]*h) for j in range(3)],axis=1)
    def diagnostic(h,t):
        u=real(h);wh=curl(h);w=real(wh);A=grad(h);S=(A+A.swapaxes(0,1))/2
        Sw=np.einsum('ij...,j...->i...',S,w)
        P=float(np.mean(dot(w,Sw)));Z=float(np.mean(dot(w,w))/2);E=float(np.mean(dot(u,u))/2)
        lw=real(-k2*wh);Q=float(-np.mean(dot(w,lw)))
        trA2=np.einsum('ij...,ji...->...',A,A)
        ph=fft(trA2)/safe;ph[0,0,0]=0
        # pressure Hessian from the resolved velocity's quadratic pressure source.
        def ph_term(band):
            H=np.stack([np.stack([real(-k[i]*k[j]*ph*band) for j in range(3)]) for i in range(3)])
            return float(np.mean(np.einsum('i...,ij...,j...->...',w,H,w)))
        hlow=ph_term(k2<=4);hhigh=ph_term(k2>4)
        lA=grad(-k2*h);lS=(lA+lA.swapaxes(0,1))/2
        strain=float(np.mean(dot(Sw,Sw)))
        visc=float(nu*np.mean(2*dot(lw,Sw)+np.einsum('i...,ij...,j...->...',w,lS,w)))
        ht=rhs(h);wt=real(curl(ht));At=grad(ht);St=(At+At.swapaxes(0,1))/2
        pprime=float(np.mean(2*dot(wt,Sw)+np.einsum('i...,ij...,j...->...',w,St,w)))
        qprime=float(-2*np.mean(dot(lw,wt)))
        theory=strain-hlow-hhigh+visc
        return dict(t=t,E=E,Z=Z,Q=Q,P=P,F=P-nu*Q,strain=strain,Hlow=hlow,Hhigh=hhigh,visc=visc,nuQprime=nu*qprime,Pprime=pprime,Fprime=pprime-nu*qprime,Pprime_residual=pprime-theory)
    rows=[]
    for i in range(round(T/dt)+1):
        if i%5==0:rows.append(diagnostic(h,i*dt))
        if i==round(T/dt):break
        a1=rhs(h);a2=rhs(h+dt*a1/2);a3=rhs(h+dt*a2/2);a4=rhs(h+dt*a3)
        h=project(h+dt*(a1+2*a2+2*a3+a4)/6)
    assert all(np.isfinite(v) for r in rows for v in r.values())
    turning=[]
    for r,s in zip(rows,rows[1:]):
        if r['F']>0 and s['F']<=0:
            t=r['t']+(s['t']-r['t'])*r['F']/(r['F']-s['F'])
            turning.append(dict(t_interp=t,before=r,after=s))
    near=min(rows,key=lambda r:abs(r['F'])/(abs(r['P'])+nu*r['Q']+1e-30))
    report=dict(n=n,nu=nu,eps=eps,T=T,dt=dt,samples=len(rows),Zratio=rows[-1]['Z']/rows[0]['Z'],turnovers=turning,nearest_balance=near,
        max_relative_pprime_residual=max(abs(r['Pprime_residual'])/(abs(r['strain'])+abs(r['Hlow'])+abs(r['Hhigh'])+abs(r['visc'])+1e-30) for r in rows),
        pressure_hessian_positive_samples=sum(r['Hlow']+r['Hhigh']>0 for r in rows),pressure_hessian_negative_samples=sum(r['Hlow']+r['Hhigh']<0 for r in rows),
        high_band_signs=[sum(r['Hhigh']>0 for r in rows),sum(r['Hhigh']<0 for r in rows)])
    (out/f"trajectory-{n}-{nu}-{eps}.json").write_text(json.dumps(rows,indent=2))
    print("PDE_RESULT "+json.dumps(report),flush=True)
    return report
reports=[solve(*p) for p in [(24,.08,0),(32,.08,0),(32,.08,-.001),(32,.08,.001),(32,.02,0),(32,.2,0)]]
(out/"pde-summary.json").write_text(json.dumps(reports,indent=2))
print("PDE_DIAGNOSTICS_COMPLETED",len(reports),flush=True)
