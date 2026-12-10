"""Research only: periodic Galerkin replay of the moving-threshold L3 tail budget.
Preregistered L0=initial RMS vorticity, c=.01 in volume-average code units,
Ystar=1, T=2.2. No claim for continuum R3."""
import argparse,csv,json,math
from pathlib import Path
import numpy as np
from scipy import fft
p=argparse.ArgumentParser()
p.add_argument('--n',type=int,required=True)
p.add_argument('--nu',type=float,required=True)
p.add_argument('--dt',type=float,required=True)
p.add_argument('--T',type=float,default=2.2)
p.add_argument('--sample',type=float,default=.05)
p.add_argument('--family',choices=['reference','perturbed','shear'],default='reference')
p.add_argument('--out',required=True)
a=p.parse_args()
N,nu,dt=a.n,a.nu,a.dt
assert N%2==0 and nu>0 and dt>0 and abs(round(a.T/dt)*dt-a.T)<1e-10
out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
axes=(-3,-2,-1)
def ks(n):
    k=fft.fftfreq(n,1/n)
    return (k[:,None,None],k[None,:,None],fft.rfftfreq(n,1/n)[None,None,:])
K=ks(N); q=sum(k*k for k in K);safe=np.where(q>0,q,1.)
mask=(abs(K[0])<N/3)&(abs(K[1])<N/3)&(abs(K[2])<N/3)
weight=np.ones(N//2+1);weight[1:-1]=2
def ft(x):return fft.rfftn(x,axes=axes,workers=2)
def ir(x,n=N):return fft.irfftn(x,s=(n,n,n),axes=axes,workers=2)
def project(U):
    d=sum(K[i]*U[i] for i in range(3))/safe
    for i in range(3):U[i]-=K[i]*d
    U*=mask;U[:,0,0,0]=0
    return U
def curl(U):return np.array([1j*(K[(i+1)%3]*U[(i+2)%3]-K[(i+2)%3]*U[(i+1)%3]) for i in range(3)])
def inner(U,V,m=1):return sum(float(np.sum((U[i].conj()*V[i]).real*weight*m,dtype=np.float64)) for i in range(3))/N**6
def rhs(U):
    u=ir(U);w=ir(curl(U))
    R=project(ft(np.cross(u,w,axisa=0,axisb=0,axisc=0)))
    cfl=dt*sum(float(np.max(abs(x))) for x in u)/(2*np.pi/N)
    return R-nu*q*U,cfl
def phys(U,M):
    if M==N:return ir(U)
    d=(M-N)//2
    P=np.zeros(U.shape[:-3]+(M,M,M//2+1),dtype=np.complex128)
    P[...,d:d+N,d:d+N,:N//2+1]=np.fft.fftshift(U,axes=(-3,-2))
    P=np.fft.ifftshift(P,axes=(-3,-2))*(M/N)**3
    return ir(P,M)
x=2*np.pi*np.arange(N)/N
u=np.zeros((3,N,N,N))
if a.family=='shear':
    u[0]=np.sin(x)[None,:,None]-np.sin(3*x)[None,:,None]/3
else:
    u[0]=-1.2*np.sin(x)[None,None,:]
    u[1]=-4*np.sin(x)[:,None,None]
    u[2]=-4*np.sin(x)[None,:,None]-4*np.sin(x[:,None]+x[None,:])[:,:,None]
    if a.family=='perturbed':
        u[0]+=.6*np.sin(x)[None,:,None]
        u[1]+=.6*np.sin(x)[None,None,:]
        u[2]+=.6*np.sin(x)[:,None,None]
U=project(ft(u));del u
E0=inner(U,U)/2;Z0=inner(U,U,q)/2
L0=math.sqrt(2*Z0);c=.01
def avg(x):return float(np.mean(x,dtype=np.float64))
def budget(U,R,E,Z,M):
    L=L0*math.exp(c*(E0-E)/(2*nu))
    Wh=curl(U);w=phys(Wh,M);u=phys(U,M)
    w2=np.sum(w*w,axis=0);wabs=np.sqrt(w2);v=wabs/L;z=np.maximum(v-1,0)
    active=wabs>L
    inv=np.divide(1.,wabs,out=np.zeros_like(wabs),where=active)
    xi=w*inv
    B=3*z*z/L
    stretch=np.zeros_like(wabs);adv=np.zeros_like(wabs);qa=np.zeros_like(wabs);qall=np.zeros_like(wabs)
    for j in range(3):
        dw=phys(1j*K[j]*Wh,M)
        du=phys(1j*K[j]*U,M)
        amp=np.sum(xi*dw,axis=0)
        qa+=amp*amp
        qall+=np.sum(dw*dw,axis=0)
        stretch+=w[j]*np.sum(xi*du,axis=0)
        adv+=u[j]*amp
    direct=avg(B*(np.sum(xi*phys(curl(R),M),axis=0)-c*Z*wabs))
    nonlinear=phys(curl(R+nu*q*U),M)
    correction=avg(B*(np.sum(xi*nonlinear,axis=0)-stretch+adv))
    ds=avg(B*stretch)
    dd=-avg(B*nu*np.maximum(qall-qa,0)*inv)
    da=-6*nu*avg(z*qa)/(L*L)
    threshold=-avg(B*c*Z*wabs)
    y=avg(z**3)
    total=ds+dd+da+threshold+correction
    return dict(M=M,L=L,Y=y,Ydot=direct,stretch=ds,direction=dd,amplitude=da,threshold=threshold,projection=correction,closure=direct-total,active=avg(active),X=(y+1)**(2/3),moment_density=(max(direct,0)/3)/(y+1)**(1/3))
def trap(t,v):return float(np.trapz(v,t)) if hasattr(np,'trapz') else float(np.trapezoid(v,t))
rows=[];trace=[]
steps=round(a.T/dt);stride=max(1,round(a.sample/dt))
for j in range(steps+1):
    R,cfl=rhs(U);E=inner(U,U)/2;Z=inner(U,U,q)/2;Q=inner(U,U,q*q);F=inner(U,R,q)
    tail=inner(U,U,q*q*(q>=(N/4)**2))/max(Q,1e-30)
    assert np.isfinite(F) and cfl<.8,(j,F,cfl)
    trace.append(dict(t=j*dt,E=E,Z=Z,Q=Q,F=F,cfl=cfl,Qtail=tail))
    if j%stride==0 or j==steps:
        d=budget(U,R,E,Z,3*N//2)
        d.update(trace[-1])
        if j==0 or j==steps or j%(5*stride)==0:
            native=budget(U,R,E,Z,N)
            d['native_Y']=native['Y'];d['native_Ydot']=native['Ydot']
            print(json.dumps(d),flush=True)
        else:d['native_Y']=None;d['native_Ydot']=None
        rows.append(d)
    if j==steps:break
    R1,_=rhs(U+.5*dt*R)
    R2,_=rhs(U+.5*dt*R1)
    R3,_=rhs(U+dt*R2)
    U=project(U+dt*(R+2*R1+2*R2+R3)/6)
def write(name,items):
    with (out/name).open('w') as f:
        wr=csv.DictWriter(f,fieldnames=list(items[0]));wr.writeheader();wr.writerows(items)
write('trace.csv',trace);write('tail.csv',rows)
ts=[r['t'] for r in rows];tt=[r['t'] for r in trace]
zc=abs(trace[-1]['Z']-Z0-trap(tt,[r['F'] for r in trace]))/max(Z0,1e-30)
ec=abs(trace[-1]['E']-E0+2*nu*trap(tt,[r['Z'] for r in trace]))/max(E0,1e-30)
cycles=[];start=None
for r in trace:
    if r['F']>0 and start is None:start=r['t']
    elif r['F']<=0 and start is not None:cycles.append([start,r['t']]);start=None
if start is not None:cycles.append([start,tt[-1]])
s=dict(scope='periodic Galerkin; sampled quadrature; R3 UNKNOWN',N=N,nu=nu,dt=dt,T=tt[-1],family=a.family,L0=L0,c=c,Ystar=1,
    Y0=rows[0]['Y'],Yend=rows[-1]['Y'],Ymax=max(r['Y'] for r in rows),Zmax=max(r['Z'] for r in trace),growth_windows=cycles,
    positive_moment=trap(ts,[(a.T-r['t'])*r['moment_density'] for r in rows]),
    signed_moment=trap(ts,[(a.T-r['t'])*r['Ydot']/3/(r['Y']+1)**(1/3) for r in rows]),
    max_budget_defect=max(abs(r['closure']) for r in rows),energy_defect=ec,enstrophy_defect=zc,max_Qtail=max(r['Qtail'] for r in trace),
    max_projection=max(abs(r['projection']) for r in rows),
    max_native_Y_difference=max(abs(r['Y']-r['native_Y']) for r in rows if r['native_Y'] is not None),
    max_native_Ydot_difference=max(abs(r['Ydot']-r['native_Ydot']) for r in rows if r['native_Ydot'] is not None))
s['resolution_warning']=s['max_Qtail']>.02
(out/'summary.json').write_text(json.dumps(s,indent=2));print(json.dumps(s),flush=True)
assert ec<.005 and zc<.005
if a.family=='shear':
    assert max(abs(r['stretch']) for r in rows)<1e-8
    assert max(r['Ydot'] for r in rows)<1e-8
    assert s['max_budget_defect']<.01
