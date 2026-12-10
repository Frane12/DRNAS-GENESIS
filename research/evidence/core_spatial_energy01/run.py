"""Paired periodic Galerkin critical ratio audit. No continuum regularity claim."""
import argparse,csv,json,math
from pathlib import Path
import numpy as np
from scipy import fft
p=argparse.ArgumentParser()
for key,typ in [('n',int),('dt',float),('nu',float)]:p.add_argument('--'+key,type=typ,required=True)
p.add_argument('--T',type=float,default=1.5)
p.add_argument('--sample',type=float,default=.02)
p.add_argument('--family',choices=['reference','triad','shear','perturbed'],default='reference')
p.add_argument('--out',required=True)
a=p.parse_args()
N,dt,nu=a.n,a.dt,a.nu
assert N%2==0 and N>=16 and dt>0 and nu>0
out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
axes=(-3,-2,-1)
k=fft.fftfreq(N,1/N)
K=(k[:,None,None],k[None,:,None],fft.rfftfreq(N,1/N)[None,None,:])
q=sum(v*v for v in K);safe=np.where(q>0,q,1)
mask=(abs(K[0])<N/3)&(abs(K[1])<N/3)&(abs(K[2])<N/3)
weight=np.ones(N//2+1);weight[1:-1]=2
V=(2*np.pi)**3; norm=V/N**6
def ft(x):return fft.rfftn(x,axes=axes,workers=2)
def ir(x):return fft.irfftn(x,s=(N,N,N),axes=axes,workers=2)
def project(U):
    d=np.zeros_like(U[0])
    for i in range(3):d+=K[i]*U[i]
    d/=safe
    for i in range(3):U[i]-=K[i]*d
    U*=mask;U[:,0,0,0]=0
    return U
def densities(U,R=None):
    e=np.zeros_like(q);f=np.zeros_like(q) if R is not None else None
    for i in range(3):
        e+=U[i].real**2+U[i].imag**2
        if R is not None:f+=U[i].real*R[i].real+U[i].imag*R[i].imag
    e*=weight*norm
    if f is not None:f*=weight*norm
    return e,f
def nonlinear(U):
    u=ir(U);vmax=sum(float(np.max(abs(x))) for x in u)
    ch=np.empty_like(U)
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        ch[i]=1j*(K[j]*U[k]-K[k]*U[j])
    w=ir(ch);del ch
    R=np.empty_like(U)
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        R[i]=ft(u[j]*w[k]-u[k]*w[j])
    del u,w
    return project(R),vmax
def damping(R,U):
    for i in range(3):R[i]-=nu*q*U[i]
    return R
x=2*np.pi*np.arange(N)/N
u=np.zeros((3,N,N,N))
if a.family=='triad':
    u[1]=np.cos(3*x)[:,None,None]
    u[2]=np.cos(3*x)[None,:,None]+np.sin(3*x[:,None]+3*x[None,:])[:,:,None]
elif a.family=='shear':
    u[0]=np.sin(x)[None,:,None]
else:
    u[0]=-1.2*np.sin(x)[None,None,:]
    u[1]=-4*np.sin(x)[:,None,None]
    u[2]=-4*np.sin(x)[None,:,None]-4*np.sin(x[:,None]+x[None,:])[:,:,None]
if a.family=='perturbed':
    u[0]+=.6*np.sin(x)[None,:,None]
    u[1]+=.6*np.sin(x)[None,None,:]
    u[2]+=.6*np.sin(x)[:,None,None]
U=project(ft(u));del u
cuts=[2**j for j in range(int(math.floor(math.log2(N/4)))+1)]
cutmask={c:q>c*c for c in cuts}
# Orthogonal projections, 2/3-dealiased Fourier support and periodic integrals.
# For cubic integrals the strict component mask prevents wraparound in the zero mode.
names=('a_grad_b','b_grad_a','b_grad_b','h_grad_a','h_grad_b')
def diagnostics(e,f,t,U):
    u=ir(U); energy=.5*np.sum(u*u,axis=0)
    A=np.array([[ir(1j*K[j]*U[i]) for j in range(3)] for i in range(3)])
    omega=np.array([A[2,1]-A[1,2],A[0,2]-A[2,0],A[1,0]-A[0,1]])
    w2=np.sum(omega**2,axis=0)
    source=np.einsum('ijxyz,jixyz->xyz',A,A)
    ph=ft(source)/safe;ph[0,0,0]=0
    pressure=ir(ph)
    diss=nu*np.sum(A*A,axis=(0,1))
    # Exact Galerkin local balance includes the projection residual.
    R,_=nonlinear(U)
    rhs=ir(R-nu*q*U)
    edot=np.sum(u*rhs,axis=0)
    adv=np.zeros_like(u)
    for j in range(3):adv+=u[j]*A[:,j]
    gradp=np.array([ir(1j*k*ph) for k in K])
    lapu=ir(-q*U)
    residual=rhs+adv+gradp-nu*lapu
    transport=-np.sum(u*adv,axis=0)
    pwork=-np.sum(u*gradp,axis=0)
    diffusion=nu*np.sum(u*lapu,axis=0)+diss
    correction=np.sum(u*residual,axis=0)
    closure=float(np.max(abs(edot-transport-pwork-diffusion+diss-correction)))
    assert closure<1e-8*max(1.,float(np.max(abs(edot))))
    regions={}
    for frac in (.01,.05,.1):
        hot=w2>=np.quantile(w2,1-frac)
        def integ(x):return V*float(np.mean(x*hot))
        regions[str(frac)]=dict(volume_fraction=float(hot.mean()),energy=integ(energy),enstrophy=integ(w2)/2,transport=integ(transport),pressure=integ(pwork),diffusion=integ(diffusion),dissipation=integ(diss),projection=integ(correction),energy_rate_fixed_region=integ(edot))
    packet_trace.append(dict(t=t,E=float(e.sum())/2,Z=float(np.sum(q*e))/2,energy_quantiles=np.quantile(energy,[0,.5,.9,.99,1]).tolist(),regions=regions,closure=closure,record=bool(float(np.sum(q*e))>=record_Z*(1-1e-12))))
    # Coarse spatial maps preserve local averages, not point maxima.
    if N%8==0:
        def coarse(x):return x.reshape(8,N//8,8,N//8,8,N//8).mean(axis=(1,3,5))
        np.savez_compressed(out/('map_%07d.npz'%round(t/dt)),energy=coarse(energy),vorticity2=coarse(w2),pressure=coarse(pressure),dissipation=coarse(diss),transport=coarse(transport),pressure_work=coarse(pwork),projection=coarse(correction))
    return [dict(t=t,K=c,P=c*max(0.,float(np.sum(f,where=cutmask[c]))-.5*nu*float(np.sum(q*e,where=cutmask[c])))) for c in cuts]
packet_trace=[]
def trap(ts,ys):
    return float(sum((b-a)*(x+y)/2 for a,b,x,y in zip(ts,ts[1:],ys,ys[1:])))
steps=round(a.T/dt);stride=max(1,round(a.sample/dt))
assert steps>=1
rows=[];trace=[];record_Z=0.
for j in range(steps+1):
    R,vmax=nonlinear(U)
    sample=j%stride==0 or j==steps
    e,f=densities(U,R if sample else None)
    E=.5*float(e.sum());Z=float(np.sum(q*e));Q=float(np.sum(q*q*e))
    cfl=dt*vmax/(2*np.pi/N)
    ztail=float(np.sum(q*e,where=q>=(N/4)**2))/max(Z,1e-30)
    qtail=float(np.sum(q*q*e,where=q>=(N/4)**2))/max(Q,1e-30)
    assert np.isfinite(Z) and cfl<.8
    trace.append(dict(t=j*dt,E=E,Z=Z,Q=Q,cfl=cfl,Ztail=ztail,Qtail=qtail))
    record_Z=max(record_Z,Z)
    if sample:
        assert abs(f.sum())<=1e-9*max(1.,np.sum(abs(f)))
        rr=diagnostics(e,f,j*dt,U);rows.extend(rr)
        if a.family=='shear':
            assert abs(packet_trace[-1]['regions']['0.01']['pressure'])<1e-9*V
        if j%(10*stride)==0 or j==steps:
            print('sample',N,nu,a.family,j*dt,'Z',Z,'Pmax',max(x['P'] for x in rr),flush=True)
    del e,f
    if j==steps:break
    R=damping(R,U);acc=R.copy()
    Y=U+.5*dt*R;del R
    R,_=nonlinear(Y);damping(R,Y);del Y
    acc+=2*R;Y=U+.5*dt*R;del R
    R,_=nonlinear(Y);damping(R,Y);del Y
    acc+=2*R;Y=U+dt*R;del R
    R,_=nonlinear(Y);damping(R,Y);del Y
    acc+=R;del R
    U+=dt/6*acc;del acc
    project(U)
def write(name,data):
    with (out/name).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
write('cut_trace.csv',rows);write('energy_trace.csv',trace)
(out/'packets.json').write_text(json.dumps(packet_trace))
ts=[r['t'] for r in trace]
intZ=trap(ts,[r['Z'] for r in trace]);E0=2*trace[0]['E']
summary=dict(scope='periodic Galerkin; sampled trapezoid; no continuum R3 claim',
             N=N,dt=dt,nu=nu,family=a.family,T=ts[-1],E0=E0,
             energy_closure=abs(trace[-1]['E']-trace[0]['E']+nu*intZ)/max(trace[0]['E'],1e-30),
             max_cfl=max(r['cfl'] for r in trace),max_Ztail=max(r['Ztail'] for r in trace),
             max_Qtail=max(r['Qtail'] for r in trace),cuts={},ratios={})
summary['resolution_warning']=summary['max_Qtail']>.02
P={c:[r['P'] for r in rows if r['K']==c] for c in cuts}
tt=[r['t'] for r in rows if r['K']==cuts[0]]
for c in cuts:summary['cuts'][str(c)]={'I':trap(tt,P[c])}
for c,d in zip(cuts,cuts[1:]):
    i,j=summary['cuts'][str(c)]['I'],summary['cuts'][str(d)]['I']
    defects=[max(0.,y-.75*x) for x,y in zip(P[c],P[d])]
    summary['ratios'][str(c)+'_'+str(d)]=dict(ratio=j/i if i>0 else None,
        integrated_defect=max(0.,j-.75*i),pointwise_defect=trap(tt,defects),
        sampled_exceedances=sum(x>1e-8 for x in defects),max_sampled_defect=max(defects))
summary['critical_sum']=sum(v['I'] for v in summary['cuts'].values())
(out/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary),flush=True)
assert summary['energy_closure']<.005
assert max(x['closure'] for x in packet_trace)<1e-8
