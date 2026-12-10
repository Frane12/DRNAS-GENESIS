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
    masks=[q<=1]+[(q>c*c/4)&(q<=c*c) for c in cuts[1:]]+[q>cuts[-1]**2]
    fields=[ir(U*m) for m in masks]
    curl=np.empty_like(U)
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        curl[i]=1j*(K[j]*U[k]-K[k]*U[j])
    omegas=[ir(curl*m) for m in masks]; omega=ir(curl);del curl
    W=np.zeros((len(masks),len(masks)))
    u=ir(U); n=len(fields); T=np.zeros((n,n)); G=np.zeros((n,n))
    for j,m in enumerate(masks):
        adv=np.zeros_like(u)
        for k in range(3):
            grad=ir(1j*K[k]*U*m)
            adv+=u[k]*grad
            for i,om in enumerate(omegas):
                W[i,j]+=V*float(np.mean(om[k]*np.sum(omega*grad,axis=0)+omega[k]*np.sum(om*grad,axis=0)))/2
            for i,h in enumerate(fields):
                G[i,j]-=V*float(np.mean(h[k]*np.sum(h*grad,axis=0)))
        for i,h in enumerate(fields):T[i,j]=-V*float(np.mean(np.sum(h*adv,axis=0)))
    energies=[float(np.sum(e,where=m))/2 for m in masks]
    diss=[float(np.sum(q*e,where=m)) for m in masks]
    flux=[float(np.sum(f,where=m)) for m in masks]
    scale=max(1.,float(np.max(abs(T))),max(map(abs,flux)))
    err=max(float(np.max(abs(T+T.T))),float(np.max(abs(T.sum(axis=1)-flux))))/scale
    assert err<1e-8
    fullW=float(np.sum(q*f)); assert abs(W.sum()-fullW)<1e-8*max(1.,np.sum(abs(W)))
    Z=float(np.sum(q*e))/2; Q=float(np.sum(q*q*e)); L=1+max(0.,math.log(Z/initial_Z)) if Z>0 else 1.
    cap=2*(Z/initial_Z)**(1/3)*L**(2/3)
    cumulative=np.cumsum(W.sum(axis=0)); M=max([0.]+[float(cumulative[i]) for i,c in enumerate(cuts) if c<=cap])
    R=max(0.,fullW-M-nu*Q)
    packet_trace.append(dict(t=t,E=energies,D=diss,T=T.tolist(),G=G.tolist(),closure=err,W=W.tolist(),Z=Z,Q=Q,M=M,R=R,record=bool(Z>=record_Z*(1-1e-12) and fullW>nu*Q),J_density=R*R/max(nu*Q*L*L,1e-30)))
    return [dict(t=t,K=c,P=c*max(0.,float(np.sum(f,where=cutmask[c]))-.5*nu*float(np.sum(q*e,where=cutmask[c])))) for c in cuts]
packet_trace=[]
def trap(ts,ys):
    return float(sum((b-a)*(x+y)/2 for a,b,x,y in zip(ts,ts[1:],ys,ys[1:])))
steps=round(a.T/dt);stride=max(1,round(a.sample/dt))
assert steps>=1
rows=[];trace=[]
initial_Z=float(np.sum(q*densities(U)[0]))/2
record_Z=initial_Z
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
    record_Z=max(record_Z,Z/2)
    if sample:
        assert abs(f.sum())<=1e-9*max(1.,np.sum(abs(f)))
        rr=diagnostics(e,f,j*dt,U);rows.extend(rr)
        if a.family=='shear':
            assert max(abs(v) for row in packet_trace[-1]['T'] for v in row)<1e-9*V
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
summary['sampled_record_J']=trap([r['t'] for r in packet_trace],[r['J_density'] if r['record'] else 0. for r in packet_trace])
summary['record_samples']=sum(r['record'] for r in packet_trace)
summary['critical_sum']=sum(v['I'] for v in summary['cuts'].values())
(out/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary),flush=True)
assert summary['energy_closure']<.005
assert max(x['closure'] for x in packet_trace)<1e-8
