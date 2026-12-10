"""Periodic Galerkin experiment: critical transfer occupation, not an R3 proof."""
import argparse,csv,json,math
from pathlib import Path
import numpy as np
from scipy import fft
p=argparse.ArgumentParser()
p.add_argument('--n',type=int,required=True)
p.add_argument('--dt',type=float,required=True)
p.add_argument('--nu',type=float,required=True)
p.add_argument('--T',type=float,default=1.5)
p.add_argument('--sample',type=float,default=.02)
p.add_argument('--family',choices=['reference','shear'],default='reference')
p.add_argument('--out',required=True)
a=p.parse_args()
N,dt,nu=a.n,a.dt,a.nu
assert N%2==0 and N>=16 and dt>0 and nu>0
out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
axes=(-3,-2,-1)
k=fft.fftfreq(N,1/N)
K=(k[:,None,None],k[None,:,None],fft.rfftfreq(N,1/N)[None,None,:])
q=sum(v*v for v in K);safe=np.where(q>0,q,1);kmag=np.sqrt(q)
mask=(abs(K[0])<N/3)&(abs(K[1])<N/3)&(abs(K[2])<N/3)
weight=np.ones(N//2+1);weight[1:-1]=2
V=(2*np.pi)**3
def ft(x):return fft.rfftn(x,axes=axes,workers=2)
def ir(x):return fft.irfftn(x,s=(N,N,N),axes=axes,workers=2)
def project(U):
    d=sum(K[i]*U[i] for i in range(3))/safe
    for i in range(3):U[i]-=K[i]*d
    U*=mask;U[:,0,0,0]=0
    return U
def inner(U,W,M=1):
    return float(V*np.sum(np.real(np.conj(U)*W)*M*weight,dtype=np.float64)/N**6)
def rhs(U):
    u=ir(U)
    w=ir(np.array([1j*(K[(i+1)%3]*U[(i+2)%3]-K[(i+2)%3]*U[(i+1)%3]) for i in range(3)]))
    R=project(ft(np.array([u[(i+1)%3]*w[(i+2)%3]-u[(i+2)%3]*w[(i+1)%3] for i in range(3)])))
    vmax=sum(float(np.max(abs(x))) for x in u)
    return R-nu*q*U,R,vmax
x=2*np.pi*np.arange(N)/N
u=np.zeros((3,N,N,N))
if a.family=='shear':u[0]=np.sin(x)[None,:,None]
else:
    u[0]=-1.2*np.sin(x)[None,None,:]
    u[1]=-4*np.sin(x)[:,None,None]
    u[2]=-4*np.sin(x)[None,:,None]-4*np.sin(x[:,None]+x[None,:])[:,:,None]
U=project(ft(u));del u
cuts=[2**j for j in range(int(math.floor(math.log2(N/4)))+1)]
cutdata=[]
for c in cuts:
    lo=q<=c*c; half=q<=c*c/4;hi=~lo;band=lo&~half
    # Mean-zero periodic Fourier Cauchy constant; do not identify with R3.
    nonzero=q>0
    C=(math.sqrt(float(np.sum(weight*(lo&nonzero))))+c*math.sqrt(float(np.sum(weight*(half&nonzero)/safe))))/math.sqrt(V)
    cutdata.append((c,lo,half,hi,band,C))
def diagnostics(U,R,t,Z):
    mag=np.sqrt(np.sum(abs(U)**2,axis=0))*weight/N**3
    rows=[]
    for c,lo,half,hi,band,C in cutdata:
        H=inner(U,U,hi);B=inner(U,U,band);Dh=inner(U,U,q*hi)
        Pi=inner(U,R,hi)
        g=float(np.sum(mag*kmag*lo))
        m=g+c*float(np.sum(mag*half))
        threshold=nu*c*c/8
        # Exact Fourier l1 envelope for the continuum trigonometric polynomial.
        bound=g*H+m*math.sqrt(max(0,H*B))
        assert abs(Pi)<=bound+1e-8*max(1,abs(Pi),bound), (c,Pi,bound)
        assert m<=C*math.sqrt(Z)+1e-8*max(1,m)
        l=U*lo;grad2=np.zeros((N,N,N))
        for d in K:
            grad2+=np.sum(ir(1j*d*l)**2,axis=0)
        grid=float(np.sqrt(grad2.max()))+c*float(np.sqrt(np.sum(ir(U*half)**2,axis=0).max()))
        assert grid<=m+1e-8*max(1,m)
        r=max(0.,m-threshold)
        residual=Pi-.5*nu*Dh
        rows.append(dict(t=t,K=c,H=H,B=B,Dh=Dh,Pi=Pi,m_upper=m,m_grid=grid,
            threshold=threshold,grid_gap=grid-threshold,upper_gap=m-threshold,
            excess_upper=r,weighted_upper=c*r*(3*H+B),
            signed_gap=residual,weighted_signed=c*max(0.,residual),
            Z=Z,Z_threshold=(threshold/C)**2 if C else None,
            parabolic_rate=nu*c*c,bound=bound,C_periodic=C))
    return rows
def trap(ts,ys):
    return float(sum((b-a)*(x+y)/2 for a,b,x,y in zip(ts,ts[1:],ys,ys[1:])))
def occupation(ts,ys):
    # Positive-set duration of the PIECEWISE LINEAR interpolant only.
    windows=[]
    for a,b,x,y in zip(ts,ts[1:],ys,ys[1:]):
        if x>0 and y>0:l,r=a,b
        elif x<=0 and y<=0:continue
        else:
            cross=a+(b-a)*(-x)/(y-x)
            l,r=(a,cross) if x>0 else (cross,b)
        if r<=l:continue
        if windows and abs(l-windows[-1][1])<=1e-12:windows[-1][1]=r
        else:windows.append([l,r])
    return dict(duration=sum(b-a for a,b in windows),episodes=len(windows),
                longest=max((b-a for a,b in windows),default=0.))
steps=round(a.T/dt);stride=max(1,round(a.sample/dt))
assert steps>=1
rows=[];trace=[]
for j in range(steps+1):
    D,R,vmax=rhs(U)
    E=.5*inner(U,U);Z=inner(U,U,q);Q=inner(U,U,q*q)
    cfl=dt*vmax/(2*np.pi/N)
    ztail=inner(U,U,q*(q>=(N/4)**2))/max(Z,1e-30)
    qtail=inner(U,U,q*q*(q>=(N/4)**2))/max(Q,1e-30)
    defect=abs(inner(U,R))/max(1.,math.sqrt(inner(U,U)*inner(R,R)))
    assert np.isfinite(Z) and cfl<.8 and defect<1e-10
    trace.append(dict(t=j*dt,E=E,Z=Z,Q=Q,cfl=cfl,Ztail=ztail,Qtail=qtail,nonlinear_energy_defect=defect))
    if j%stride==0 or j==steps:
        rr=diagnostics(U,R,j*dt,Z);rows.extend(rr)
        if j%(10*stride)==0 or j==steps:
            print('sample',N,nu,a.family,j*dt,'Z',Z,'max_signed',max(x['weighted_signed'] for x in rr),flush=True)
    if j==steps:break
    B,_,_=rhs(U+.5*dt*D);C,_,_=rhs(U+.5*dt*B);H,_,_=rhs(U+dt*C)
    U=project(U+dt/6*(D+2*B+2*C+H))
def write(name,data):
    with (out/name).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
write('cut_trace.csv',rows);write('energy_trace.csv',trace)
ts=[r['t'] for r in trace]
intZ=trap(ts,[r['Z'] for r in trace]);E0=2*trace[0]['E']
summary=dict(scope='periodic Galerkin; sampled piecewise-linear occupation; no continuum R3 claim',
             N=N,dt=dt,nu=nu,family=a.family,T=ts[-1],E0=E0,intZ=intZ,
             energy_closure=abs(trace[-1]['E']-trace[0]['E']+nu*intZ)/max(trace[0]['E'],1e-30),
             max_cfl=max(r['cfl'] for r in trace),max_Ztail=max(r['Ztail'] for r in trace),
             max_Qtail=max(r['Qtail'] for r in trace),cuts={})
summary['resolution_warning']=summary['max_Qtail']>.02
for c in cuts:
    rr=[r for r in rows if r['K']==c];tt=[r['t'] for r in rr]
    result={k:occupation(tt,[r[field] for r in rr]) for k,field in [('upper','upper_gap'),('grid','grid_gap'),('signed','signed_gap')]}
    for k in ('upper','grid','signed'):result[k]['parabolic_duration']=nu*c*c*result[k]['duration']
    result.update(integrated_weighted_upper=trap(tt,[r['weighted_upper'] for r in rr]),
                  integrated_weighted_signed=trap(tt,[r['weighted_signed'] for r in rr]),
                  integrated_abs_flux=trap(tt,[abs(r['Pi']) for r in rr]),
                  max_abs_flux=max(abs(r['Pi']) for r in rr),
                  max_upper_ratio=max(r['m_upper']/r['threshold'] for r in rr))
    summary['cuts'][str(c)]=result
summary['critical_signed_sum']=sum(r['integrated_weighted_signed'] for r in summary['cuts'].values())
summary['critical_upper_sum']=sum(r['integrated_weighted_upper'] for r in summary['cuts'].values())
(out/'summary.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary),flush=True)
assert summary['energy_closure']<.005
if a.family=='shear':assert max(r['max_abs_flux'] for r in summary['cuts'].values())<1e-9
