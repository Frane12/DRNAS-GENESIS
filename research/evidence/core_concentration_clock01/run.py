"""DRNAS CORE research: periodic concentration clock; not a continuum proof."""
import argparse, csv, json, math, os, sys
from pathlib import Path
import numpy as np
from scipy import fft
p=argparse.ArgumentParser()
p.add_argument('--n',type=int,required=True)
p.add_argument('--dt',type=float,required=True)
p.add_argument('--nu',type=float,required=True)
p.add_argument('--T',type=float,default=1.2)
p.add_argument('--sample',type=float,default=.01)
p.add_argument('--out',required=True)
a=p.parse_args()
N,dt,nu=a.n,a.dt,a.nu
out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
axes=(-3,-2,-1)
def ks(n):
    k=fft.fftfreq(n,1/n)
    return k[:,None,None],k[None,:,None],fft.rfftfreq(n,1/n)[None,None,:]
K=ks(N);q=sum(k*k for k in K);safe=np.where(q>0,q,1)
mask=(abs(K[0])<N/3)&(abs(K[1])<N/3)&(abs(K[2])<N/3)
weight=np.ones(N//2+1);weight[1:-1]=2
V=(2*np.pi)**3
def ft(a):return fft.rfftn(a,axes=axes,workers=2)
def ir(a,n=N):return fft.irfftn(a,s=(n,n,n),axes=axes,workers=2)
def project(U):
    d=sum(K[i]*U[i] for i in range(3))/safe
    for i in range(3):U[i]-=K[i]*d
    U*=mask
    return U
def curl(U):
    return [1j*(K[(i+1)%3]*U[(i+2)%3]-K[(i+2)%3]*U[(i+1)%3]) for i in range(3)]
def inner(U,W,k2=1):
    return V*sum(float(np.sum(np.real(np.conj(U[i])*W[i])*k2*weight,dtype=np.float64)) for i in range(3))/N**6
def rhs(U):
    u=ir(U);w=np.array([ir(x) for x in curl(U)])
    vmax=sum(float(np.max(abs(x))) for x in u)
    R=np.array([ft(u[(i+1)%3]*w[(i+2)%3]-u[(i+2)%3]*w[(i+1)%3]) for i in range(3)])
    return project(R)-nu*q*U,vmax
# Exact same initial reference family and rotational RK4 kernel as FULL-MECHANISM03.
x=2*np.pi*np.arange(N)/N
u=np.empty((3,N,N,N))
u[0]=-1.2*np.sin(x)[None,None,:]
u[1]=-4*np.sin(x)[:,None,None]
u[2]=-4*np.sin(x)[None,:,None]-4*np.sin(x[:,None]+x[None,:])[:,:,None]
U=project(ft(u));del u
# Padded physical grid for cubic terms. Eigenvalue masks are not bandlimited.
n=3*N//2
def phys(a):
    off=(n-N)//2
    b=np.zeros((n,n,n//2+1),complex)
    b[off:off+N,off:off+N,:N//2+1]=np.fft.fftshift(a,axes=(0,1))
    b=np.fft.ifftshift(b,axes=(0,1));b*=(n/N)**3
    return ir(b,n)
def diagnostics(U,R,W,Z,Q,F,t,sigma):
    S=np.empty((n,n,n,3,3));d2=np.zeros((n,n,n))
    for i in range(3):
        for j in range(i,3):
            s=.5j*(K[j]*U[i]+K[i]*U[j])
            S[...,i,j]=S[...,j,i]=phys(s)
            for k in range(3):
                d2+=(2 if i==j else 4)*phys(1j*K[k]*s)**2
    ev=np.linalg.eigvalsh(S)
    c=np.maximum(ev[...,1],0)
    production=-4/3*np.sum(ev**3,axis=-1)
    strain2=np.sum(S*S,axis=(-2,-1))
    assert np.max(6*c*c-strain2)<1e-8*max(1.,np.max(strain2))
    P=float(V*np.mean(production));qsp=float(V*np.mean(d2));zsp=float(V*np.mean(strain2))
    record=dict(t=t,E=.5*inner(U,U),Z=Z,R=R,y=math.log(R/Z0),W=W,F=F,Q=Q,P=P,
                sigma=sigma,P_defect=abs(P-(F+nu*Q))/max(1,abs(P),abs(F+nu*Q)),
                Q_defect=abs(qsp-Q)/max(1,Q),Z_defect=abs(zsp-Z)/max(1,Z),
                cmax=float(c.max()),active=int(F>0 and Z>=R*(1-1e-12)))
    # A0 specified as a dimensionless coefficient on volume-averaged W.
    for alpha in (.01,.025,.05,.1):
        a0=alpha/V;cut=a0*W;hot=c>cut
        M=float(V*np.mean(c*c*hot))
        s=np.clip(c/cut-1,0,1);chi=s*s*(3-2*s)
        B=float(V*np.mean(chi*(production-nu*d2)))
        label=str(alpha)
        record.update({f'M_{label}':M,f'K2_{label}':M*M/W,f'volume_{label}':float(V*np.mean(hot)),
            f'Zhot_fraction_{label}':float(V*np.mean(strain2*hot)/Z),
            f'B_{label}':B,f'Bnorm_{label}':B/W,
            f'partition_defect_{label}':max(0.,F-B-4*a0*W*Z)/max(1,abs(F),abs(B),4*a0*W*Z)})
    return record
Z0=.5*inner(U,U,q);R=Z0;sigma=0;prevZ=Z0
rows=[];trace=[];steps=round(a.T/dt);stride=max(1,round(a.sample/dt))
for j in range(steps+1):
    D,vmax=rhs(U)
    E=.5*inner(U,U);Z=.5*inner(U,U,q);Q=inner(U,U,q*q);F=inner(U,D,q)
    if j:sigma+=.5*dt*(Z+prevZ)
    prevZ=Z;R=max(R,Z);W=R*(1+math.log(R/Z0))
    cfl=dt*vmax/(2*np.pi/N)
    tail=inner(U,U,q>=((N/4)**2))/(2*E)
    trace.append(dict(t=j*dt,E=E,Z=Z,Q=Q,F=F,R=R,sigma=sigma,cfl=cfl,tail=tail))
    assert np.isfinite(F) and cfl<.8
    if j%stride==0 or j==steps:
        row=diagnostics(U,R,W,Z,Q,F,j*dt,sigma);rows.append(row)
        if j%(10*stride)==0:print("sample",N,nu,j*dt,"F",F,"K2",row['K2_0.05'],flush=True)
    if j==steps:break
    B,_=rhs(U+.5*dt*D);C,_=rhs(U+.5*dt*B);H,_=rhs(U+dt*C)
    U=project(U+dt/6*(D+2*B+2*C+H))
def write(name,data):
    with (out/name).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
write('clock.csv',rows);write('trace.csv',trace)
def integral(v,x):
    return float(sum(.5*(b+c)*(s-r) for b,c,r,s in zip(v,v[1:],x,x[1:])))
T=[r['t'] for r in rows];Sg=[r['sigma'] for r in rows]
peak=next((x['t']+dt*x['F']/(x['F']-y['F']) for x,y in zip(trace,trace[1:]) if x['F']>0>=y['F']),None)
summary=dict(scope='periodic T3 physical integrals; not R3 proof',N=N,dt=dt,nu=nu,peak=peak,
    Rratio=R/Z0,sigma=sigma,energy_closure=abs(trace[-1]['E']-trace[0]['E']+2*nu*sigma)/trace[0]['E'],
    max_tail=max(x['tail'] for x in trace),max_cfl=max(x['cfl'] for x in trace),
    max_P_defect=max(x['P_defect'] for x in rows),max_Q_defect=max(x['Q_defect'] for x in rows),
    max_Z_defect=max(x['Z_defect'] for x in rows),results={})
for alpha in (.01,.025,.05,.1):
    k=str(alpha);v=[r['K2_'+k] for r in rows]
    integr=integral(v,Sg);bv=[r['Bnorm_'+k] for r in rows]
    summary['results'][k]=dict(J=integr,J_active_sampled=integral([z*r['active'] for z,r in zip(v,rows)],Sg),
        B_signed=integral(bv,T),B_positive=integral([max(0,z) for z in bv],T),
        max_K2=max(v),max_hot_fraction=max(r['Zhot_fraction_'+k] for r in rows),
        max_partition_defect=max(r['partition_defect_'+k] for r in rows),
        post_peak_rising_mass_pairs=sum(x['F']<0 and y['F']<0 and y['M_'+k]>x['M_'+k]+1e-10 for x,y in zip(rows,rows[1:])))
summary['signed_global_identity_error']=abs(integral([r['F']/(r['R']*(1+math.log(r['R']/Z0))) for r in trace],[r['t'] for r in trace])-(math.log(1+math.log(R/Z0))+(Z/R-1)/(1+math.log(R/Z0))))
(out/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary),flush=True)
assert summary['max_P_defect']<.01 and summary['max_Q_defect']<.001 and summary['max_Z_defect']<.001
assert summary['energy_closure']<.005
