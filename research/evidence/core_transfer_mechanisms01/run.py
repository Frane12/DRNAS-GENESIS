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
    rows=[]
    for c in cuts:
        m=cutmask[c]
        H=float(np.sum(e,where=m))/2
        D=float(np.sum(q*e,where=m))
        Pi=float(np.sum(f,where=m))
        A=Pi-.5*nu*D
        Ua=U*(q<=c*c/4);Ub=U*((q>c*c/4)&(~m))
        a0=ir(Ua);b0=ir(Ub);h=ir(U*m)
        terms=np.zeros((5,N,N,N));g2=np.zeros((N,N,N))
        for j in range(3):
            da=ir(1j*K[j]*Ua);db=ir(1j*K[j]*Ub)
            ha=np.sum(h*da,axis=0);hb=np.sum(h*db,axis=0)
            terms[0]-=a0[j]*hb
            terms[1]-=b0[j]*ha
            terms[2]-=b0[j]*hb
            terms[3]-=h[j]*ha
            terms[4]-=h[j]*hb
            g2+=np.sum((da+db)**2,axis=0)
            del da,db,ha,hb
        del Ua,Ub,a0,b0
        env=V*float(np.mean(np.sqrt(g2)*np.sum(h*h,axis=0)))
        del h,g2
        signed=[V*float(np.mean(x)) for x in terms]
        positive=[V*float(np.mean(np.maximum(x,0))) for x in terms]
        negative=[V*float(np.mean(np.maximum(-x,0))) for x in terms]
        F=terms[0]+terms[1]+terms[2];G=terms[3]+terms[4]
        feed_abs=V*float(np.mean(abs(F)));strain_abs=V*float(np.mean(abs(G)))
        feed=float(sum(signed[:3]));strain=float(sum(signed[3:]))
        pos=float(sum(positive));neg=float(sum(negative))
        del terms,F,G
        mp=float(np.sum(np.maximum(f,0),where=m))
        mn=float(np.sum(np.maximum(-f,0),where=m))
        defect=max(abs(sum(signed)-Pi),abs(pos-neg-Pi),abs(mp-mn-Pi))/max(1.,abs(Pi),pos+neg)
        assert defect<1e-8,(c,t,defect,Pi,signed)
        assert abs(strain)<=strain_abs+1e-8*max(1.,strain_abs)
        assert strain_abs<=env+1e-8*max(1.,env)
        rows.append(dict(t=t,K=c,H=H,D=D,Pi=Pi,A=A,P=c*max(0.,A),
            feed=feed,strain=strain,feed_abs=feed_abs,strain_abs=strain_abs,strain_envelope=env,
            gross_positive=pos,gross_negative=neg,mode_positive=mp,mode_negative=mn,
            viscous=nu*D,half_viscous=.5*nu*D,
            critical_without_cancellation=c*max(0.,pos-.5*nu*D),
            critical_without_viscosity=c*max(0.,Pi),
            critical_gross=c*pos,closure=defect,
            **{name+'_signed':v for name,v in zip(names,signed)},
            **{name+'_positive':v for name,v in zip(names,positive)},
            **{name+'_negative':v for name,v in zip(names,negative)}))
    return rows
def trap(ts,ys):
    return float(sum((b-a)*(x+y)/2 for a,b,x,y in zip(ts,ts[1:],ys,ys[1:])))
steps=round(a.T/dt);stride=max(1,round(a.sample/dt))
assert steps>=1
rows=[];trace=[]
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
    if sample:
        assert abs(f.sum())<=1e-9*max(1.,np.sum(abs(f)))
        rr=diagnostics(e,f,j*dt,U);rows.extend(rr)
        if a.family=='shear':
            assert max(abs(r['Pi']) for r in rr)<1e-9*V
        if a.family=='triad' and j==0:
            d={r['K']:r for r in rr}
            assert abs(d[2]['Pi'])<1e-9*V and d[2]['P']==0
            assert abs(d[4]['Pi']-.75*V)<1e-9*V and d[4]['P']>0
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
for c in cuts:
    rr=[r for r in rows if r['K']==c]
    def integ(key):return trap(tt,[r[key] for r in rr])
    gp=integ('gross_positive');gn=integ('gross_negative');vis=integ('half_viscous')
    sa=integ('strain_abs');se=integ('strain_envelope')
    mp=integ('mode_positive');mn=integ('mode_negative')
    summary['cuts'][str(c)]={'I':trap(tt,P[c]),
        'feed_signed':integ('feed'),'strain_signed':integ('strain'),
        'gross_positive':gp,'gross_negative':gn,'half_viscous':vis,
        'spatial_reverse_fraction':gn/gp if gp>1e-20 else None,
        'viscous_fraction_of_gross':vis/gp if gp>1e-20 else None,
        'receiving_mode_reverse_fraction':mn/mp if mp>1e-20 else None,
        'strain_coherence':abs(integ('strain'))/se if se>1e-20 else None,
        'strain_spatial_coherence':sa/se if se>1e-20 else None,
        'critical_without_cancellation':integ('critical_without_cancellation'),
        'critical_without_viscosity':integ('critical_without_viscosity'),
        'critical_gross':integ('critical_gross'),
        'max_closure':max(r['closure'] for r in rr),
        'terms':{name:{kind:integ(name+'_'+kind) for kind in ('signed','positive','negative')} for name in names}}

for c,d in zip(cuts,cuts[1:]):
    i,j=summary['cuts'][str(c)]['I'],summary['cuts'][str(d)]['I']
    defects=[max(0.,y-.75*x) for x,y in zip(P[c],P[d])]
    summary['ratios'][str(c)+'_'+str(d)]=dict(ratio=j/i if i>0 else None,
        integrated_defect=max(0.,j-.75*i),pointwise_defect=trap(tt,defects),
        sampled_exceedances=sum(x>1e-8 for x in defects),max_sampled_defect=max(defects))
summary['critical_sum']=sum(v['I'] for v in summary['cuts'].values())
(out/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary),flush=True)
assert summary['energy_closure']<.005
assert max(x['max_closure'] for x in summary['cuts'].values())<1e-8
