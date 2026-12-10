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
    W=np.empty_like(U)
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        W[i]=1j*(K[j]*U[k]-K[k]*U[j])
    omega=np.moveaxis(ir(W),0,-1);del W
    om2=np.sum(omega**2,axis=-1)
    for c in cuts:
        m=cutmask[c]; L=U*(~m); h=ir(U*m)
        A=np.empty((N,N,N,3,3))
        for j in range(3):
            A[..., :,j]=np.moveaxis(ir(1j*K[j]*L),0,-1)
        S=(A+A.swapaxes(-1,-2))*.5
        del A,L
        hv=np.moveaxis(h,0,-1); h2=np.sum(hv*hv,axis=-1)
        direct=-V*float(np.mean(np.einsum('...i,...ij,...j->...',hv,S,hv)))
        vals,vec=np.linalg.eigh(S);del S
        w=np.einsum('...ij,...i->...j',vec,hv)**2
        ow=np.einsum('...ij,...i->...j',vec,omega)**2
        align=V*np.mean(ow,axis=(0,1,2))
        stretch=V*np.mean(vals*ow,axis=(0,1,2))
        axial=np.divide(np.sum(hv*omega,axis=-1)**2,om2,out=np.zeros_like(om2),where=om2>0)
        axial_energy=V*float(np.mean(axial))
        del vec,h,hv,ow,axial
        gs=-V*np.mean(vals*w,axis=(0,1,2))
        weights=V*np.mean(w,axis=(0,1,2))
        isotropic=-V*np.mean(vals*h2[...,None]/3,axis=(0,1,2))
        defect=abs(float(sum(gs))-direct)/max(1.,abs(direct),float(sum(abs(gs))))
        assert defect<1e-9
        assert gs[0]>=-1e-9 and gs[2]<=1e-9
        assert abs(float(sum(isotropic)))<1e-8*max(1.,float(sum(abs(isotropic))))
        Pi=float(np.sum(f,where=m));D=float(np.sum(q*e,where=m))
        rows.append(dict(t=t,K=c,H=float(np.sum(e,where=m))/2,D=D,Pi=Pi,P=c*max(0.,Pi-.5*nu*D),G=direct,closure=defect,axial_energy=axial_energy,**{'O'+str(i+1):float(align[i]) for i in range(3)},**{'stretch'+str(i+1):float(stretch[i]) for i in range(3)},
          **{'G'+str(i+1):float(gs[i]) for i in range(3)},**{'W'+str(i+1):float(weights[i]) for i in range(3)},**{'iso'+str(i+1):float(isotropic[i]) for i in range(3)}))
    return rows
def trap(ts,ys):
    return float(sum((b-a)*(x+y)/2 for a,b,x,y in zip(ts,ts[1:],ys,ys[1:])))
steps=round(a.T/dt);stride=max(1,round(a.sample/dt))
assert steps>=1
rows=[];trace=[]
for j in range(steps+1):
    R,vmax=nonlinear(U)
    sample=j%stride==0 or j==steps
    e,f=densities(U,R)
    E=.5*float(e.sum());Z=float(np.sum(q*e));Q=float(np.sum(q*q*e))
    cfl=dt*vmax/(2*np.pi/N)
    ztail=float(np.sum(q*e,where=q>=(N/4)**2))/max(Z,1e-30)
    qtail=float(np.sum(q*q*e,where=q>=(N/4)**2))/max(Q,1e-30)
    assert np.isfinite(Z) and cfl<.8
    W=float(np.sum(q*f))
    trace.append(dict(t=j*dt,E=E,Z=Z,Q=Q,W=W,ratio=W/max(nu*Q,1e-30),cfl=cfl,Ztail=ztail,Qtail=qtail))
    if sample:
        assert abs(f.sum())<=1e-9*max(1.,np.sum(abs(f)))
        rr=diagnostics(e,f,j*dt,U)
        for row in rr: row.update(W=W,Q=Q,ratio=W/max(nu*Q,1e-30))
        rows.extend(rr)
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
    g=[integ('G'+str(i)) for i in (1,2,3)]
    w=[integ('W'+str(i)) for i in (1,2,3)]
    summary['cuts'][str(c)]={'I':trap(tt,P[c]),'G':integ('G'),'axes':g,'alignment_energy_fractions':[v/sum(w) if sum(w)>0 else None for v in w],
       'vorticity_alignment':[integ('O'+str(i))/max(1e-30,sum(integ('O'+str(j)) for j in (1,2,3))) for i in (1,2,3)],'vorticity_stretch_axes':[integ('stretch'+str(i)) for i in (1,2,3)],'axial_velocity_fraction':integ('axial_energy')/max(1e-30,sum(w)), 'isotropic_axes':[integ('iso'+str(i)) for i in (1,2,3)],'positive_G':trap(tt,[max(0.,r['G']) for r in rr]),'negative_G':trap(tt,[max(0.,-r['G']) for r in rr]),'max_closure':max(r['closure'] for r in rr)}
for c,d in zip(cuts,cuts[1:]):
    i,j=summary['cuts'][str(c)]['I'],summary['cuts'][str(d)]['I']
    defects=[max(0.,y-.75*x) for x,y in zip(P[c],P[d])]
    summary['ratios'][str(c)+'_'+str(d)]=dict(ratio=j/i if i>0 else None,
        integrated_defect=max(0.,j-.75*i),pointwise_defect=trap(tt,defects),
        sampled_exceedances=sum(x>1e-8 for x in defects),max_sampled_defect=max(defects))
events=[]
for prev,cur in zip(trace,trace[1:]):
    if (prev['ratio']>1)!=(cur['ratio']>1):
        t=cur['t'];event=dict(t=t,direction='down' if cur['ratio']<=1 else 'up',cuts={})
        for c in cuts:
            rr=[r for r in rows if r['K']==c]
            def stats(rs):
                if not rs:return None
                o=[sum(r['O'+str(i)] for r in rs) for i in (1,2,3)]
                return dict(alignment=[v/max(sum(o),1e-30) for v in o],G=sum(r['G'] for r in rs)/len(rs),Pi=sum(r['Pi'] for r in rs)/len(rs),stretch=[sum(r['stretch'+str(i)] for r in rs)/len(rs) for i in (1,2,3)])
            event['cuts'][str(c)]={'before':stats([r for r in rr if t-.15<=r['t']<t]),'after':stats([r for r in rr if t<=r['t']<=t+.15])}
        events.append(event)
summary['turnovers']=events
summary['critical_sum']=sum(v['I'] for v in summary['cuts'].values())
(out/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary),flush=True)
assert summary['energy_closure']<.005
assert max(x['max_closure'] for x in summary['cuts'].values())<1e-8
