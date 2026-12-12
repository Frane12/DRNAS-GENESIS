"""MIN12: signed shell work and viscous-memory criterion; periodic Galerkin evidence only."""
import argparse, json, math, sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'PACKET-MIN11'))
from triads import Grid,pad,optimize

def setup(n,kind,seed):
    g0=Grid(24)
    x=np.arange(24)*2*np.pi/24
    X,Y,Z=np.meshgrid(x,x,x,indexing='ij')
    if kind=='heat':
        v=g0.proj(g0.F(np.array([np.sin(Y)+np.sin(6*Y)/36,0*X,0*X])))
    elif kind=='optimized':
        v,info=max((optimize(g0,s,144,.0005,35) for s in range(4)),key=lambda x:x[1]['optimized'])
        print('OPTIMIZATION',info,flush=True)
    else:
        r=np.sqrt(g0.k2)
        v=g0.norm(g0.proj(g0.F(np.random.default_rng(seed).standard_normal((3,24,24,24))))*((r<=6)&(r>0))*np.exp(-((r-3.5)/1.8)**2),144)
    g=Grid(n)
    return g,g.proj(pad(v,g0,g))

def shell_data(g,v,N,ks,masks,tails,S,nu):
    us=np.sum(abs(v)**2,axis=0)*g.w
    ns=np.sum(abs(N)**2,axis=0)*g.w
    work=np.sum((v.conj()*N).real,axis=0)*g.w
    E=float(us.sum()/2)
    result=[]
    for K,m,tail,s in zip(ks,masks,tails,S):
        e=float(us[m].sum()/2)
        x=math.sqrt(2*e)
        f=math.sqrt(float(ns[m].sum()))
        G=float(np.sum(us[m]*g.k2[m]))
        J=float(work[m].sum())
        et=float(us[tail].sum()/2)
        cap=4*math.sqrt(E*et)*s
        jp=max(J,0.)
        den=x*cap
        q=jp/den if den>1e-28 else 0.
        assert abs(J)<=x*f+1e-9*max(1,x*f)
        assert f<=cap+1e-8*max(1,cap)
        assert q<=1+1e-8
        result.append(dict(K=K,E=e,X=x,G=G,J=J,F=f,tail_E=et,cap=cap,q=q,
                           positive_alignment=jp/(x*f) if x*f>1e-28 else 0.,
                           net=J-nu*G,feed_loss_ratio=J/(nu*G) if nu*G>1e-24 else None,
                           viscous_time=1/(nu*K*K),positive_amplitude_source=jp/x if x>1e-14 else 0.))
    return E,result

def dilation_control():
    # Three divergence-free sine modes, exact finite convolution on Z^3.
    result=[]
    for m in (1,2,4,8,16):
        U={}
        for i,k in enumerate(((0,m,0),(0,0,m),(m,0,0))):
            a=np.zeros(3,complex);a[i]=1/(2j)
            U[k]=a; U[tuple(-x for x in k)]=a.conj()
        N={}; O={}
        for p,a in U.items():
            for r,b in U.items():
                k=tuple(x+y for x,y in zip(p,r)); kk=np.array(k); kn=np.linalg.norm(kk)
                if not(m<=kn<2*m):continue
                P=b-kk*np.dot(kk,b)/(kn*kn)
                N[k]=N.get(k,np.zeros(3,complex))-1j*np.dot(kk,a)*P
                O[k]=O.get(k,0.)+kn*np.linalg.norm(a)*np.linalg.norm(b)
        F=math.sqrt(sum(np.vdot(a,a).real for a in N.values()))
        O_norm=math.sqrt(sum(a*a for a in O.values()))
        E=sum(np.vdot(a,a).real for a in U.values())/2
        result.append(dict(K=m,E=E,F=F,O=O_norm,chi=F/O_norm))
    assert result[0]['chi']>0
    assert max(abs(r['chi']-result[0]['chi']) for r in result)<1e-13
    print(json.dumps(dict(dilation_control=result)),flush=True)
    return result

def run(a):
    g,v=setup(a.n,a.kind,a.seed)
    ks=[K for K in (2,4,8,12,16,24,32) if 2*K<=a.n/3]
    assert ks
    rad=np.sqrt(g.k2)
    masks=[(rad>=K)&(rad<2*K)&g.mask for K in ks]
    tails=[rad>=K/2 for K in ks]
    S=[]
    for K in ks:
        z=np.arange(-2*K,2*K+1); r2=z[:,None,None]**2+z[None,:,None]**2+z[None,None,:]**2
        S.append(float(np.sqrt(r2[(r2>=K*K)&(r2<4*K*K)].sum())))
    nu=a.nu;t=0.;steps=0
    N=g.N(v)
    E0,prev=shell_data(g,v,N,ks,masks,tails,S,nu)
    X0=np.array([b['X'] for b in prev]); Eband0=np.array([b['E'] for b in prev])
    lam=nu*np.array(ks,dtype=float)**2
    theta=np.zeros(len(ks)); amp=np.zeros(len(ks)); ledger=np.zeros(len(ks)); maxcrit=np.zeros(len(ks))
    rows=[];a.out.mkdir(parents=True,exist_ok=True)
    control=dilation_control()
    def report(E,bands):
        row=dict(t=t,E=E,steps=steps,bands=[])
        for i,b in enumerate(bands):
            row['bands'].append(dict(b,theta=float(theta[i]),critical_memory=float(math.sqrt(ks[i])*theta[i]),
              peak_critical_memory=float(maxcrit[i]),amplitude_envelope=float(math.exp(-lam[i]*t)*X0[i]+amp[i]),
              energy_ledger_defect=float(b['E']-Eband0[i]-ledger[i])))
        rows.append(row); print(json.dumps(row),flush=True)
        (a.out/'trace.json').write_text(json.dumps(rows,indent=2))
    report(E0,prev)
    while t<a.T-1e-12:
        speed=float(np.max(np.sqrt(np.sum(g.inv(v)**2,axis=0))))
        target=min(a.T,(int((t+1e-10)/a.sample)+1)*a.sample)
        dt=min(a.dt,target-t,.25*(2*np.pi/a.n)/max(speed,1e-15),.3/max(nu*float(g.k2[g.mask].max()),1e-15))
        if dt<1e-10:raise RuntimeError('step budget exhausted')
        f1=N-nu*g.k2*v; f2=g.rhs(v+dt*f1/2,nu); f3=g.rhs(v+dt*f2/2,nu); f4=g.rhs(v+dt*f3,nu)
        v=g.proj(v+dt*(f1+2*f2+2*f3+f4)/6); t+=dt;steps+=1
        assert np.isfinite(v).all()
        N=g.N(v); E,now=shell_data(g,v,N,ks,masks,tails,S,nu)
        decay=np.exp(-lam*dt); weight=-np.expm1(-lam*dt)
        # Exponentially weighted midpoint/trapezoid approximation; NOT a certified quadrature bound.
        qavg=np.array([(p['q']+b['q'])/2 for p,b in zip(prev,now)])
        savg=np.array([(p['positive_amplitude_source']+b['positive_amplitude_source'])/2 for p,b in zip(prev,now)])
        theta=decay*theta+weight*qavg
        amp=decay*amp+weight/lam*savg
        ledger+=dt*np.array([(p['net']+b['net'])/2 for p,b in zip(prev,now)])
        maxcrit=np.maximum(maxcrit,np.sqrt(ks)*theta)
        prev=now
        if abs(t-target)<1e-10:report(E,now)
        if steps>200000:raise RuntimeError('step budget exhausted')
    (a.out/'dilation.json').write_text(json.dumps(control,indent=2))
    print(json.dumps(dict(status='COMPLETED',n=a.n,kind=a.kind,t=t,steps=steps,nu=nu)),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,required=True);p.add_argument('--kind',choices=['heat','random','optimized'],required=True)
    p.add_argument('--nu',type=float,required=True);p.add_argument('--T',type=float,required=True)
    p.add_argument('--dt',type=float,default=.00125);p.add_argument('--sample',type=float,default=.02)
    p.add_argument('--seed',type=int,default=173);p.add_argument('--out',type=Path,required=True)
    run(p.parse_args())
