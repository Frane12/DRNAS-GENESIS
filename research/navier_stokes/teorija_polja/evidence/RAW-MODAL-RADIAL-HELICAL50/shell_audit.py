"""Shell radial projection of full NS: deterministic periodic diagnostic, not PDE certificate."""
import json, sys
import numpy as np
from pathlib import Path
from modal_audit import Grid, ip, init

def evaluate(g,u,nu):
    p=Grid(2*g.n);v=g.pad(u,p);N=p.N(v);A=p.A(v)
    m=ip(v,v);E=m/2;rho=ip(v,A)/m;R=A-rho*v
    P=ip(A,N);D=nu*ip(R,R);F=P-D
    e=np.sum(abs(v)**2,axis=-1); w=np.sum((v.conj()*N).real,axis=-1)
    amp=np.divide(w,e,out=np.zeros_like(w),where=e>0)[...,None]*v
    s=p.s.ravel();mass=np.bincount(s,weights=e.ravel());transfer=np.bincount(s,weights=w.ravel(),minlength=len(mass))
    coeff=np.divide(transfer,mass,out=np.zeros_like(mass),where=mass>0)
    ns=coeff[p.s][...,None]*v
    within=amp-ns; hidden=N-amp
    birth=N*(mass[p.s]==0)[...,None];hidden_active=hidden-birth
    z=[ns,within,hidden_active,birth]
    G=p.strain_gradient(v);B2=p.A(R)-rho*R
    fp=[ip(G,h)-2*nu*ip(B2,h) for h in z+[-nu*A]]
    fprime=ip(G,N-nu*A)-2*nu*ip(B2,N-nu*A)
    cap=[ip(x,x)/(4*nu) for x in [N,amp,ns]]
    square=cap[2]-nu*ip(R-ns/(2*nu),R-ns/(2*nu))
    p_shell=float(np.dot(np.arange(len(mass))-rho,transfer))
    orth=max(abs(ip(z[i],z[j])) for i in range(len(z)) for j in range(i))
    d_power=max(abs(ip(A,h)) for h in z[1:]);d_energy=max(abs(ip(v,h)) for h in z[1:])
    defects=dict(square=abs(F-square),P=abs(P-p_shell),orth=orth,nonradial_power=d_power,nonradial_energy=d_energy,derivative=abs(sum(fp)-fprime),reconstruction=float(np.linalg.norm((sum(z)-N).ravel())),nested_norm=max(0.,cap[2]-cap[1],cap[1]-cap[0]))
    scale=max(1.,abs(F),abs(P),abs(fprime),*cap)
    assert max(defects.values())<1e-10*scale,defects
    return dict(E=E,rho=rho,P=P,F=F,Fprime=fprime,capacity=dict(total=cap[0],modal=cap[1],shell=cap[2]),ratios=dict(shell_total=cap[2]/cap[0] if cap[0] else 0.,shell_modal=cap[2]/cap[1] if cap[1] else 0.),Fprime_parts=dict(zip(['shell','within_shell','hidden_active_shell','empty_shell_birth','viscosity'],fp)),empty_shell_accel=ip(birth,birth),defects=defects)

def dense(g,seed):
    rng=np.random.default_rng(seed);a=np.zeros((g.n,g.n,g.n,3),complex)
    for ix in np.argwhere((g.s>0)&(g.s<=36)&g.mask):
        k=g.k[tuple(ix)];q=tuple(-k%g.n)
        if tuple(ix)>q:continue
        v=rng.normal(size=3)+1j*rng.normal(size=3);v-=k*np.dot(k,v)/np.dot(k,k);v*=np.exp(-np.dot(k,k)/12)
        a[tuple(ix)]=v;a[q]=v.conj()
    return a/np.sqrt(ip(a,a))

def run(n,seed,nu,dt,kind,T=.04):
    g=Grid(n);u=(dense if kind=='dense' else init)(g,seed);rows=[];steps=round(T/dt)
    for i in range(steps+1):
        if i in (0,steps//2,steps):
            r=evaluate(g,u,nu);r['t']=i*dt;rows.append(r)
        if i<steps:u=g.rk(u,nu,dt)
    return dict(n=n,seed=seed,nu=nu,dt=dt,kind=kind,T=T,rows=rows)

if __name__=='__main__':
    cases=[]
    for seed,nu,kind in [(49201,.02,'sparse'),(49202,.005,'dense'),(49203,.002,'dense')]:
        for n,dt in [(24,.005),(32,.005),(32,.0025)]:
            r=run(n,seed,nu,dt,kind);cases.append(r)
            print('CASE',seed,n,dt,[(x['t'],round(x['ratios']['shell_total'],6),round(x['ratios']['shell_modal'],6),round(x['Fprime'],6)) for x in r['rows']],flush=True)
    controls=[];g=Grid(24)
    for eps in [1,-1]:
        a=np.zeros((g.n,g.n,g.n,3),complex)
        for k,v in [((2,1,0),(-1,2,1)),((2,-1,0),(1,2,eps)),((1,0,2),(0,.25,0)),((1,0,-2),(0,.25,0))]:
            a[tuple(np.array(k)%g.n)]=np.array(v)/(2j);a[tuple(-np.array(k)%g.n)]=np.array(v)/(-2j)
        r=evaluate(g,a,.02);r['case']='PDF47 A' if eps==1 else 'PDF47 B';r['expected']=(-2039 if eps==1 else 30217)/336
        assert abs(r['Fprime']-r['expected'])<1e-9
        controls.append(r);print('CONTROL',r['case'],r['Fprime_parts'],flush=True)
    out=dict(scope='periodic Galerkin sampled diagnostics; full quadratic tangent at retained field, no native CORE or continuum certificate',cases=cases,controls=controls)
    Path(sys.argv[1] if len(sys.argv)>1 else 'results.json').write_text(json.dumps(out,indent=2,allow_nan=False))
