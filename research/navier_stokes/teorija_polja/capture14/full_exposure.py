"""CAPTURE14: fresh unforced periodic 3D NS Fourier-Galerkin integrations.
Every-step scalar geometric exposure, sparse independent padded operator audits.
No finite simulation is a continuum proof. The 5% cutoff is only a screen.
"""
import argparse,csv,importlib.util,json,math
from pathlib import Path
import numpy as np

def load_audit():
    p=Path(__file__).resolve().parents[1]/'capture10'/'audit.py'
    s=importlib.util.spec_from_file_location('capture10',p)
    m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
base=load_audit()

def interpolate(a,b,f):
    keys=('t','tau','E','Z','P','D','tail_Z','tail_D')
    x={k:a[k]+f*(b[k]-a[k]) for k in keys}
    x['Z']=math.exp(math.log(a['Z'])+f*math.log(b['Z']/a['Z']))
    return x

def rates(x,nu):
    z,p,d=x['Z'],x['P'],x['D']
    H=(p-d)/(2*z*z)
    K=max(p,0.)**4*nu**3/(8*z*z*d**3)
    rho=d/p if p>0 else None
    return H,K,rho

def integrate(a,b,nu,ledger):
    dtau=b['tau']-a['tau'];dt=b['t']-a['t']
    assert dtau>=-1e-10
    Ha,_,_=rates(a,nu);Hb,_,_=rates(b,nu)
    ledger['H_signed']+=dtau*(Ha+Hb)/2
    ledger['clock_quad']+=dt*(a['Z']+b['Z'])/2
    # Positive-growth pieces clipped at the zero of P-D (linear primitives).
    f0=a['P']-a['D'];f1=b['P']-b['D']
    if f0<=0 and f1<=0:return
    p,q=a,b
    if f0<0:p=interpolate(a,b,-f0/(f1-f0))
    if f1<0:q=interpolate(a,b,f0/(f0-f1))
    h0,k0,r0=rates(p,nu);h1,k1,r1=rates(q,nu)
    d=q['tau']-p['tau']
    ledger['dose']+=d*(k0+k1)/2
    ledger['H_positive']+=d*(max(h0,0.)+max(h1,0.))/2
    ledger['active_clock']+=d
    ledger['weighted_dose']+=d*(k0*max(r0**3*(1-r0),0.)+k1*max(r1**3*(1-r1),0.))/2

def empty():return dict(H_signed=0.,H_positive=0.,dose=0.,weighted_dose=0.,active_clock=0.,clock_quad=0.)

def summarize(rows,audits,nu,r):
    start=rows[0];target=start['Z']*r;records=[];ledger=empty()
    for a,b in zip(rows,rows[1:]):
        p=a
        if b['Z']>a['Z']:
            while a['Z']<target<=b['Z']:
                f=math.log(target/a['Z'])/math.log(b['Z']/a['Z'])
                q=interpolate(a,b,f);q['Z']=target
                integrate(p,q,nu,ledger)
                floor=32*nu**3*math.log(r)/27
                aa=[x for x in audits if start['t']<=x['t']<=q['t']]
                rr=[x for x in rows if start['t']<=x['t']<=q['t']]
                # Sparse defect is a pointwise screening statistic, not a certified interval integral.
                e=dict(index=len(records),Z_start=start['Z'],Z_end=target,t_start=start['t'],t_end=q['t'],
                    clock=q['tau']-start['tau'],energy_loss=start['E']-q['E'],**ledger,
                    geometric_floor=floor,dose_over_floor=ledger['dose']/floor,
                    log_error=abs(ledger['H_signed']-.5*math.log(r)),
                    clock_error=abs(ledger['clock_quad']-(q['tau']-start['tau'])),
                    weighted_error=abs(ledger['H_positive']-4*ledger['weighted_dose']/nu**3),
                    tail_Z_max=max([p['tail_Z'],q['tail_Z']]+[x['tail_Z'] for x in rr]),
                    tail_D_max=max([p['tail_D'],q['tail_D']]+[x['tail_D'] for x in rr]),
                    audit_count=len(aa),audit_defect_max=max([x['defect_fraction'] for x in aa if x['defect_fraction'] is not None],default=None))
                e['screen_pass']=bool(aa and e['audit_defect_max'] is not None and e['audit_defect_max']<=.05 and e['tail_D_max']<=.01)
                records.append(e);start=q;target*=r;ledger=empty();p=q
        integrate(p,b,nu,ledger)
    return dict(factor=r,count=len(records),records=records,incomplete_next=ledger)

def run(n,nu,case,dt,T,audit_every,seed,out):
    k,q,safe=base.grid(n);keep=np.max(abs(k),axis=0)<n/3
    edge=np.max(abs(k),axis=0)>=.8*(math.ceil(n/3)-1)
    def proj(a):return base.project(a,k,safe)*keep
    def nl(a):return proj(base.fft(base.cross(base.inv(a),base.inv(base.curl(a,k)))))
    def rhs(a):return nl(a)-nu*q*a
    x,y,z=np.meshgrid(*[2*np.pi*np.arange(n)/n]*3,indexing='ij')
    if case=='tg': v=np.array([np.sin(x)*np.cos(y)*np.cos(z),-np.cos(x)*np.sin(y)*np.cos(z),0*z])
    elif case=='beltrami': v=np.array([np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)])
    elif case=='recovery':
        assert 2<=seed<n/3
        v=np.array([np.sin(y),0*y,np.sin(x)-np.cos(x)*np.sin(y)+seed**(-2.5)*np.sin(seed*y)])
    elif case=='mixed':v=np.array([np.sin(z)+np.cos(y)+.8*np.sin(3*y)*np.cos(2*z),np.sin(x)+np.cos(z)+.8*np.sin(3*z)*np.cos(2*x),np.sin(y)+np.cos(x)+.8*np.sin(3*x)*np.cos(2*y)])
    else:
        rng=np.random.default_rng(seed);v=np.zeros((3,n,n,n))
        for _ in range(32):
            m=rng.integers(-3,4,3);phase=rng.uniform(0,2*np.pi);amp=rng.normal(size=3)
            if np.any(m):v+=amp[:,None,None,None]*np.cos(m[0]*x+m[1]*y+m[2]*z+phase)
    a=proj(base.fft(v));a[:,0,0,0]=0
    if case!='recovery':a/=np.sqrt(np.sum(abs(a)**2))
    E0=base.inner(a,a)/2;steps=round(T/dt);dt=T/steps
    stride=max(1,round(audit_every/dt));audit=base.Audit(n)
    rows=[];audits=[];ledger=empty()
    for i in range(steps+1):
        N=nl(a);R=N-nu*q*a;wh=base.curl(a,k)
        w2=(abs(wh)**2).sum(0)
        E=base.inner(a,a)/2;Z=float(w2.sum()/2);D=nu*float((q*w2).sum())
        P=base.inner(wh,base.curl(N,k))
        row=dict(t=i*dt,tau=(E0-E)/(2*nu),E=E,Z=Z,P=P,D=D,
            tail_Z=float(w2[edge].sum()/(2*Z)),tail_D=float(nu*(q*w2)[edge].sum()/D),
            E_error=abs(base.inner(a,R)+2*nu*Z))
        H,K,rho=rates(row,nu);row.update(H=H,K=K,rho=rho)
        assert np.isfinite([E,Z,D,P,H,K]).all() and Z>0 and D>0
        assert H<=27*K/(64*nu**3)+1e-9 and row['E_error']<1e-8
        if i%stride==0 or i==steps:
            d=audit.eval(a,R,N,nu)
            d.update(t=i*dt,Z=Z,P_independent_error=abs(d['P']-P),
                     defect_fraction=abs(d['omitted_Pdot'])/d['stretch'] if d['stretch']>1e-14 else None)
            assert d['P_independent_error']<1e-8*(1+abs(P))
            assert d['continuum_identity_error']<1e-8*(1+abs(d['Pdot_full']))
            assert d['projection_ledger_error']<1e-8*(1+abs(d['Pdot_full']))
            assert d['retained_rhs_error']<1e-8
            audits.append(d)
        if rows:integrate(rows[-1],row,nu,ledger)
        rows.append(row)
        if i<steps:
            b=rhs(a+dt*R/2);c=rhs(a+dt*b/2);d=rhs(a+dt*c);a=proj(a+dt*(R+2*b+2*c+d)/6)
    Z0=rows[0]['Z']
    result=dict(capture_version=14,case=case,n=n,nu=nu,seed=seed,dt=dt,T=T,E0=E0,Z0=Z0,
        Zmax=max(x['Z'] for x in rows),sample_count=len(rows),audit_count=len(audits),exposure=ledger,
        dose_normalized=ledger['dose']/nu**3,tau_end=rows[-1]['tau'],tau_budget=E0/(2*nu),
        signed_log_error=abs(ledger['H_signed']-.5*math.log(rows[-1]['Z']/Z0)),
        clock_error=abs(ledger['clock_quad']-rows[-1]['tau']),
        weighted_error=abs(ledger['H_positive']-4*ledger['weighted_dose']/nu**3),
        max_P_independent_error=max(d['P_independent_error'] for d in audits),
        max_audit_defect=max([d['defect_fraction'] for d in audits if d['defect_fraction'] is not None],default=None),
        max_tail_Z=max(x['tail_Z'] for x in rows),max_tail_D=max(x['tail_D'] for x in rows),
        status='RESEARCH_ONLY',series={name:summarize(rows,audits,nu,r) for name,r in [('doubling',2.),('sqrt2',math.sqrt(2.))]})
    assert result['tau_end']<=result['tau_budget']+1e-9
    if case=='beltrami':
        result['analytic_Z_error']=max(abs(x['Z']/Z0-math.exp(-2*nu*x['t'])) for x in rows)
        assert result['analytic_Z_error']<1e-8 and ledger['dose']==0.
    out.mkdir(parents=True,exist_ok=True)
    for name,data in [('history',rows),('audit',audits)]:
        with (out/(name+'.csv')).open('w') as f:
            w=csv.DictWriter(f,fieldnames=data[0].keys());w.writeheader();w.writerows(data)
    (out/'summary.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    print(json.dumps(result,allow_nan=False),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=32);p.add_argument('--nu',type=float,default=.005)
    p.add_argument('--case',choices=['tg','mixed','random','beltrami','recovery'],default='tg')
    p.add_argument('--seed',type=int,default=17);p.add_argument('--dt',type=float,default=.005)
    p.add_argument('--T',type=float,default=4.);p.add_argument('--audit-every',type=float,default=.25)
    p.add_argument('--out',type=Path,default=Path('capture-out'));a=p.parse_args()
    run(a.n,a.nu,a.case,a.dt,a.T,a.audit_every,a.seed,a.out)
