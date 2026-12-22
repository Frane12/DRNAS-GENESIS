"""COUPLED05 archive replay; causal support of an exact identity, not an intervention."""
import argparse,csv,json
from pathlib import Path
from fractions import Fraction as F
import math,sys

def read(path):
    with path.open() as f:return [{k:float(v) for k,v in row.items() if v not in (None,'')} for row in csv.DictReader(f)]

def integ(t,v):
    out=[0.]
    for a,b,x,y in zip(t,t[1:],v,v[1:]):
        if not b>a:raise ValueError('energy clock must increase')
        out.append(out[-1]+(b-a)*(x+y)/2)
    return out

def fold(t,z,S,T,Y,L0,X0):
    # All fields here already use the normalized energy-clock conventions.
    one=integ(t,[1/x for x in z])
    s=integ(t,[x*x*v for x,v in zip(z,S)])
    tp=integ(t,[x**3*max(v,0.) for x,v in zip(z,T)])
    tn=integ(t,[x**3*min(v,0.) for x,v in zip(z,T)])
    h=integ(t,[x**3*v for x,v in zip(z,Y)])
    inp=integ(t,[a/x for a,x in zip(tp,z)])
    inn=integ(t,[a/x for a,x in zip(tn,z)])
    inh=integ(t,[a/x for a,x in zip(h,z)])
    rows=[]
    for i,x in enumerate(z):
        xi=(z[0]**3*X0+tp[i]+tn[i]-2*h[i])/x**3
        ls=(z[0]**2*L0+s[i])/x**2
        l0=-2*z[0]**3*X0*one[i]/x**2
        lp=-2*inp[i]/x**2;ln=-2*inn[i]/x**2;lh=4*inh[i]/x**2
        rows.append(dict(X_replay=xi,L_direct=ls,L_initial_X_effect=l0,L_delayed_T_pos=lp,L_delayed_T_neg=ln,L_indirect_Y=lh,L_replay=ls+l0+lp+ln+lh))
    assert all(r['L_delayed_T_pos']<=0 and r['L_delayed_T_neg']>=0 and r['L_indirect_Y']>=0 for r in rows)
    return rows

def selftest():
    v=fold([0.,.5,1.],[2.]*3,[0.]*3,[1.]*3,[0.]*3,3.,0.)
    assert v[-1]['X_replay']==1 and abs(v[-1]['L_replay']-2)<1e-14
    w=fold([0.,.5,1.],[2.]*3,[0.]*3,[-1.]*3,[1.]*3,3.,0.)
    assert w[-1]['L_delayed_T_neg']>0 and w[-1]['L_indirect_Y']>0
    print('CAUSAL06 kernel selftest OK')

def exact(catalog,out):
    sys.path.insert(0,str(Path(__file__).parent/'engine'))
    import exact as X
    rows=[]
    old=json.loads(catalog.read_text())['rows']
    for i,r in enumerate(old):
        if r['kind']!='FULL_NS_INITIAL_JET' or F(r['H'])<0 or F(r['residuals']['4,4'])<=0:continue
        d,amp,nu=map(F,(r['d'],r['amplitude'],r['nu']))
        u={k:X.scale(amp,v) for k,v in X.family(d).items()}
        n=X.bilinear(u,u);ell=X.lap(u)
        rhs=X.add(n,{k:X.scale(nu,v) for k,v in ell.items()})
        acc=X.add(X.bilinear(rhs,u),X.bilinear(u,rhs),{k:X.scale(nu,v) for k,v in X.lap(rhs).items()})
        z=X.ip(u,u)/2; H=X.ip(u,rhs); q=H/z**2
        L=nu*X.ip(u,u,2)/z**2
        G=(X.ip(rhs,rhs)+X.ip(u,acc))/z**3
        S=2*nu*X.ip(u,n,2)/z**3; Xn=nu**2*X.ip(u,u,3)/z**3
        U=G+S-2*Xn
        Ltau=S-2*Xn-2*q*L
        assert H==F(r['H']) and Ltau==F(r['Ltau'])
        qright=G-2*q*q if q>0 else max(G,0)
        exact_rate=max(q,0)**2+(qright+Ltau)/2
        predicted=(U-2*q*L)/2 if q>0 or (q==0 and G>0) else Ltau/2
        assert exact_rate==predicted
        rows.append(dict(index=i,Q=str(q),U=str(U),S=str(S),X=str(Xn),F=str((max(q,0)+L)/2),rate=str(exact_rate),positive=exact_rate>0))
    assert len(rows)==13
    # Unit-vorticity scaling ledger for fixed ν on R³, not periodic solutions.
    scales=[]
    for b in (F(6,5),F(2),F(4)):
        for i in range(12):
            lam=b**i
            assert lam**3/lam==lam**2
            scales.append(dict(lam=str(lam),clock=str(1/lam),F=str(lam),physical_rate=str(lam**3),clock_rate=str(lam**2)))
    (out/'causal-exact.json').write_text(json.dumps(dict(scope='FINITE_PERIODIC_INITIAL_JETS_AND_R3_SCALING_ONLY',rows=rows,scales=scales),indent=2)+'\n')
    print('CAUSAL06 exact adverse',sum(r['positive'] for r in rows),'of',len(rows),'positive')

def replay(previous,moment,out):
    a=read(previous/'coupled.csv'); h=read(moment/'moments.csv')
    prior=json.loads((previous/'coupled-summary.json').read_text())
    assert len(a)==len(h) and len(a)>1
    for x,y in zip(a,h):
        assert abs(x['tau']-y['tau'])<1e-10
    q=[r['Q'] for r in a]; t=[r['tau'] for r in a];z=[r['Z'] for r in h]
    S=[r['transfer_S'] for r in a];T=[r['transfer_T'] for r in a];Y=[r['Y'] for r in a]
    k=fold(t,z,S,T,Y,a[0]['L'],a[0]['X'])
    closure=[]
    for r,f in zip(a,k):
        Q=r['Q'];L=r['L'];X=r['X'];G=r['G'];U=G+r['transfer_S']-2*X
        Fs=(max(Q,0)+L)/2
        # A.e. formula, at exact zero keep right derivative.
        branch=Q>0 or (Q==0 and G>0)
        rate=(U-2*Q*L)/2 if branch else (r['transfer_S']-2*X-2*Q*L)/2
        closure.append(dict(t=r['t'],tau=r['tau'],Q=Q,F=Fs,Jplus_F_tau=rate,U=U,
                      L_error=f['L_replay']-L,X_error=f['X_replay']-X,**f))
    with (out/'causal.csv').open('w',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=list(closure[0]));w.writeheader();w.writerows(closure)
    def ratio(ledger,num,den):
        return -ledger[num]/ledger[den] if ledger[den]>0 else None
    r={}
    for name in ('whole','active','inactive'):
        b=prior['whole'][name]
        r[name]=dict(C_visc_fraction=ratio(b,'C_visc','covariance'),X_visc_fraction=ratio(b,'loss_2Y','transfer_T'),
            C_covariance=b['covariance'],C_visc=b['C_visc'],C_norm=b['C_norm'],C_total=b['Ctau'],
            X_transfer=b['transfer_T'],X_loss=b['loss_2Y'],X_norm=b['X_norm'],X_total=b['Xtau'])
    report=dict(scope='ARCHIVE_T3_NO_NEW_DNS',compensation=r,
        max_L_error=max(abs(r['L_error']) for r in closure),max_X_error=max(abs(r['X_error']) for r in closure),
        max_sampled_rate=max(r['Jplus_F_tau'] for r in closure),terminal=closure[-1],
        original_quality=prior.get('prior'),warning='Fixed-trajectory Duhamel decomposition; no intervention. Quadrature residual not an interval or spatial error bound.')
    (out/'causal-summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print('CAUSAL06',json.dumps({k:v for k,v in report.items() if k!='original_quality'},allow_nan=False))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path);p.add_argument('--catalog',type=Path);p.add_argument('--previous',type=Path);p.add_argument('--moment',type=Path);p.add_argument('--selftest',action='store_true')
    a=p.parse_args()
    if a.selftest:selftest()
    else:
        a.out.mkdir(parents=True,exist_ok=False)
        if a.catalog:exact(a.catalog,a.out)
        else:replay(a.previous,a.moment,a.out)
