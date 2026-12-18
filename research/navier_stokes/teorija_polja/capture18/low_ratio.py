"""CAPTURE18: low-ratio cumulative recovery, exact initial counterexamples.
Fresh integrations in a full-NS invariant class, and full-operator replay of CAPTURE12.
"""
import argparse,csv,json,math,importlib.util
from fractions import Fraction as F
from pathlib import Path
import numpy as np
def load(name,path):
    spec=importlib.util.spec_from_file_location(name,Path(__file__).resolve().parents[1]/path)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
ex=load('capture16','capture16/drift.py')
res=load('capture17','capture17/residence.py')
def exact(rho,nu=F(1,16)):
    l=8*nu/rho;U=ex.scale(ex.sin((0,1)),l)
    w=ex.scale(ex.add(ex.sin((1,0)),ex.scale(ex.mul(ex.cos((1,0)),ex.sin((0,1))),-1)),l)
    p=-ex.prod(ex.deriv(U,1),ex.deriv(w,0),ex.deriv(w,1))
    d=nu*(ex.prod(ex.lap(U),ex.lap(U))+ex.prod(ex.lap(w),ex.lap(w)))
    Ut=ex.scale(ex.lap(U),nu);wt=ex.add(ex.scale(ex.mul(U,ex.deriv(w,0)),-1),ex.scale(ex.lap(w),nu))
    pd=-(ex.prod(ex.deriv(Ut,1),ex.deriv(w,0),ex.deriv(w,1))+ex.prod(ex.deriv(U,1),ex.deriv(wt,0),ex.deriv(w,1))+ex.prod(ex.deriv(U,1),ex.deriv(w,0),ex.deriv(wt,1)))
    dd=2*nu*(ex.prod(ex.lap(U),ex.lap(Ut))+ex.prod(ex.lap(w),ex.lap(wt)))
    drift=(dd-rho*pd)/p
    assert d/p==rho and drift==-4*nu*(1-rho/4) and dd>0 and pd>0 and drift<0
    return dict(rho=str(rho),lambda_=str(l),nu=str(nu),P=str(p),D=str(d),Pdot=str(pd),Ddot=str(dd),rho_dot=str(drift))
def fresh(rho,n,dt,T):
    nu=1/16;lam=8*nu/rho
    y=2*np.pi*np.arange(n)/n;k=np.fft.fftfreq(n,1/n);keep=abs(k)<n/3
    c=np.fft.fft(lam*(-np.sin(y)-1j),norm='forward')*keep
    def inv(c):return np.fft.ifft(c,norm='forward')
    def rhs(t,c):
        U=lam*np.exp(-nu*t)*np.sin(y)
        return (-1j*np.fft.fft(U*inv(c),norm='forward')-nu*(k*k+1)*c)*keep
    def diag(t,c,E0=None):
        amp=lam*np.exp(-nu*t);v=inv(c);vy=inv(1j*k*c);vl=inv(-(1+k*k)*c)
        A=-v.imag;B=-v.real;Ay=-vy.imag;By=-vy.real
        P=.5*float(np.mean(amp*np.cos(y)*(A*By-B*Ay)))
        D=nu*(amp*amp/2+.5*float(np.mean(abs(vl)**2)))
        Z=.5*(amp*amp/2+.5*float(np.mean(abs(v)**2+abs(vy)**2)))
        E=.5*(amp*amp/2+.5*float(np.mean(abs(v)**2)))
        return dict(t=t,Z=Z,P=P,D=D,E=E,tau=(E0-E)/(2*nu) if E0 is not None else 0.,
                    tail_D=float(.5*nu*np.sum(abs((k*k+1)*c)[abs(k)>=.8*(math.ceil(n/3)-1)]**2)/D))
    E0=diag(0.,c)['E'];steps=round(T/dt);dt=T/steps;rows=[]
    for i in range(steps+1):
        t=i*dt;rows.append(diag(t,c,E0))
        if i<steps:
            a=rhs(t,c);b=rhs(t+dt/2,c+dt*a/2);e=rhs(t+dt/2,c+dt*b/2);f=rhs(t+dt,c+dt*e)
            c=(c+dt*(a+2*b+2*e+f)/6)*keep
    assert abs(rows[0]['D']/rows[0]['P']-rho)<1e-12
    active=[x for x in rows if x['P']>x['D']]
    m=min(active,key=lambda x:x['D']/x['P'])
    def first_cross(threshold):
        for a,b in zip(rows,rows[1:]):
            x=a['D']-threshold*a['P'];y=b['D']-threshold*b['P']
            if x<0<=y:return a['t']+(b['t']-a['t'])*(-x)/(y-x)
        return None
    lg=res.ledger(rows,0.,T)
    return dict(rho0=rho,n=n,dt=dt,T=T,Z0=rows[0]['Z'],Zmax=max(x['Z'] for x in rows),Zend=rows[-1]['Z'],
                min_rho=m['D']/m['P'],min_rho_time=m['t'],first_up_cross_07=first_cross(.7),
                first_decay=first_cross(1.),max_tail_D=max(x['tail_D'] for x in rows),
                logZ_error=abs(lg['signed_growth']-math.log(rows[-1]['Z']/rows[0]['Z'])),ledger=lg)

def replay(f):
    s=json.loads((f/'summary.json').read_text());assert s['capture_version']==12
    with (f/'history.csv').open() as h: rows=[{k:float(v) if v!='' else None for k,v in x.items()} for x in csv.DictReader(h)]
    a=[]
    for x in rows:
        Z,P,D=x['Z'],x['P'],x['D']
        if not (P>D>0 and D/P<.7):continue
        rho=D/P;g=(P-D)/Z
        dD=x['Ddot_full']/D;dP=x['Pdot_full']/P;lg=dD-dP
        gg=x['Ddot_gal']/D-x['Pdot_galerkin']/P
        defect=abs(x['omitted_Pdot'])/max(x['stretch'],1e-14)
        # Exact rate identity for coherence b=Z/(E Q) and energy E.
        Q=D/(2*s['nu']*Z);coherence=Z/(x['E']*Q)
        assert coherence<=1+1e-10
        a.append(dict(t=x['t'],Z=Z,rho=rho,g=g,full_logrho=lg,gal_logrho=gg,
                    relative_recovery=lg/g,relative_D_rate=dD/g,relative_P_rate=dP/g,
                    coherence=coherence,defect=defect,
                    drift_identity_error=abs(lg-gg+x['omitted_Pdot']/P-(x['Ddot_full']-x['Ddot_gal'])/D)))
    def stats(rr):
        return dict(count=len(rr),full_recovery=sum(x['full_logrho']>0 for x in rr),
                    full_depletion=sum(x['full_logrho']<0 for x in rr),
                    D_increases_while_rho_falls=sum(x['relative_D_rate']>0 and x['full_logrho']<0 for x in rr),
                    sign_mismatch=sum(x['full_logrho']*x['gal_logrho']<0 for x in rr),
                    min_relative_recovery=min([x['relative_recovery'] for x in rr],default=None),
                    max_relative_recovery=max([x['relative_recovery'] for x in rr],default=None),
                    max_drift_error=max([0.]+[x['drift_identity_error'] for x in rr]))
    o=dict(capture_version=18,case=s['case'],n=s['n'],nu=s['nu'],all=stats(a),
           screened=stats([x for x in a if x['defect']<=.05]),bands=[dict(lo=lo,hi=hi,**stats([x for x in a if lo<=x['rho']<hi])) for lo,hi in ((0,.1),(.1,.3),(.3,.5),(.5,.7))])
    (f/'low_ratio.json').write_text(json.dumps(dict(**o,nodes=a),indent=2,allow_nan=False))
    return o

def main():
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);args=p.parse_args()
    cases=[F(1,8),F(1,4),F(1,2),F(2,3)];exact_rows=[exact(r) for r in cases]
    print('EXACT_LOW_RATIO '+json.dumps(exact_rows),flush=True)
    fresh_rows=[]
    for r in cases:
        for n,dt in ((64,.0025),(128,.00125)):
            o=fresh(float(r),n,dt,8.);fresh_rows.append(o);print('FRESH_LOW_RATIO '+json.dumps(o,allow_nan=False),flush=True)
    replays=[]
    for f in sorted(args.root.glob('capture12-*')):
        if not (f/'summary.json').is_file():continue
        o=replay(f);replays.append(o);print(json.dumps(o,allow_nan=False),flush=True)
    assert replays
    (args.root/'low_ratio_summary.json').write_text(json.dumps(dict(exact=exact_rows,fresh=fresh_rows,replays=replays),indent=2,allow_nan=False))
    print('Processed',len(replays),'full-operator archived histories and',len(fresh_rows),'fresh invariant-class integrations.')
if __name__=='__main__':main()
