"""CAPTURE16: exact 2D3C critical-ratio counterexamples and full-operator drift replay.
No claim of continuum trajectory convergence from Galerkin-state evaluations.
"""
from fractions import Fraction as F
import argparse,csv,json
from pathlib import Path

# Exact Gaussian-rational Fourier arithmetic on T^2.
ZERO=(F(0),F(0)); ONE=(F(1),F(0)); I=(F(0),F(1))
def addc(a,b):return (a[0]+b[0],a[1]+b[1])
def mulc(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def scale(a,c):return {k:mulc(v,(F(c),F(0))) for k,v in a.items()}
def add(a,b):
    o=dict(a)
    for k,v in b.items():o[k]=addc(o.get(k,ZERO),v)
    return {k:v for k,v in o.items() if v!=ZERO}
def mul(a,b):
    o={}
    for k,v in a.items():
        for l,w in b.items():
            m=(k[0]+l[0],k[1]+l[1])
            o[m]=addc(o.get(m,ZERO),mulc(v,w))
    return {k:v for k,v in o.items() if v!=ZERO}
def deriv(a,j):return {k:mulc(v,(F(0),F(k[j]))) for k,v in a.items()}
def lap(a):return {k:mulc(v,(F(-k[0]**2-k[1]**2),F(0))) for k,v in a.items()}
def sin(k):return {k:(F(0),F(-1,2)),tuple(-x for x in k):(F(0),F(1,2))}
def cos(k):return {k:(F(1,2),F(0)),tuple(-x for x in k):(F(1,2),F(0))}
def mean(a):
    x=a.get((0,0),ZERO);assert x[1]==0;return x[0]
def prod(*a):
    o={(0,0):ONE}
    for b in a:o=mul(o,b)
    return mean(o)

def exact(d,common_nu=F(1,16)):
    U=sin((0,1))
    w=add(add(sin((1,0)),scale(mul(cos((1,0)),sin((0,1))),-1)),
          scale(mul(sin((1,0)),cos((0,2))),d))
    Uy=deriv(U,1);wx=deriv(w,0);wy=deriv(w,1)
    P=-prod(Uy,wx,wy);B=prod(lap(U),lap(U))+prod(lap(w),lap(w))
    # rescale each field so both have rho=3/4 at the same fixed viscosity
    natural_nu=F(3,4)*P/B;lam=common_nu/natural_nu
    U=scale(U,lam);w=scale(w,lam);nu=common_nu
    Uy=deriv(U,1);wx=deriv(w,0);wy=deriv(w,1)
    P=-prod(Uy,wx,wy);B=prod(lap(U),lap(U))+prod(lap(w),lap(w))
    D=nu*B;rho=D/P
    Ut=scale(lap(U),nu);wt=add(scale(mul(U,wx),-1),scale(lap(w),nu))
    Pd=-(prod(deriv(Ut,1),wx,wy)+prod(Uy,deriv(wt,0),wy)+prod(Uy,wx,deriv(wt,1)))
    Dd=2*nu*(prod(lap(U),lap(Ut))+prod(lap(w),lap(wt)))
    drift=(Dd-rho*Pd)/P
    assert rho==F(3,4) and P>D>0
    return dict(d=str(d),nu=str(nu),amplitude=str(lam),P=str(P),D=str(D),rho=str(rho),
                Pdot=str(Pd),Ddot=str(Dd),rho_dot=str(drift),rho_dot_float=float(drift))

def replay(folder):
    s=json.loads((folder/'summary.json').read_text());assert s['capture_version']==12
    with (folder/'history.csv').open() as f:
        rows=[{k:float(v) if v!='' else None for k,v in x.items()} for x in csv.DictReader(f)]
    rr=[]
    for a in rows:
        P,D=a['P'],a['D']
        if P<=D or P<=0:continue
        rho=D/P
        f=(a['Ddot_full']-rho*a['Pdot_full'])/P
        g=(a['Ddot_gal']-rho*a['Pdot_galerkin'])/P
        orth=a['Ddot_full']-a['Ddot_gal']
        residual=abs(f-g+rho*a['omitted_Pdot']/P-orth/P)
        assert residual<1e-8*(1+abs(f)+abs(g))
        assert abs(orth)<1e-8*(1+abs(a['Ddot_full']))
        rr.append(dict(t=a['t'],Z=a['Z'],rho=rho,full=f,gal=g,clock_full=f/a['Z'],clock_gal=g/a['Z'],
                       Ddot_orthogonality_error=abs(orth),drift_identity_error=residual,
                       relative_Pdot_defect=abs(a['omitted_Pdot'])/max(a['stretch'],1e-14)))
    def stats(nodes):
        return dict(count=len(nodes),full_positive=sum(a['full']>0 for a in nodes),
                    full_negative=sum(a['full']<0 for a in nodes),gal_positive=sum(a['gal']>0 for a in nodes),
                    sign_mismatch=sum(a['full']*a['gal']<0 for a in nodes),
                    resolved_screen=sum(a['relative_Pdot_defect']<=.05 for a in nodes),
                    full_toward_opt=sum((a['rho']-.75)*a['full']<0 for a in nodes),
                    full_away_opt=sum((a['rho']-.75)*a['full']>0 for a in nodes),
                    full_min=min([a['full'] for a in nodes],default=None),full_max=max([a['full'] for a in nodes],default=None))
    band=[a for a in rr if .70<=a['rho']<=.80]
    o=dict(capture_version=16,case=s['case'],n=s['n'],nu=s['nu'],status='RESEARCH_ONLY',
           all_active=stats(rr),critical_band=stats(band),critical_band_screened=stats([a for a in band if a['relative_Pdot_defect']<=.05]),
           max_Ddot_orthogonality_error=max([0.]+[a['Ddot_orthogonality_error'] for a in rr]),
           max_drift_identity_error=max([0.]+[a['drift_identity_error'] for a in rr]),nodes=rr)
    (folder/'rho_drift.json').write_text(json.dumps(o,indent=2,allow_nan=False))
    return o
def main():
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);a=p.parse_args()
    ex=[exact(F(0)),exact(F(1,2))]
    assert F(ex[0]['rho_dot'])<0<F(ex[1]['rho_dot'])
    print('EXACT_COUNTEREXAMPLES '+json.dumps(ex),flush=True)
    (a.root/'exact_counterexamples.json').write_text(json.dumps(ex,indent=2))
    out=[]
    for f in sorted(a.root.glob('capture12-*')):
        if not (f/'summary.json').is_file():continue
        o=replay(f);out.append({k:v for k,v in o.items() if k!='nodes'})
        print(json.dumps(out[-1]),flush=True)
    assert out
    (a.root/'drift_summary.json').write_text(json.dumps(out,indent=2))
    print('Processed',len(out),'CAPTURE12 histories; no universal drift sign at rho=3/4.')
if __name__=='__main__':main()
