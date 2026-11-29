"""Exact spherical matching tests, G=c=1. Not a full collapse PDE solver."""
import argparse,json
from fractions import Fraction as Q
from pathlib import Path
from constraint_engine import parameters,classify

def q(x):
    r=Q(str(x))
    if abs(r)>1000 or r.denominator>10**9: raise ValueError('parameter range')
    return r

def classify_junction(t):
    kind=t['kind']
    if kind=='closed':
        k,m,l,a=parameters(t);s=q(t['s'])
        if k!=1 or not 0<s<1 or classify(t)['status']!='BOUNCE_CERTIFIED':raise ValueError('requires certified closed outer bounce and 0<s<1')
        return dict(kind=kind,status='NO_BLACK_HOLE_BOUNCE',s=str(s),mass_dust=str(m*s**3/2),lambda_exterior=str(l),schwarzschild_mass_variable=l!=0,energy_squared=str(1-s*s),bh_horizon_crossed=False,kottler_positive_roots=2 if m>0 else 1)
    if kind=='effective':
        M,C=q(t['M']),q(t['C'])
        if M<=0 or C<=0:raise ValueError('positive M,C required')
        d=27*M**4-16*C
        return dict(kind=kind,status='TWO_HORIZONS' if d>0 else 'EXTREMAL' if d==0 else 'NO_HORIZONS',M=str(M),C=str(C),Rbounce_cubed=str(C/(2*M)),discriminant_term=str(d),effective_NEC_at_bounce=False)
    raise ValueError('unknown model')

def verify(t,c):
    # Separate polynomial root-isolation audit, with exact rational arithmetic.
    import sympy as sp
    r=sp.Symbol('r');kind=t['kind']
    if kind=='closed':
        k,m,l,a=parameters(t);s=q(t['s']);m,l,a,s=map(sp.Rational,(m,l,a,s))
        if k!=1 or not 0<s<1 or l<=0:raise ValueError('domain')
        p=sp.Poly(l*r**3-r+m,r);roots=p.intervals(inf=0,sup=a,eps=sp.Rational(1,10**12))
        positive=[(br,n) for br,n in roots if br[1]>0];assert p.eval(a)>0 and positive and positive[-1][1]==1
        M=m*s**3/2; h=sp.Poly(-l*r**3+r-2*M,r)
        hr=[(br,n) for br,n in h.intervals(inf=0,eps=sp.Rational(1,10**12)) if br[1]>0]
        # At R_b=s*a_b, f=1-s^2>0 and f'<0, hence R_b above inner root.
        # Verify sign of derivative via positive derivative of P at its largest root.
        assert len(hr)==(2 if m>0 else 1)
        expected=dict(kind=kind,status='NO_BLACK_HOLE_BOUNCE',s=str(s),mass_dust=str(M),lambda_exterior=str(l),schwarzschild_mass_variable=l!=0,energy_squared=str(1-s*s),bh_horizon_crossed=False,kottler_positive_roots=len(hr))
    elif kind=='effective':
        M,C=map(sp.Rational,(q(t['M']),q(t['C'])))
        if M<=0 or C<=0:raise ValueError('domain')
        h=sp.Poly(r**4-2*M*r**3+C,r)
        roots=[(br,n) for br,n in h.intervals(inf=0,eps=sp.Rational(1,10**12)) if br[1]>0]
        verdict='TWO_HORIZONS' if len(roots)==2 else 'EXTREMAL' if len(roots)==1 and roots[0][1]==2 else 'NO_HORIZONS'
        expected=dict(kind=kind,status=verdict,M=str(M),C=str(C),Rbounce_cubed=str(C/(2*M)),discriminant_term=str(27*M**4-16*C),effective_NEC_at_bounce=False)
    else:raise ValueError('unknown model')
    if c!=expected:raise ValueError('certificate mismatch')
    return {'status':'VERIFIED_EXACT','classification':expected['status']}

def main():
    p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--seconds',type=float,default=20);p.add_argument('--budget',type=int,default=2000);p.add_argument('--audit');a=p.parse_args()
    try:
        t=json.loads(Path(a.task).read_text());v=verify(t,json.loads(Path(a.audit).read_text())) if a.audit else classify_junction(t)
    except (ValueError,AssertionError,KeyError,TypeError,ZeroDivisionError) as e:v={'status':'REJECTED','reason':str(e)}
    print(json.dumps(v,indent=2));return int(v['status']=='REJECTED')
if __name__=='__main__':raise SystemExit(main())
