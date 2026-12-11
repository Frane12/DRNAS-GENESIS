#!/usr/bin/env python3
"""Rational radial enclosure and paired self-coefficient audit. No DNS."""
from fractions import Fraction as Q
from math import isqrt, factorial
from pathlib import Path
import json, hashlib, sys
GRID=10**18
PI_LO=Q(333,106); PI_HI=Q(355,113)
K=Q(77,200); MIX=Q(1,2)
R=Q(8); V=Q(27,8)

def up(x):
    x=Q(x); return Q(-(-x.numerator*GRID//x.denominator), GRID)
def rootup(x):
    y=x*GRID**2; n=-(-y.numerator//y.denominator); r=isqrt(n)
    return Q(r+int(r*r<n),GRID)
def pi_check():
    def bracket(x,n):
        a=sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(n)); b=a+(-1)**n*x**(2*n+1)/(2*n+1)
        return min(a,b),max(a,b)
    a,b=bracket(Q(1,5),10);c,d=bracket(Q(1,239),5)
    assert PI_LO<16*a-4*d<16*b-4*c<PI_HI
    assert K*K>Q(4,27)
    assert Q(13,100)**2>Q(4,243)
    # Unweighted mixed symbol cannot use K: p=e1,q=e2/sqrt(2), a=e3,b=e1.
    assert Q(1,6)>K*K

def expminus(x):
    # Taylor lower bound for exp(x/256), invert and square upward 8 times.
    assert 0<=x<=256
    y=x/256; term=s=Q(1)
    for i in range(1,13):term*=y/i;s+=term
    a=up(1/s)
    for _ in range(8):a=up(a*a)
    return a

def cross_upper(r,h,mode):
    # C(r) = -(1/3) integral_0^1 P2(z) cos(sqrt(3) r z) dz.
    # |C|<=2/(9sqrt(3))<.13; |C'|<=1. Taylor bound for cosine on real axis.
    if mode=='constant': return Q(13,100)
    assert mode=='series'
    x=3*r*r; term=Q(1); val=Q(0)
    for m in range(1,32):
        term*=(-x)/((2*m-1)*(2*m))
        val-=term*Q(2*m,3*(2*m+1)*(2*m+3))
    rem=x**32/factorial(64)/3
    return min(Q(13,100),max(Q(0),up(val+rem+h)))

def radial(h,mode):
    n=int(R/h); assert n*h==R
    pref=rootup(2/PI_LO); accum=Q(0)
    for i in range(n):
        l=i*h;r=l+h; q=l*l
        c=cross_upper(l,h,mode)
        y=Q(4,3)*expminus(q)+Q(2,3)*V*V*expminus(Q(9,4)*q)+2*V*c*expminus(Q(13,8)*q)
        accum+=up(pref*(r**3-l**3)/3*rootup(y))
    # Integral_R^inf r² exp(-a r²/2) <= (R/a+1/(a² R)) exp(-a R²/2).
    tail=up(pref*sum(w*(R/a+1/(a*a*R))*expminus(a*R*R/2) for w,a in [(Q(2),Q(1)),(V,Q(9,4))]))
    return dict(h=str(h),mode=mode,panels=n,upper=str(accum+tail),tail_upper=str(tail))

def expupper(a):
    a=up(a); term=s=Q(1)
    for j in range(1,15):term*=a/j;s+=term
    return up(s+term*a/15/(1-a/16))
def replay(rows,nu,k):
    x=t=Q(0); count=0; gcost=cost=Q(0); dmin=Q(1)
    for row in rows:
        l,r,m,f,g=map(Q,(row['t'],row['tn'],row['m2'],row['f'],row['g']));assert t==l
        candidates=[]
        for d in (Q(1,4),Q(1,10),Q(1,100),Q(1,1000),Q(1,10000)):
            ceiling=(1-d)*nu/k
            if x>=ceiling:continue
            for s in (Q(1,16),Q(1,8),Q(1,4),Q(1,2),Q(3,4),Q(7,8),Q(15,16),Q(31,32)):
                b=x+s*(ceiling-x);a=MIX*MIX*m/((1-d)*nu-k*b)
                if up(a)>Q(1,2):continue
                ee=expupper(a);U=up(ee*(x+f))
                if U<b:candidates.append((U,d,b,a,ee))
        if not candidates:break
        U,d,b,a,ee=min(candidates)
        assert 0<d<1 and x<b<(1-d)*nu/k
        e2=sum(a**j/factorial(j) for j in range(25))+a**25/factorial(25)/(1-a/26)
        assert ee>=e2 and e2*(x+f)<=U<b
        x=U;t=r;count+=1;gcost+=g;cost+=a*U+f;dmin=min(dmin,d)
    return dict(k=str(k),covered=str(t),error=str(x),rows=count,gradient_upper=str(up(gcost+cost/(nu*dmin))))

def native_transform(task):
    # x=K X, d=K D; old m²=.25M² unchanged, f and g1 scaled K/.5.
    a=json.loads(json.dumps(task)); assert a['kind']=='ns_residual' and a['initial_error']=='0'
    for s in a['segments']:
        assert s['jump']=='0'
        for name in ('f','g1'):s[name]=[str(Q(v)*K/MIX) for v in s[name]]
    a['source']['id']='CORE06 same reference; paired self coefficient 77/200; mixed 1/2; scaled error'
    a['source']['sha256']=hashlib.sha256(json.dumps({'source':task,'self':str(K),'mixed':str(MIX),'adapter':'paired-exit-v1'},sort_keys=True,separators=(',',':')).encode()).hexdigest()
    return a

def main():
    pi_check();out=Path(__file__).parent
    rs=[radial(Q(1,100),'constant'),radial(Q(1,500),'constant'),radial(Q(1,100),'series'),radial(Q(1,500),'series'),radial(Q(1,1000),'series')]
    nu=Q(2,25);threshold=nu/K; bound=Q(rs[-1]['upper'])
    amps=[]
    for A in [Q(1,10),Q(13,100),Q(133,1000),Q(134,1000),Q(1,5)]:
        for eps in [Q(0),Q(1,1000)]:
            X=A*bound+eps; amps.append(dict(A=str(A),perturbation=str(eps),upper=str(X),threshold=str(threshold),certified=X<threshold))
    assert Q(133,1000)*bound+Q(1,1000)<threshold
    assert Q(134,1000)*bound>=threshold
    E=Q(2,5); T0=E*E/(4*PI_LO**2*nu**5);Tnew=T0*K**4
    assert T0/Tnew>45
    report=dict(radial=rs,amplitudes=amps,energy_clock=dict(E_upper=str(E),nu=str(nu),old=str(T0),new=str(Tnew),ratio=str(1/K**4)),scope='unforced R3, smooth solenoidal data; sufficient class, not arbitrary-data theorem')
    if len(sys.argv)>1 and sys.argv[1]=='--regen':
        import importlib.util
        src=out.parent/'CORE-FLUID06'/'heat.py'
        spec=importlib.util.spec_from_file_location('heat06',src)
        mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
        case=mod.run(Q(1,5),nu,2,Q(4,5),Q(1,2000),True,True,False,MIX)
        assert case['covered']=='973/2000' and len(case['rows'])==973
        original=mod.run(Q(1,5),nu,2,Q(2,5),Q(1,200),True,True,False,MIX,True).pop('native_task')
        report['source_generator_sha256']=hashlib.sha256(src.read_bytes()).hexdigest()
    elif len(sys.argv)>1:
        folder=Path(sys.argv[1]); data=json.loads((folder/'results.json').read_text())
        case=next(r for r in data if r['order']==2 and r['h']=='1/2000' and r['covered']=='973/2000')
        report['source_results_sha256']=hashlib.sha256((folder/'results.json').read_bytes()).hexdigest()
        original=json.loads((folder/'native_task.json').read_text())
    else:
        raise ValueError('Provide source archive directory or --regen')
    report['replay']=[replay(case['rows'],nu,k) for k in (MIX,K)]
    assert all(r['covered']=='973/2000' for r in report['replay'])
    assert Q(report['replay'][1]['error'])<Q(report['replay'][0]['error'])
    (out/'native_task.json').write_text(json.dumps(native_transform(original),indent=2))
    (out/'exit_results.json').write_text(json.dumps(report,indent=2)); print(json.dumps(report,indent=2))
if __name__=='__main__':main()
