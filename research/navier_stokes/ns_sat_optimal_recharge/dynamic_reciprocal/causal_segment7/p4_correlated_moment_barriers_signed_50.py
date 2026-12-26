#!/usr/bin/env python3
"""Replay all exact accepted P4 error-ledger segments with coupled spectral
moment barriers. This is a new a posteriori calculation, not a PDE replay.
All constants from p4_slab28_higher_order_smoothing_exact.py.
Use normalized periodic domain. e=u-v is the true error.
X=||De||,Y=||D2e||,W=||D3e||,S=||D4e||.
H2 and H3 transported differentiated energy inequalities with half viscosity:
  (Y^2)' +nu W^2 <= 6V1Y^2+6V2XY+(V2E+r1+52 sqrt(X Y^3))^2/nu
  (W^2)' +nu S^2 <= (8V1+338 sqrt(Y W))W^2+
                        (12V2Y+8V3X)W+(V3E+r2)^2/nu.
The H3 coefficient follows from 13||De||inf W^2 in half-energy.
Spectral Cauchy/Hölder on same error:
 W^2 >= Y^4/X^2, S^2 >= max(W^4/Y^2,W^3/X).
These are actual damping terms in error equation, independent of physical D3.
A strict inward derivative at radius entails first-exit impossibility;
start with true zero error and carry all finite recenter jump costs.
"""
from fractions import Fraction as F
import json,sys,math,hashlib
def decode(x):
    if isinstance(x,dict):
        if set(x)=={'exact','preview'}:return F(x['exact'])
        return {k:decode(v) for k,v in x.items()}
    if isinstance(x,list):return [decode(v) for v in x]
    return x
def ceil(x,d=10**14):return F(-(-x.numerator*d//x.denominator),d)
def sqrtup(x,d=10**14):
    assert x>=0
    z=-(-x.numerator*d*d//x.denominator)
    r=math.isqrt(z)
    return F(r+(r*r<z),d)
def p(c,h):return sum(x*h**i for i,x in enumerate(c))
def search(lower,scale,passes):
    a=max(1,-(-lower.numerator*scale//lower.denominator))
    if passes(F(a,scale)):return F(a,scale)
    b=a
    while not passes(F(b,scale)):b*=2
    # Search for admissible radius; independent exact final check.
    while b-a>1:
        m=(a+b)//2
        if passes(F(m,scale)):b=m
        else:a=m
    assert passes(F(b,scale))
    return F(b,scale)
def out(x):
    if isinstance(x,F): return {'exact':str(x),'preview':float(x)}
    if isinstance(x,dict):return {k:out(v) for k,v in x.items()}
    if isinstance(x,list):return [out(v) for v in x]
    return x
obj=json.load(open(sys.argv[1]));digest=obj.pop('payload_sha256')
assert hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(',',':')).encode()).hexdigest()==digest
assert obj['schema']=='drnas-rational-carry-v1'
st=decode(obj['accepted_state']);segs=st['segments'];assert len(segs)==50
assert F(obj['t'])==F('2109/10000')
nu=F('1/1000');t=Eprev=Xprev=Rprev=Tprev=F(0);K=1
rows=[];prevhash=obj['initial_hash']
for seg in segs:
    i=seg['segment']; assert seg['status']=='accepted_recenter' and seg['start']==t
    assert seg['center_input_hash']==prevhash and seg['initialE']==Eprev and seg['initialX']==Xprev
    h=seg['end']-t;d=seg['data'];degree=d['degree']
    E=seg['prejumpE'];X=seg['prejumpX'];assert E>=Eprev and X>=Xprev
    # Actual retained exponential tail differs from polynomial by these bounds.
    e0,e1,e2=[x*h**(degree+1) for x in d['tail_remainder_coeff']]
    M0,M1,M2=[p(x,h) for x in d['M0l1']]
    # Exact leading index/output contractions involve only S_v, not rotation.
    # Ledger M1 is a proved bound on sup(-lambda_min S_v).
    # M2 is Frobenius Hessian upper bound via Euclidean |k|².
    V1=p(d['M1'],h)+e1;V2=p(d['M2'],h)+e2
    rr=e1*M1+e0*M2+M1*e1+M0*e2+e1*e1+e0*e2
    r1=p(d['R1'],h)+rr
    Kv=(degree+1)*K if d['mode']=='full_no_spatial_truncation' else 2*K
    Kr=max(d['residual_supports'])
    if e0 or e1 or e2: Kr=max(Kr,2*Kv)
    # Euclidean |k|<=sqrt(3)K<2K. Product Fourier supports retained exactly.
    V3=2*Kv*V2;r2=2*Kr*r1
    # Degenerate X=0 implies e constant spatially; zero mean carries exact.
    assert X>0
    def in2(R):
        F2=V2*E+r1+52*sqrtup(X*R**3)
        return nu*R**4/X**2 > 6*V1*R**2+6*V2*X*R+F2**2/nu
    R=search(Rprev,10**9,in2)
    def in3(T):
        lhs=nu*max(T**4/R**2,T**3/X)
        rhs=(8*V1+338*sqrtup(R*T))*T**2+(12*V2*R+8*V3*X)*T+(V3*E+r2)**2/nu
        return lhs>rhs
    T=search(Tprev,10**7,in3)
    assert R>=Rprev and T>=Tprev and in2(R) and in3(T)
    # Error jumps are genuine same-field center jumps; no physical reset.
    Knew=seg['change']['K'];Kjump=2*max(Kv,Knew);J1=seg['combinedJ1']
    Rprev=ceil(R+Kjump*J1);Tprev=ceil(T+Kjump**2*J1)
    rows.append(dict(segment=i,start=t,end=seg['end'],X=X,E=E,
        V1=V1,V2=V2,V3=V3,r1=r1,r2=r2,Kv=Kv,Kr=Kr,Kjump=Kjump,
        Y=R,W=T,postY=Rprev,postW=Tprev,combinedJ1=J1))
    print("BARRIER_PASS",i,float(t),float(seg['end']),float(R),float(T),flush=True)
    t=seg['end'];K=Knew;prevhash=seg['change']['new_hash'];Eprev=seg['postjumpE'];Xprev=seg['postjumpX']
assert t==F(obj['t']) and Eprev==F(obj['E']) and Xprev==F(obj['X']) and prevhash==obj['center_hash']
prior=decode(json.load(open(sys.argv[3])))
assert len(prior['segments'])==49 and rows[:49]==prior['segments']
print('SIGNED_BARRIER_PREFIX_EXACT_PASS',49,len(rows),flush=True)
# Endpoint norms from exact saved coefficients, no independent numerical run.
den=int(obj['denominator']);coef=obj['coefficients']
mom=[F(sum(sum(int(a)*int(a) for a in v)*sum(kj*kj for kj in k)**j for k,v in coef),den**2) for j in range(4)]
radii=[Eprev,Xprev,Rprev,Tprev]
def sqrtlo(x,d=10**14):
    return F(math.isqrt(x.numerator*d*d//x.denominator),d)
interval=[]
for m,r in zip(mom,radii):
    interval.append([max(0,sqrtlo(m)-r)**2,(sqrtup(m)+r)**2])
# Cross terms use only supported center modes, whereas true error tail
# contributes nonnegatively to lower bound and via full radius to upper.
Kterminal=2*K
for j in (2,3):
    lowcap=min(Kterminal**(j-1)*Xprev, radii[j])
    if j==3:lowcap=min(lowcap,Kterminal*Rprev)
    interval[j]=[max(0,sqrtlo(mom[j])-lowcap)**2,
                  mom[j]+2*sqrtup(mom[j])*lowcap+radii[j]**2]
print("FINAL_CARRY",float(t),"Y",float(Rprev),"W",float(Tprev),"center_moments",[float(m) for m in mom],"intervals",[[float(a),float(b)] for a,b in interval],flush=True)
json.dump(out(dict(payload_sha256=digest,center_hash=prevhash,segments=rows,terminal_time=t,center_moments=mom,radii=radii,moment_intervals=interval,scope='accepted periodic P4 path; not R3 global regularity; no mask closure asserted')),open(sys.argv[2],'w'),sort_keys=True)
