#!/usr/bin/env python3
"""Exact finite-time H²/H³ supersolutions over immutable P4 microintervals.
No new PDE reconstruction. Start actual prior bound (zero only at t=0),
carry exact center jumps. Let y=Y², barrier g(t)=y0+s t, s=(R²-y0)/h.
At first contact y=g(t)≥y0, positive source terms ≤ source(R), actual
spectral damping ≥nu*y0²/X². Thus strict s>max(0,source(R)-damping(y0))
certifies g bound, even if R is below stationary inward radius. H³ same
with w=W² and spectral damping nu max(W0⁴/Ycap²,W0³/X).
Intersect with existing stationary proof; no physical D3 expenditure.
"""
import json,sys,math,hashlib
from fractions import Fraction as Q
def decode(x):
    if isinstance(x,dict):
        if set(x)=={'exact','preview'}:return Q(x['exact'])
        return {k:decode(v) for k,v in x.items()}
    if isinstance(x,list):return [decode(v) for v in x]
    return x
def enc(x):
    if isinstance(x,Q):return str(x)
    if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
    if isinstance(x,list):return [enc(v) for v in x]
    return x
def digest(x):return hashlib.sha256(json.dumps(enc(x),sort_keys=True,separators=(',',':')).encode()).hexdigest()
def up(x,d=10**14):
    assert x>=0
    z=-(-x.numerator*d*d//x.denominator); r=math.isqrt(z)
    return Q(r+(r*r<z),d)
def ceil(x,d=10**14):return Q(-(-x.numerator*d//x.denominator),d)
def pol(c,t):return sum(x*t**i for i,x in enumerate(c))
def search_stationary(prev,scale,passes):
    a=max(1,-(-prev.numerator*scale//prev.denominator))
    if passes(Q(a,scale)):return Q(a,scale)
    b=a
    while not passes(Q(b,scale)):b*=2
    while b-a>1:
        m=(a+b)//2
        if passes(Q(m,scale)):b=m
        else:a=m
    assert passes(Q(b,scale));return Q(b,scale)
def dynamic(prev,cap,scale,test):
    # No monotonicity assumed: each accepted candidate is individually checked.
    lo=max(1,-(-prev.numerator*scale//prev.denominator))
    hi=cap.numerator*scale//cap.denominator
    if hi<lo or not test(Q(hi,scale)):return cap,'stationary_or_existing'
    if test(Q(lo,scale)):return Q(lo,scale),'finite_time'
    while hi-lo>1:
        m=(hi+lo)//2
        if test(Q(m,scale)):hi=m
        else:lo=m
    assert test(Q(hi,scale));return Q(hi,scale),'finite_time'
checkpoint=json.load(open(sys.argv[1]));payload=checkpoint.pop('payload_sha256');assert digest(checkpoint)==payload
state=decode(checkpoint['accepted_state']);segs=state['segments']
chain=json.load(open(sys.argv[2]));assert chain['checkpoint_payload']==payload
assert len(chain['rows'])==2070 and len(segs)==46
nu=Q(1,1000);Yprev=Wprev=Q(0);out=[]
for k,row in enumerate(chain['rows']):
    i=row['segment'];d=segs[i]['data'];proof=chain['segment_proofs'][i];assert row['barrier_proof_hash']==proof['proof_hash']
    l=Q(row['start'])-segs[i]['start'];h=Q(row['end'])-segs[i]['start'];dt=h-l
    E,X,Yglobal,Wglobal=map(Q,row['within_bounds']);assert X>0 and dt>0
    p=d['degree'];d0,d1,d2=[x*h**(p+1) for x in d['tail_remainder_coeff']]
    M0,M1,M2=[pol(x,h) for x in d['M0l1']]
    alpha=pol(d['M1'],h)+d1;V2=pol(d['M2'],h)+d2
    r1=pol(d['R1'],h)+d1*M1+d0*M2+M1*d1+M0*d2+d1*d1+d0*d2
    V3=2*proof['Kv']*V2;r2=2*proof['Kr']*r1
    def pos2(R):
        return 6*alpha*R*R+6*V2*X*R+(V2*E+r1+52*up(X*R**3))**2/nu
    def stat2(R):return nu*R**4/X**2>pos2(R)
    Rstat=search_stationary(Yprev,10**14,stat2);cap=min(Rstat,Yglobal)
    assert cap>=Yprev # prior proof gives same-error initial cap
    dam0=nu*Yprev**4/X**2
    def dyn2(R):return R>=Yprev and (R*R-Yprev*Yprev)/dt>max(Q(0),pos2(R)-dam0)
    Y,why2=dynamic(Yprev,cap,10**14,dyn2)
    if why2=='finite_time':assert dyn2(Y)
    assert Y>0
    def pos3(T):
        return (8*alpha+338*up(Y*T))*T*T+(12*V2*Y+8*V3*X)*T+(V3*E+r2)**2/nu
    def stat3(T):return nu*max(T**4/Y**2,T**3/X)>pos3(T)
    Tstat=search_stationary(Wprev,10**13,stat3);cap3=min(Tstat,Wglobal)
    assert cap3>=Wprev
    dam3=nu*max(Wprev**4/Y**2,Wprev**3/X)
    def dyn3(T):return T>=Wprev and (T*T-Wprev*Wprev)/dt>max(Q(0),pos3(T)-dam3)
    W,why3=dynamic(Wprev,cap3,10**13,dyn3)
    if why3=='finite_time':assert dyn3(W)
    result=dict(index=k,segment=i,start=Q(row['start']),end=Q(row['end']),dependency=row['row_hash'],
        inputY=Yprev,inputW=Wprev,Y=Y,W=W,E=E,X=X,stationaryY=Rstat,stationaryW=Tstat,
        methodY=why2,methodW=why3,alpha=alpha,V2=V2,V3=V3,r1=r1,r2=r2,
        dynamic_margin2=(Y*Y-Yprev*Yprev)/dt-max(Q(0),pos2(Y)-dam0),
        dynamic_margin3=(W*W-Wprev*Wprev)/dt-max(Q(0),pos3(W)-dam3),
        poly_radii=[E+d0,X+d1,Y+d2,W+2*proof['Kv']*d2])
    if 'recenter' in row:
        r=row['recenter']
        Yprev=min(ceil(Y+Q(r['J2_upper'])),Q(row['output_bounds'][2]))
        Wprev=min(ceil(W+Q(r['J3_upper'])),Q(row['output_bounds'][3]))
        result.update(postY=Yprev,postW=Wprev,recenter=r)
        print('DYNAMIC_SEGMENT_PASS',i,k+1,float(Y),float(W),float(Yprev),float(Wprev),flush=True)
    else:Yprev,Wprev=Y,W
    out.append(result)
assert len(out)==2070
prior=json.load(open(sys.argv[4]));assert len(prior['rows'])==2059 and enc(out[:2059])==prior['rows']
assert enc([out[2058]['postY'],out[2058]['postW']])==prior['terminal']
print('DYNAMIC_AFFINE_PREFIX_EXACT_PASS',2059,len(out),flush=True)
print('DYNAMIC_H23_FINAL',len(out),float(Yprev),float(Wprev),'finite steps',sum(r['methodY']=='finite_time' for r in out),sum(r['methodW']=='finite_time' for r in out),flush=True)
json.dump(enc(dict(scope='same periodic P4 error tube; exact affine supersolutions; no R3 claim',checkpoint_payload=payload,chain_terminal=chain['terminal_hash'],rows=out,terminal=[Yprev,Wprev])),
    open(sys.argv[3],'w'),sort_keys=True,separators=(',',':'))
