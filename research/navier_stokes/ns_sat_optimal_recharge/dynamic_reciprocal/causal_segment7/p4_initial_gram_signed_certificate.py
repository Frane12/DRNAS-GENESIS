#!/usr/bin/env python3
"""Read-only exact reconstruction of original first P4 center (t=0..0.01).
Preserve common Gram numerator Gamma=2[(U A-Z^2) GA-(U B-Z A)P]
before division. Normalized periodic raw U,Z,A,B derivative squares.
No new physical trajectory, no full-history convolution replay, no R3 claim.
"""
import json,sys,inspect,hashlib,math
from fractions import Fraction as Q
import original_axial_gmp_packed_h1 as packed
from original_axial_highorder_h1_exact import *
from original_axial_adaptive_h1_recenter import hash_map,support
from original_axial_moment_poly import norm_polynomials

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
def digest(x):
    return hashlib.sha256(json.dumps(enc(x),sort_keys=True,separators=(',',':')).encode()).hexdigest()
def up(x,d=10**14):
    assert x>=0
    z=-(-x.numerator*d*d//x.denominator); r=math.isqrt(z)
    return Q(r+(r*r<z),d)
def pol(c,t):return sum(x*t**i for i,x in enumerate(c))
def trim(a):
    while len(a)>1 and not a[-1]:a.pop()
    return a
def addp(a,b,scale=Q(1)):
    r=[Q(0)]*max(len(a),len(b))
    for i,x in enumerate(a):r[i]+=x
    for i,x in enumerate(b):r[i]+=scale*x
    return trim(r)
def mult(a,b):
    r=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):r[i+j]+=x*y
    return trim(r)
def diff(a):return trim([i*a[i] for i in range(1,len(a))] or [Q(0)])
def scale_p(a,x):return trim([x*y for y in a])
def interval(a,l,h):
    lo=hi=Q(0)
    for i,x in enumerate(a):
        v,w=x*l**i,x*h**i
        lo+=min(v,w);hi+=max(v,w)
    return [lo,hi]
def dot_poly(a,b,j):
    out=[Q(0)]*(len(a)+len(b)-1)
    for n,(da,ma) in enumerate(a):
        for m,(db,mb) in enumerate(b):
            ma1,mb1=(ma,mb) if len(ma)<=len(mb) else (mb,ma)
            v=0
            for k,ak in ma1.items():
                bk=mb1.get(k)
                if bk is not None:v+=sum(x*y for x,y in zip(ak,bk))*k2(k)**j
            out[n+m]+=Q(v,da*db)
    return trim(out)
def search(lower,scale,passes):
    a=max(1,-(-lower.numerator*scale//lower.denominator))
    if passes(Q(a,scale)):return Q(a,scale)
    b=a
    while not passes(Q(b,scale)):b*=2
    while b-a>1:
        m=(a+b)//2
        if passes(Q(m,scale)):b=m
        else:a=m
    assert passes(Q(b,scale))
    return Q(b,scale)
checkpoint=json.load(open(sys.argv[1]));payload=checkpoint.pop('payload_sha256')
assert digest(checkpoint)==payload
state=decode(checkpoint['accepted_state']);old=state['segments'][0];assert old['start']==0 and old['end']==Q(1,100) and old['steps']==100
chain=json.load(open(sys.argv[2]));assert chain['checkpoint_payload']==payload and len(chain['rows'])==1884
d=old['data'];assert d['degree']==4 and d['mode']=='full_no_spatial_truncation' and all(x==0 for x in d['tail_remainder_coeff'])
# Literally the accepted generator, with only read-only extra return values.
source=inspect.getsource(packed.build)
assert source.count('    rs=[]')==1 and source.count('        ops=[(*N(n),Q(-1))]')==1 and source.count('    return a,data')==1
source=source.replace('    rs=[]','    rs=[]; Ns=[]').replace('        ops=[(*N(n),Q(-1))]','        nn=N(n); Ns.append(nn); ops=[(*nn,Q(-1))]').replace('    return a,data','    return a,data,rs,Ns')
scope=dict(vars(packed));exec(source,scope)
u0=initial();assert hash_map(u0)==checkpoint['initial_hash']==old['center_input_hash']
a,now,rs,Ns=scope['build'](4,u0,state['packed_scalar_cap'])
for key in ('coeff_counts','coeff_supports','residual_counts','residual_supports','M1','M2','R0','R1','R0square','R1square','coeff_hashes','residual_hashes'):
    assert now[key]==d[key], ('original mismatch',key)
print('ORIGINAL_P4_CENTER_AND_RESIDUAL_HASHES_EXACT_PASS',now['coeff_hashes'],now['residual_hashes'],flush=True)
U,Z,A,B=norm_polynomials(a);U,Z,A,B=map(trim,(U,Z,A,B))
nu=Q(1,1000)
P=addp(addp(scale_p(diff(Z),Q(1,2)),scale_p(A,nu)),dot_poly(a,rs,1),Q(-1))
GA=addp(addp(scale_p(diff(A),Q(1,2)),scale_p(B,nu)),dot_poly(a,rs,2),Q(-1))
assert P==dot_poly(a,Ns,1) and GA==dot_poly(a,Ns,2)
g1=addp(mult(U,A),mult(Z,Z),Q(-1))
g2=addp(mult(U,B),mult(Z,A),Q(-1))
Gamma=scale_p(addp(mult(g1,GA),mult(g2,P),Q(-1)),Q(2))
print('SIGNED_POLYNOMIAL_IDENTITIES_EXACT_PASS', 'initial',*[str(x[0]) for x in (U,Z,A,B,P,GA,g1,g2,Gamma)],flush=True)
K=2*max(now['coeff_supports']);Kr=2*max(now['residual_supports'])
Yprev=Wprev=Q(0);results=[]
for k,row in enumerate(chain['rows'][:100]):
    assert row['segment']==0 and row['local_index']==k
    l,h=Q(row['start']),Q(row['end']);E,X,Yfull,Wfull=map(Q,row['within_bounds'])
    assert h-l==Q(1,10000) and X>0
    alpha=pol(d['M1'],h);V2=pol(d['M2'],h);r1=pol(d['R1'],h)
    V3=K*V2;r2=Kr*r1
    def in2(R):
        return nu*R**4/X**2 > 6*alpha*R**2+6*V2*X*R+(V2*E+r1+52*up(X*R**3))**2/nu
    R=search(Yprev,10**14,in2);assert R>=Yprev and in2(R)
    Y=min(R,Yfull)
    def in3(T):
        lhs=nu*max(T**4/Y**2,T**3/X)
        rhs=(8*alpha+338*up(Y*T))*T**2+(12*V2*Y+8*V3*X)*T+(V3*E+r2)**2/nu
        return lhs>rhs
    R3=search(Wprev,10**13,in3);assert R3>=Wprev and in3(R3)
    W=min(R3,Wfull)
    # Both original whole-slab certified bounds and the stricter local
    # barrier are valid; intersect certified tubes, no historical reset.
    Yprev,Wprev=Y,W
    moments=[interval(v,l,h) for v in (U,Z,A,B)]
    hi=[max(Q(0),v[1]) for v in moments]
    n=[up(x) for x in hi]
    # Exact center support limits all moment cross terms to true low error;
    # all unknown high tail enters nonnegatively through error norm square.
    radii=[E,X,Y,W];cross=[E,X,min(K*X,Y),min(K*K*X,K*Y,W)]
    delta=[2*v*c+r*r for v,c,r in zip(n,cross,radii)]
    ut,zt,at,bt=[x+y for x,y in zip(hi,delta)]
    du,dz,da,db=delta
    dg1=hi[2]*du+hi[0]*da+2*hi[1]*dz+du*da+dz*dz
    dg2=hi[3]*du+hi[0]*db+hi[2]*dz+hi[1]*da+du*db+dz*da
    G1=interval(g1,l,h);G2=interval(g2,l,h)
    Piv=interval(P,l,h);GAiv=interval(GA,l,h)
    # Center signed global cubic differences: full transport cancels.
    # |delta P| <= Z_u ||De||inf + ||Dv||inf X(sqrt(Z_u)+sqrt(Z_v))
    # |delta GA|<=3A_u ||De||inf +3||Dv||inf Y(sqrt(A_u)+sqrt(A_v))
    einf=13*up(Y*W);V1=pol(d['M0l1'][1],h)
    dP=zt*einf+V1*X*(up(zt)+n[1])
    dGA=3*at*einf+3*V1*Y*(up(at)+n[2])
    # Gram coefficients nonnegative for true spectral measure, but retain
    # center product cancellations in exact Gamma polynomial first.
    absmax=lambda iv:max(map(abs,iv))
    defect=2*((max(Q(0),G1[1])+dg1)*dGA+(max(Q(0),G2[1])+dg2)*dP+
                    dg1*absmax(GAiv)+dg2*absmax(Piv))
    center=interval(Gamma,l,h);true=[center[0]-defect,center[1]+defect]
    sign='positive' if true[0]>0 else ('negative' if true[1]<0 else 'undecided')
    results.append(dict(index=k,start=l,end=h,dependency=row['row_hash'],
        error_radii=[E,X,Y,W],center_moments=moments,center_P=Piv,center_GA=GAiv,
        center_Gamma=center,delta_moments=delta,delta_P=dP,delta_GA=dGA,
        delta_Gram1=dg1,delta_Gram2=dg2,Gamma_defect=defect,true_Gamma=true,sign=sign))
    print('GAMMA_SIGN',k,float(l),float(h),sign,float(true[0]),float(true[1]),flush=True)
counts={s:sum(r['sign']==s for r in results) for s in ('positive','negative','undecided')}
print('GAMMA_CERTIFICATE_FINAL',counts,flush=True)
json.dump(enc(dict(scope='original periodic first P4 segment, no R3 claim',checkpoint_payload=payload,
    center_hash=old['center_input_hash'],coefficient_hashes=now['coeff_hashes'],residual_hashes=now['residual_hashes'],
    polynomial=dict(U=U,Z=Z,A=A,B=B,P=P,GA=GA,G1=g1,G2=g2,Gamma=Gamma),
    support=K,residual_support=Kr,intervals=results,counts=counts)),
    open(sys.argv[3],'w'),sort_keys=True,separators=(',',':'))
