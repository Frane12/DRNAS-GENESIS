#!/usr/bin/env python3
"""Read-only exact reconstruction of original first three P4 centers (t=0..0.03).
Preserve common Gram numerator Gamma=2[(U A-Z^2) GA-(U B-Z A)P]
before division. Normalized periodic raw U,Z,A,B derivative squares.
No new physical trajectory, no full-history convolution replay, no R3 claim.
"""
import json,sys,inspect,hashlib,math
from fractions import Fraction as Q
import original_axial_gmp_packed_h1 as packed
import original_axial_gmp_durable_checkpoint_h1 as durable
from original_axial_adaptive_h1_recenter import recenter
import resource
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
state=decode(checkpoint['accepted_state']);segs=state['segments']
chain=json.load(open(sys.argv[2]));assert chain['checkpoint_payload']==payload and len(chain['rows'])==1884
prior=json.load(open(sys.argv[3]));assert prior['checkpoint_payload']==payload and prior['counts']['positive']==100
# Original builders, only read-only extra outputs; same generated coefficients,
# actual residual source and packed/convolution operations.
src=inspect.getsource(packed.build)
assert src.count('    rs=[]')==1 and src.count('        ops=[(*N(n),Q(-1))]')==1 and src.count('    return a,data')==1
src=src.replace('    rs=[]','    rs=[]; Ns=[]').replace('        ops=[(*N(n),Q(-1))]','        nn=N(n); Ns.append(nn); ops=[(*nn,Q(-1))]').replace('    return a,data','    return a,data,rs,Ns')
scope=dict(vars(packed));exec(src,scope)
full=scope['build']
src=inspect.getsource(durable.retained_build)
assert src.count('    return v,data')==1
src=src.replace('    return v,data','    return v,data,residues,[projection(n) for n in nr]')
scope=dict(vars(durable));exec(src,scope)
retain=scope['retained_build']
nu=Q(1,1000);u0=initial();assert hash_map(u0)==checkpoint['initial_hash']
Yprev=Wprev=Q(0);results=[];proofs=[]
for i in range(3):
    old=segs[i];d=old['data'];start=old['start'];duration=old['end']-start
    assert start==Q(i,100) and duration==Q(1,100) and old['steps']==100
    assert d['degree']==4 and hash_map(u0)==old['center_input_hash']
    if i==0:
        a,now,rs,Ns=full(4,u0,state['packed_scalar_cap'])
        assert d['mode']=='full_no_spatial_truncation'
    else:
        a,now,rs,Ns=retain(4,u0,d['threshold'],state['packed_scalar_cap'],state['enrich'],d['force_tail'])
        assert d['mode']=='retained_heat_tail'
    # Every old deterministic field actually produced by this builder matches.
    for key in now:
        if key not in ('packed_stats','packed_meta','backend'):
            assert key in d and now[key]==d[key], ('original mismatch',i,key)
    exact_hashes=[hash_map(v) for v in a]
    assert [hash_map(r) for r in rs]==d['residual_hashes']
    print('ORIGINAL_CENTER_HASHES_EXACT_PASS',i,old['center_input_hash'],exact_hashes,d['residual_hashes'],flush=True)
    # Stored retained-center residual omits the known tail polynomial
    # truncation defect. For a signed identity on *the polynomial* construct
    # its complete projected residual directly from the exact N coefficients.
    rp=[]
    for n in range(9):
        ops=[(*Ns[n],Q(-1))]
        if n<=4:ops.append((*diffusion(a[n]),Q(-1)))
        if n<4:ops.append((*a[n+1],Q(n+1)))
        rr=coeffsum(ops);verify(rr);rp.append(rr)
    if not any(d['tail_remainder_coeff']):
        assert [hash_map(r) for r in rp]==d['residual_hashes']
    U,Z,A,B=map(trim,norm_polynomials(a))
    P=addp(addp(scale_p(diff(Z),Q(1,2)),scale_p(A,nu)),dot_poly(a,rp,1),Q(-1))
    GA=addp(addp(scale_p(diff(A),Q(1,2)),scale_p(B,nu)),dot_poly(a,rp,2),Q(-1))
    assert P==dot_poly(a,Ns,1) and GA==dot_poly(a,Ns,2)
    g1=addp(mult(U,A),mult(Z,Z),Q(-1));g2=addp(mult(U,B),mult(Z,A),Q(-1))
    Gamma=scale_p(addp(mult(g1,GA),mult(g2,P),Q(-1)),Q(2))
    K=2*max(support(v) for v in a);Kr=2*max(d['residual_supports'])
    if any(d['tail_remainder_coeff']):Kr=max(Kr,2*K)
    print('SIGNED_POLYNOMIAL_IDENTITIES_EXACT_PASS',i,'center start',*[str(x[0]) for x in (P,GA,Gamma)],flush=True)
    counts={'positive':0,'negative':0,'undecided':0}; localrows=[]
    for k,row in enumerate(chain['rows'][100*i:100*(i+1)]):
        assert row['segment']==i and row['local_index']==k
        l,h=Q(row['start'])-start,Q(row['end'])-start
        E,X,Yfull,Wfull=map(Q,row['within_bounds']);assert h-l==Q(1,10000) and X>0
        d0,d1,d2=[q*h**5 for q in d['tail_remainder_coeff']]
        M0,M1,M2=[pol(z,h) for z in d['M0l1']]
        alpha=pol(d['M1'],h)+d1;V2=pol(d['M2'],h)+d2
        r1=pol(d['R1'],h)+d1*M1+d0*M2+M1*d1+M0*d2+d1*d1+d0*d2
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
        # True error to actual thermal center remains continuous inside each
        # segment. Bound difference to exact polynomial by known heat remainder.
        Yprev,Wprev=Y,W
        Ep,Xp,Yp,Wp=E+d0,X+d1,Y+d2,W+K*d2
        moments=[interval(v,l,h) for v in (U,Z,A,B)]
        hi=[max(Q(0),v[1]) for v in moments];n=[up(x) for x in hi]
        radii=[Ep,Xp,Yp,Wp];cross=[Ep,Xp,min(K*Xp,Yp),min(K*K*Xp,K*Yp,Wp)]
        delta=[2*v*c+r*r for v,c,r in zip(n,cross,radii)]
        ut,zt,at,bt=[x+y for x,y in zip(hi,delta)];du,dz,da,db=delta
        dg1=hi[2]*du+hi[0]*da+2*hi[1]*dz+du*da+dz*dz
        dg2=hi[3]*du+hi[0]*db+hi[2]*dz+hi[1]*da+du*db+dz*da
        G1=interval(g1,l,h);G2=interval(g2,l,h);Piv=interval(P,l,h);GAiv=interval(GA,l,h)
        einf=13*up(Yp*Wp);V1=M1
        dP=zt*einf+V1*Xp*(up(zt)+n[1]);dGA=3*at*einf+3*V1*Yp*(up(at)+n[2])
        absmax=lambda iv:max(map(abs,iv))
        defect=2*((max(Q(0),G1[1])+dg1)*dGA+(max(Q(0),G2[1])+dg2)*dP+
                    dg1*absmax(GAiv)+dg2*absmax(Piv))
        center=interval(Gamma,l,h);true=[center[0]-defect,center[1]+defect]
        sign='positive' if true[0]>0 else ('negative' if true[1]<0 else 'undecided')
        entry=dict(index=100*i+k,segment=i,start=l+start,end=h+start,dependency=row['row_hash'],
            actual_center_error_radii=[E,X,Y,W],error_radii=[Ep,Xp,Yp,Wp],
            center_moments=moments,center_P=Piv,center_GA=GAiv,center_Gamma=center,
            delta_moments=delta,delta_P=dP,delta_GA=dGA,delta_Gram1=dg1,delta_Gram2=dg2,Gamma_defect=defect,
            true_Gamma=true,sign=sign)
        if i==0:
            # First archived 100 signs and actual rational intervals must
            # reproduce exactly before any new claim.
            for key in prior['intervals'][k]:
                assert key in entry and enc(entry[key])==prior['intervals'][k][key],('first prefix mismatch',key,k)
        localrows.append(entry);results.append(entry);counts[sign]+=1
        print('GAMMA_SIGN',100*i+k,float(l+start),float(h+start),sign,float(true[0]),float(true[1]),flush=True)
    # Reconstruct the *actual* accepted next exact center, no new choice.
    end=coeffsum([(*v,duration**j) for j,v in enumerate(a)]);verify(end)
    new,info=recenter(end,len(end[1]),support(end),state['jump_rate']*duration)
    assert info==old['change'] and hash_map(new)==segs[i+1]['center_input_hash']
    # Previous chain's finite-spectral center jump already includes thermal remainder.
    last=chain['rows'][100*(i+1)-1];rj=last['recenter']
    Yprev=Yprev+Q(rj['J2_upper']);Wprev=Wprev+Q(rj['J3_upper'])
    # Intersect with accepted original global postjump high norm bounds, no reset.
    Yprev=min(Yprev,Q(last['output_bounds'][2]));Wprev=min(Wprev,Q(last['output_bounds'][3]))
    print('RECENTER_HASH_AND_JUMP_EXACT_PASS',i,old['change']['new_hash'],str(Yprev),str(Wprev),flush=True)
    proof=dict(segment=i,start=start,end=start+duration,center_hash=old['center_input_hash'],
        recentered_hash=old['change']['new_hash'],coefficient_hashes=exact_hashes,residual_hashes=d['residual_hashes'],
        polynomial=dict(U=U,Z=Z,A=A,B=B,P=P,GA=GA,G1=g1,G2=g2,Gamma=Gamma),
        tail_remainder_coeff=d['tail_remainder_coeff'],support=K,residual_support=Kr,
        min_Gamma=min(r['true_Gamma'][0] for r in localrows),max_Gamma=max(r['true_Gamma'][1] for r in localrows),counts=counts,
        postjump_Y=Yprev,postjump_W=Wprev)
    proofs.append(proof);u0=new
    rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    assert rss<3500000,('memory guard',rss)
    print('SIGNED_SEGMENT_COMPLETE',i,counts,float(proof['min_Gamma']),float(proof['max_Gamma']),rss,flush=True)
counts={s:sum(r['sign']==s for r in results) for s in ('positive','negative','undecided')}
print('GAMMA_CERTIFICATE_FINAL',counts,flush=True)
json.dump(enc(dict(scope='same original periodic P4 centers to .03; no R3 claim',checkpoint_payload=payload,
    first100_exact_prefix=True,proofs=proofs,intervals=results,counts=counts)),open(sys.argv[4],'w'),sort_keys=True,separators=(',',':'))
