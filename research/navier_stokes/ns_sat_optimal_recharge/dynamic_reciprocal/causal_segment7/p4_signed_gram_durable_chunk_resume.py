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
from original_axial_adaptive_h1_recenter import recenter,ComputeLimit
import resource,time,os,argparse
import original_axial_gmp_segmented_resume_h1 as segmod
import original_axial_gmp_streamed_resume_h1 as stream
from p4_signed_streamed_reconstruct import signed_streamed_retained_build,preflight_signed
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
def muliv(a,b):
    if a is None or b is None:return None
    vals=[x*y for x in a for y in b];return [min(vals),max(vals)]
def diviv(a,b):
    if a is None or b is None or b[0]<=0:return None
    return muliv(a,[1/b[1],1/b[0]])
def subiv(a,b):
    if a is None or b is None:return None
    return [a[0]-b[1],a[1]-b[0]]
ap=argparse.ArgumentParser()
ap.add_argument('--checkpoint',required=True);ap.add_argument('--chain',required=True)
ap.add_argument('--start',type=int,required=True);ap.add_argument('--end',type=int,required=True)
ap.add_argument('--anchor',required=True);ap.add_argument('--prior',default='')
ap.add_argument('--prefix',required=True);ap.add_argument('--deadline',type=int,default=1500)
args=ap.parse_args();assert 3<=args.start<args.end<=32
checkpoint=json.load(open(args.checkpoint));payload=checkpoint.pop('payload_sha256');assert digest(checkpoint)==payload
state=decode(checkpoint['accepted_state']);segs=state['segments']
chain=json.load(open(args.chain));assert chain['checkpoint_payload']==payload and len(chain['rows'])==1884
nu=Q(1,1000);step=Q(1,10000)
def check_meta(now,d):
    for key in now:
        if key not in ('packed_stats','packed_meta','backend'):
            assert key in d and now[key]==d[key], ('original mismatch',key)
def rec(u,v,i):
    old=segs[i];h=old['end']-old['start']
    assert hash_map(u)==old['center_input_hash']
    end=coeffsum([(*a,h**j) for j,a in enumerate(v)]);verify(end)
    new,info=recenter(end,len(end[1]),support(end),state['jump_rate']*h)
    assert info==old['change'] and hash_map(new)==(segs[i+1]['center_input_hash'] if i+1<len(segs) else checkpoint['center_hash'])
    return new,info
# Independently benchmark the signed streaming contractions; original coefficient
# and all residual hashes/metadata must match forced and unforced P3 fixtures.
segmod.preflight();preflight_signed()
segmod.packed.packed_raw=segmod.segmented;durable.packed_raw=segmod.segmented
durable.whole_raw=segmod.whole_guarded
segmod.deadline=time.monotonic()+args.deadline
t0=time.monotonic()
offset0=int(segs[args.start]['start']/step);row0=chain['rows'][offset0]
Yprev,Wprev=map(Q,row0['input_bounds'][2:])
if args.anchor=='derive_first_three':
    assert args.start==3 and args.prior
    prior=json.load(open(args.prior));assert prior['checkpoint_payload']==payload and prior['counts']['positive']==300
    u0=initial()
    # Necessary one-time center-map-only reconstruction; do NOT repeat signed
    # audit of the already verified 300 microintervals.
    for i in range(3):
        old=segs[i];d=old['data']
        if i==0:v,now=packed.build(4,u0,state['packed_scalar_cap'])
        else:v,now=stream.streamed_retained_build(4,u0,d['threshold'],state['packed_scalar_cap'],state['enrich'],d['force_tail'])
        check_meta(now,d);u0,info=rec(u0,v,i)
        print('ANCHOR_RECONSTRUCTION_EXACT_PASS',i,info['new_hash'],flush=True)
    Yprev=min(Yprev,Q(prior['proofs'][-1]['postjump_Y']));Wprev=min(Wprev,Q(prior['proofs'][-1]['postjump_W']))
else:
    anchor=json.load(open(args.anchor));d=anchor.pop('payload_sha256');assert digest(anchor)==d
    u0=(int(anchor['denominator']),{tuple(k):tuple(int(z) for z in v) for k,v in anchor['coefficients']});verify(u0)
    assert hash_map(u0)==anchor['center_hash']==segs[args.start]['center_input_hash']
    assert Q(anchor['t'])==segs[args.start]['start']
    if anchor['schema']=='drnas-rational-carry-v1':
        assert anchor['accepted_count']==args.start
        assert Q(anchor['E'])==Q(row0['input_bounds'][0]) and Q(anchor['X'])==Q(row0['input_bounds'][1])
    else:
        assert anchor['schema']=='drnas-signed-audit-anchor-v1' and anchor['checkpoint_payload']==payload
        assert anchor['segment_next']==args.start and args.prior
        prior=json.load(open(args.prior))
        assert prior['checkpoint_payload']==payload and prior['next_segment']==args.start
        proof=prior['proofs'][-1]
        assert proof['recentered_hash']==anchor['center_hash'] and Q(proof['end'])==Q(anchor['t'])
        assert Q(proof['postjump_Y'])==Q(anchor['Y']) and Q(proof['postjump_W'])==Q(anchor['W'])
        assert prior['intervals'][-1]['dependency']==chain['rows'][offset0-1]['row_hash']
        assert Q(prior['intervals'][-1]['end'])==Q(anchor['t'])
        print('PRIOR_SIGNED_CHUNK_CARRY_EXACT_PASS',args.start,prior['intervals'][-1]['dependency'],flush=True)
        Yprev=min(Yprev,Q(anchor['Y']));Wprev=min(Wprev,Q(anchor['W']))
print('SIGNED_CHUNK_ANCHOR_VERIFIED',args.start,hash_map(u0),str(Yprev),str(Wprev),flush=True)
results=[];proofs=[];next_i=args.start
def save(now_t,next_idx,u):
    den,co=u
    anchor=dict(schema='drnas-signed-audit-anchor-v1',checkpoint_payload=payload,segment_next=next_idx,t=str(now_t),
        center_hash=hash_map(u),denominator=str(den),coefficients=[[list(k),[str(z) for z in v]] for k,v in sorted(co.items())],
        Y=str(Yprev),W=str(Wprev))
    anchor['payload_sha256']=digest(anchor)
    durable.atomic_json(args.prefix+'.anchor.json',anchor)
    durable.atomic_json(args.prefix+'.signed.json',enc(dict(scope='same original periodic P4 centers, no R3 claim',
        checkpoint_payload=payload,start_segment=args.start,next_segment=next_idx,proofs=proofs,intervals=results,
        counts={s:sum(r['sign']==s for r in results) for s in ('positive','negative','undecided')})))
save(segs[args.start]['start'],args.start,u0)
for i in range(args.start,args.end):
    old=segs[i];d=old['data'];start=old['start'];duration=old['end']-start;offset=int(start/step)
    assert hash_map(u0)==old['center_input_hash'] and d['degree']==4
    if time.monotonic()-t0>=args.deadline:break
    try:
        a,now,P,GA,RP,RGA=signed_streamed_retained_build(4,u0,d['threshold'],state['packed_scalar_cap'],state['enrich'],d['force_tail'])
    except ComputeLimit as ex:
        print('SIGNED_CHUNK_RESOURCE_STOP',i,str(ex),flush=True);break
    check_meta(now,d)
    assert now['residual_hashes']==d['residual_hashes']
    exact_hashes=[hash_map(v) for v in a]
    U,Z,A,B=map(trim,norm_polynomials(a))
    P=trim(P);GA=trim(GA)
    assert P==addp(addp(scale_p(diff(Z),Q(1,2)),scale_p(A,nu)),RP,Q(-1))
    assert GA==addp(addp(scale_p(diff(A),Q(1,2)),scale_p(B,nu)),RGA,Q(-1))
    g1=addp(mult(U,A),mult(Z,Z),Q(-1));g2=addp(mult(U,B),mult(Z,A),Q(-1))
    Gamma=scale_p(addp(mult(g1,GA),mult(g2,P),Q(-1)),Q(2))
    K=2*max(support(v) for v in a);Kr=2*max(d['residual_supports'])
    if any(d['tail_remainder_coeff']):Kr=max(Kr,2*K)
    print('SIGNED_POLYNOMIAL_EXACT_PASS',i,'center',old['center_input_hash'],'hashes',exact_hashes,flush=True)
    counts={'positive':0,'negative':0,'undecided':0}; localrows=[]
    for k,row in enumerate(chain['rows'][offset:offset+old['steps']]):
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
        entry=dict(index=offset+k,segment=i,start=l+start,end=h+start,dependency=row['row_hash'],
            actual_center_error_radii=[E,X,Y,W],error_radii=[Ep,Xp,Yp,Wp],
            center_moments=moments,center_P=Piv,center_GA=GAiv,center_Gamma=center,
            delta_moments=delta,delta_P=dP,delta_GA=dGA,delta_Gram1=dg1,delta_Gram2=dg2,Gamma_defect=defect,
            true_Gamma=true,sign=sign)
        true_mom=[[max(Q(0),v[0]-dlt),v[1]+dlt] for v,dlt in zip(moments,delta)]
        Ptrue=[Piv[0]-dP,Piv[1]+dP];GAtrue=[GAiv[0]-dGA,GAiv[1]+dGA]
        Gtrue=[max(Q(0),G1[0]-dg1),G1[1]+dg1];Ftrue=[max(Q(0),G2[0]-dg2),G2[1]+dg2]
        Uiv,Ziv,Aiv,Biv=true_mom
        m=diviv(Aiv,Ziv);c=diviv(Ziv,Uiv);Delta=subiv(m,c)
        V=subiv(diviv(Biv,Aiv),m);ell=diviv(Ftrue,Gtrue)
        C_N=subiv(diviv(GAtrue,Aiv),diviv(Ptrue,Ziv))
        ellP=muliv(ell,Ptrue) if ell is not None else None
        S_o_A=diviv(true,muliv([Q(2),Q(2)],muliv(Aiv,Gtrue)))
        entry.update(true_moments=true_mom,true_P=Ptrue,true_GA=GAtrue,true_G=Gtrue,true_F=Ftrue,
                     m=m,c=c,Delta=Delta,V=V,ell=ell,ellP=ellP,C_N=C_N,S_o_over_A=S_o_A)
        localrows.append(entry);results.append(entry);counts[sign]+=1
        print('GAMMA_SIGN',offset+k,float(l+start),float(h+start),sign,float(true[0]),float(true[1]),flush=True)
    new,info=rec(u0,a,i)
    last=chain['rows'][offset+old['steps']-1];rj=last['recenter']
    Yprev=min(Yprev+Q(rj['J2_upper']),Q(last['output_bounds'][2]))
    Wprev=min(Wprev+Q(rj['J3_upper']),Q(last['output_bounds'][3]))
    proof=dict(segment=i,start=start,end=start+duration,center_hash=old['center_input_hash'],
        recentered_hash=info['new_hash'],coefficient_hashes=exact_hashes,residual_hashes=d['residual_hashes'],
        polynomial=dict(U=U,Z=Z,A=A,B=B,P=P,GA=GA,G=g1,F=g2,Gamma=Gamma),
        tail_remainder_coeff=d['tail_remainder_coeff'],support=K,residual_support=Kr,
        min_Gamma=min(r['true_Gamma'][0] for r in localrows),max_Gamma=max(r['true_Gamma'][1] for r in localrows),counts=counts,
        postjump_Y=Yprev,postjump_W=Wprev)
    proofs.append(proof);u0=new;next_i=i+1
    save(old['end'],next_i,u0)
    print('SIGNED_CHUNK_SEGMENT_ACCEPTED',i,counts,float(proof['min_Gamma']),float(proof['max_Gamma']),hash_map(u0),flush=True)
print('SIGNED_CHUNK_FINAL',args.start,next_i,len(results),hash_map(u0),flush=True)
