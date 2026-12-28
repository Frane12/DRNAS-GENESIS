#!/usr/bin/env python3
"""Exact signed weighted logK/X Stieltjes audit on immutable periodic P4.
No physical reconstruction or new evolution. 2273 original rows plus one
separately tagged true-h interval. Weighted positive/negative variations
derived from actual signed logarithmic rates, not reset histories."""
import json,sys,hashlib
from pathlib import Path
from fractions import Fraction as Q
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
S=10**14
def read(root,name):return json.loads(next(Path(root).rglob(name)).read_text())
def canonical(x):return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def dec(x):
    if isinstance(x,dict):
        if set(x)=={'exact','preview'}:return Q(x['exact'])
        return {k:dec(v) for k,v in x.items()}
    if isinstance(x,list):return [dec(v) for v in x]
    return x
def qv(x):return tuple(Q(v) for v in x)
def enc(x):
    if isinstance(x,Q):return str(x)
    if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)):return [enc(v) for v in x]
    return x
def dn(x):return Q(x.numerator*S//x.denominator,S)
def up(x):return Q(-(-x.numerator*S//x.denominator),S)
def add(a,b):return dn(a[0]+b[0]),up(a[1]+b[1])
def sub(a,b):return add(a,(-b[1],-b[0]))
def mul(a,b):
    v=[x*y for x in a for y in b];return dn(min(v)),up(max(v))
def div(a,b):assert b[0]>0;return mul(a,(1/b[1],1/b[0]))
def sc(a,c):return mul(a,(Q(c),Q(c)))
def inter(a,b):
    c=(max(a[0],b[0]),min(a[1],b[1]));assert c[0]<=c[1],(a,b);return c
def sig(a):return "positive" if a[0]>0 else "negative" if a[1]<0 else "zero" if tuple(a)==(0,0) else "undecided"
def logscalar(x):
    assert x>0
    z=(x-1)/(x+1);q=abs(z);term=z;v=Q(0)
    # Exact rational series with outward remainder. No libm.
    for n in range(64):
        v+=2*term/(2*n+1);term*=z*z
    rem=2*q**129/(129*(1-q*q))
    return dn(v-rem),up(v+rem)
def logiv(a):return logscalar(a[0])[0],logscalar(a[1])[1]
def plus(a):return max(Q(0),a[0]),max(Q(0),a[1])
def minus(a):return max(Q(0),-a[1]),max(Q(0),-a[0])

oldq=dec(read('prior','p4_Q_A_over_Z5third_2273.json'))
oldsign=dec(read('prior','p4_signed_append2273.json'))
chain=read('prior','p4_interval_chain_2273.json')
tagged=read('tagged','p4_tagged_quarter_signed_audit.json')
tag_payload=tagged['audit_payload_sha256'];tt=dict(tagged);tt.pop('audit_payload_sha256');assert canonical(tt)==tag_payload
assert tag_payload=='bcb8b013a902dedbaeb31d685f384a1912e37303d0a0728e90019d8ab96210ed'
fixed_terminal='91d5bbf7cc37b156a0bef22fef68a9b5c46ea70e955779236cc3b2570a4a230f'
assert chain['terminal_hash']==oldq['chain_terminal']==oldsign['chain_terminal']==tagged['fixed_grid_parent_hash']==fixed_terminal
assert chain['checkpoint_payload']==oldq['checkpoint_payload']==oldsign['checkpoint_payload']==tagged['prior_artifacts']['parent_payload']
assert len(chain['rows'])==len(oldq['rows'])==2273 and tagged['fixed_grid_count']==2273 and tagged['tagged_interval_count']==1
assert canonical(tagged['dependency'])==tagged['tagged_dependency_hash']
ph=chain['root_hash']
for i,(row,q) in enumerate(zip(chain['rows'],oldq['rows'])):
    a=dict(row);rh=a.pop('row_hash');assert canonical(a)==rh and row['parent_hash']==ph
    assert row['index']==q['index']==i and q['dependency']==rh and row['segment']==q['segment']
    assert Q(row['start'])==q['start']==Q(i,10000) and Q(row['end'])==q['end']==Q(i+1,10000)
    assert q['record']=='all' and q['Zprime_sign']=='positive' and q['bessel'] is not None
    ph=rh
assert ph==fixed_terminal
tail=tagged['Q_WJ_Bessel']
assert tail['dependency']==tagged['tagged_dependency_hash']
assert Q(tail['start'])==Q(2273,10000) and Q(tail['end'])==Q(9093,40000) and Q(tail['step'])==Q(1,40000)
assert tail['record']=='all' and tail['Zprime_sign']=='positive'
assert all(g['Omega']=='active' for g in tagged['signed']['gates'].values())
assert all(oldsign['combined_gates'][key]['active']==2273 for key in ('1/2','1'))

tag2=read('tagged2','p4_tagged_step2_signed_audit.json')
tag2_payload=tag2['audit_payload_sha256'];tt2=dict(tag2);tt2.pop('audit_payload_sha256');assert canonical(tt2)==tag2_payload
assert tag2_payload=='cc69fa64b275706a58486917c85cee982ba15be24850f34db6590b62f68466c1'
assert tag2['fixed_grid_parent_hash']==fixed_terminal and tag2['fixed_grid_count']==2273 and tag2['tagged_interval_count']==2
assert canonical(tag2['dependency'])==tag2['tagged_dependency_hash']
assert tag2['dependency']['parent_signed_payload']==tag_payload and tag2['dependency']['parent_payload']==tagged['dependency']['extension_payload']
assert tag2['dependency']['parent_signed_dependency']==tagged['tagged_dependency_hash']
tail2=tag2['Q_WJ_Bessel']
assert tail2['dependency']==tag2['tagged_dependency_hash'] and tail2['record']=='all' and tail2['Zprime_sign']=='positive'
assert Q(tail2['start'])==Q(tail['end']) and Q(tail2['end'])==Q(145489,640000) and Q(tail2['step'])==Q(1,640000)
assert all(g['Omega']=='active' for g in tag2['signed']['gates'].values())
U0,Z0,A0,B0=oldq['initial_moments']
assert (U0,Z0,A0,B0)==(Q(99,16),Q(137,16),Q(219,16),Q(401,16))
K0=U0*A0/Z0**2
Ue,Ze,Ae,Be=map(qv,tail2['endpoint_moment_intervals'])
Kend=div(mul(Ue,Ae),(Ze[0]**2,Ze[1]**2))
Xend=sc(Ze,1/Z0)
assert Xend[0]>1 and Kend[0]>1
unit=(Q(1),Q(1))
def psi(K,X):return plus(add(logiv(K),sc(logiv(X),Q(1,3))))
psi0=psi((K0,K0),unit);psie=psi(Kend,Xend)
J0=logiv(add(unit,psi0));Je=logiv(add(unit,psie))
dJ=sub(Je,J0)
allrows=oldq['rows']+[tail,tail2]
fields=('R','j_paid','net','R_positive','R_negative','record_R')
total={k:(Q(0),Q(0)) for k in fields}
rows=[]
for i,r in enumerate(allrows):
    a,b=Q(r['start']),Q(r['end']);h=b-a
    assert h==(Q(1,10000) if i<2273 else Q(1,40000) if i==2273 else Q(1,640000))
    K=qv(r['bessel']['Krec']);assert K[0]>1
    M=qv(r['M']);X=sc(M,1/Z0)
    Psi=psi(K,X);assert Psi[0]>0
    weight=div(unit,add(unit,Psi))
    j=qv(r['JE_t']);assert j[0]>=0
    logUQ=qv(r['logUQ_t'])
    R=inter(mul(M,qv(r['WJ'])),add(logUQ,j))
    # Exact same critical source and already booked viscosity: no new charge.
    # net=R-2nu*j is independently intersected with signed logUQ rate.
    net=inter(sub(R,j),logUQ)
    Rw=mul(R,weight);jw=mul(j,weight);netw=inter(mul(net,weight),sub(Rw,jw))
    rwgt=div(unit,add(unit,logiv(X)))
    inc=dict(R=sc(Rw,h),j_paid=sc(jw,h),net=sc(netw,h),R_positive=sc(plus(Rw),h),R_negative=sc(minus(Rw),h),record_R=sc(mul(R,rwgt),h))
    for k,v in inc.items():total[k]=add(total[k],v)
    rows.append(dict(kind='original_fixed_grid' if i<2273 else 'tagged_variable_h',fixed_index=i if i<2273 else None,
        dependency=r['dependency'],start=a,end=b,width=h,K=K,X=X,Psi=Psi,weight=weight,R=R,j_paid=j,net=net,R_sign=sig(R),critical_integrals=inc))
assert len(rows)==2275
R_direct=total['R'];jpaid=total['j_paid']
net_tight=inter(inter(total['net'],sub(R_direct,jpaid)),dJ)
R_tight=inter(inter(R_direct,add(net_tight,jpaid)),sub(total['R_positive'],total['R_negative']))
deficit=inter(sub(Je,R_tight),sub(J0,jpaid))
# Deficit is an exact ledger identity = J0 - already paid j. Not absorption.
out=dict(scope='same periodic P4 history; exact critical raw R=ZWJ audit; no global or R3 claim',
    original_fixed_grid_count=2273,tagged_interval_count=2,first_tag_payload=tag_payload,second_tag_payload=tag2_payload,true_final_time=Q(145489,640000),
    psi0=psi0,psi_end=psie,J0=J0,Jend=Je,deltaJ=dJ,all_omega_active=True,totals=total,
    integral_raw_R_weighted_tight=R_tight,integral_net_tight=net_tight,integral_paid_j=jpaid,
    deficit_J_minus_R_integral_identity=deficit,rows=rows,
    raw_R_derivative_status='NOT_CERTIFIED: exact pointwise signed GAprime and Pprime absent',
    R_initial=rows[0]['R'],R_final=rows[-1]['R'],integral_Rprime_dt=sub(rows[-1]['R'],rows[0]['R']),
    note='The deficit is an identity with the prior paid viscosity, not a proved dynamic absorption margin. No extra JE debit and no claim of cumulative slowing.')
raw=enc(out);raw['audit_payload_sha256']=canonical(raw)
Path('p4_tagged2_critical_raw_weighted_audit.json').write_text(json.dumps(raw,sort_keys=True,separators=(',',':')))
def preview(v):
    if isinstance(v,Q):return float(v)
    if isinstance(v,dict):return {k:preview(x) for k,x in v.items()}
    if isinstance(v,(tuple,list)):return list(map(preview,v))
    return v
print('TAGGED2_CRITICAL_RAW_PASS',raw['audit_payload_sha256'],json.dumps(preview({k:v for k,v in out.items() if k!='rows'})),flush=True)
