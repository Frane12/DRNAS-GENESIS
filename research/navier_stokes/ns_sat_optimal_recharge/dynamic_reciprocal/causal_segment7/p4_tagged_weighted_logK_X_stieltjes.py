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
# True initial moments from existing exact certificate. U=||u||²,
# Z=||Du||², A=||D²u||²; X=M/Z0 and actual record M=Z.
U0,Z0,A0,B0=oldq['initial_moments']
assert (U0,Z0,A0,B0)==(Q(99,16),Q(137,16),Q(219,16),Q(401,16))
K0=U0*A0/Z0**2
Ue,Ze,Ae,Be=map(qv,tail['endpoint_moment_intervals'])
Kend=div(mul(Ue,Ae),(Ze[0]**2,Ze[1]**2))
Xend=sc(Ze,1/Z0)
assert Xend[0]>1 and Kend[0]>1
# Exact integral of dX/X² from actual monotone X: 1/X(0)-1/X(end).
unit=(Q(1),Q(1))
record_base_endpoint=sc(sub(unit,div(unit,Xend)),2)
allrows=oldq['rows']+[tail]
result={}
for key in ('1/2','1'):
    kap=Q(key);rows=[]
    fields=('source_direct','record_base_direct','record_log','record_total_direct','rate_direct','rate_positive','rate_negative_magnitude','L_increase_over_X')
    totals={k:(Q(0),Q(0)) for k in fields}
    counts={k:0 for k in ('positive','negative','zero','undecided')}
    for i,r in enumerate(allrows):
        a,b=Q(r['start']),Q(r['end']);h=b-a
        assert h==(Q(1,10000) if i<2273 else Q(1,40000))
        K=qv(r['bessel']['Krec']);assert K[0]>kap
        L=logiv(sc(K,1/kap));assert L[0]>0
        # Here M=Z exactly; old Q row "M" is a tightened Z enclosure.
        M=qv(r['M']);X=sc(M,1/Z0)
        mu=inter(qv(r['bessel']['mu']),div(qv(r['Zprime']),M));assert mu[0]>0
        logUQ=qv(r['logUQ_t'])
        # 2(n-nu*j)=(log UA)' = (log UQ)' + (5/3)(log Z)'
        source=div(add(logUQ,sc(mu,Q(5,3))),X)
        rx=div(mu,X)
        record_base=sc(rx,2);record_log=mul(L,rx)
        record_total=mul(add((Q(2),Q(2)),L),rx)
        record_total=inter(record_total,add(record_base,record_log))
        # Direct derivative, using logK=logUQ - (1/3)logZ
        rate=div(sub(logUQ,mul(add((Q(1,3),Q(1,3)),L),mu)),X)
        rate=inter(rate,sub(source,record_total))
        Linc=div(sub(logUQ,sc(mu,Q(1,3))),X)
        inc=dict(source_direct=sc(source,h),record_base_direct=sc(record_base,h),record_log=sc(record_log,h),
            record_total_direct=sc(record_total,h),rate_direct=sc(rate,h),rate_positive=sc(plus(rate),h),rate_negative_magnitude=sc(minus(rate),h),
            L_increase_over_X=sc(Linc,h))
        for k,v in inc.items():totals[k]=add(totals[k],v)
        counts[sig(rate)]+=1
        rows.append(dict(kind='original_fixed_grid' if i<2273 else 'tagged_variable_h',fixed_index=i if i<2273 else None,
            dependency=r['dependency'],start=a,end=b,width=h,K=K,L=L,X=X,mu=mu,logUQ_t=logUQ,
            source=source,record_base=record_base,record_log=record_log,record_total=record_total,rate=rate,rate_sign=sig(rate),integrals=inc))
    assert len(rows)==2274
    # Prior certified cumulative signed n and nu JE/A totals plus exactly
    # one tagged true-h addition. These are alternative K thresholds, never
    # sum across thresholds. nu j appears subtractively exactly once.
    gate=tagged['signed']['gates'][key]
    prev=oldsign['combined_totals'][key]
    full=gate['combined_totals_including_tagged']
    for name in ('n_over_X','nu_JE_over_A_over_X'):
        old=qv(prev[name]['signed_tight']);inc=qv(gate['tagged_increment'][name]['signed_tight'])
        assert inter(qv(full[name]['signed_tight']),add(old,inc))==qv(full[name]['signed_tight'])
    n=qv(full['n_over_X']['signed_tight']);nu_j=qv(full['nu_JE_over_A_over_X']['signed_tight'])
    source_signed_ledger=sc(sub(n,nu_j),2)
    source=inter(source_signed_ledger,totals['source_direct'])
    record_base=inter(record_base_endpoint,totals['record_base_direct'])
    record_total=inter(add(record_base,totals['record_log']),totals['record_total_direct'])
    endpoint0=logiv((K0/kap,K0/kap))
    endpoint1=div(logiv(sc(Kend,1/kap)),Xend)
    endpoint_difference=sub(endpoint1,endpoint0)
    integral=inter(totals['rate_direct'],sub(source,record_total))
    integral=inter(integral,sub(totals['rate_positive'],totals['rate_negative_magnitude']))
    integral=inter(integral,endpoint_difference)
    L_over_X_increment=inter(totals['L_increase_over_X'],sub(source,record_base))
    result[key]=dict(threshold=kap,all_active=True,counts=counts,rows=rows,totals=totals,
        old_signed_n_over_X=qv(prev['n_over_X']['signed_tight']),tagged_n_over_X=qv(gate['tagged_increment']['n_over_X']['signed_tight']),
        full_signed_n_over_X=n,full_signed_nu_j_over_X=nu_j,source_signed_ledger=source_signed_ledger,source_tight=source,
        record_base_endpoint=record_base_endpoint,record_base_tight=record_base,record_total_tight=record_total,
        endpoint0=endpoint0,endpoint1=endpoint1,endpoint_difference=endpoint_difference,
        weighted_logK_over_X_signed_integral_tight=integral,weighted_logK_over_X_positive_variation=totals['rate_positive'],
        weighted_logK_over_X_negative_magnitude=totals['rate_negative_magnitude'],L_increase_over_X_tight=L_over_X_increment)
# Derivative audit: exact integrated endpoint telescope in the old P4
# enstrophy clock ds=Z dt. No unsupported pointwise derivative inference.
W0=qv(oldq['rows'][0]['W']);Wend=qv(tail['W']);WJ0=qv(oldq['rows'][0]['WJ']);WJend=qv(tail['WJ'])
derivative=dict(clock='ds=Z dt',W_at_initial=W0,W_at_tagged_endpoint=Wend,WJ_at_initial=WJ0,WJ_at_tagged_endpoint=WJend,
    integral_W_s_ds=sub(Wend,W0),integral_WJ_s_ds=sub(WJend,WJ0),
    pointwise_W_s_status='NOT_CERTIFIED: exact signed Pprime, GAprime and Bprime absent',
    pointwise_WJ_s_status='NOT_CERTIFIED: exact signed Pprime and GAprime absent; Bprime cancels',
    W_formula='W_s=qprime/Z^2-q*Zprime/Z^3; q=(log Q)prime',
    WJ_formula='WJ_s=fprime/Z^2-f*Zprime/Z^3; f=q+2nu(j-c)=2(GA/A-(5/3)(P/Z)+nu[(5/3)m-3c+c^2/m])',
    note='Finite classical periodic trajectory, signed integrated derivative via endpoints. No assertion on pointwise signs or full positive variation of W_s/WJ_s.')
out=dict(scope='same periodic P4 history; exact weighted logK/X AC Stieltjes telescope, no extra JE cost, no R3 claim',
    original_fixed_grid_count=2273,tagged_interval_count=1,fixed_parent_terminal=fixed_terminal,tagged_audit_payload=tag_payload,
    true_final_time=Q(9093,40000),K0=K0,Kend=Kend,Xend=Xend,
    formula='d(L/X)=2 chi_K (n-nu j) dt/X -(2 chi_K+L) dX/X^2; chi_K=1 and M=Z on all proved actual rows',
    results=result,W_WJ_derivatives=derivative)
raw=enc(out);raw['audit_payload_sha256']=canonical(raw)
Path('p4_tagged_weighted_logK_X_stieltjes.json').write_text(json.dumps(raw,sort_keys=True,separators=(',',':')))
def preview(v):
    if isinstance(v,Q):return float(v)
    if isinstance(v,dict):return {k:preview(x) for k,x in v.items()}
    if isinstance(v,(tuple,list)):return list(map(preview,v))
    return v
print('TAGGED_WEIGHTED_LOGK_STIELTJES_PASS',raw['audit_payload_sha256'],json.dumps(preview({k:{k2:v for k2,v in R.items() if k2!='rows'} for k,R in result.items()})),flush=True)
print('TAGGED_W_WJ_DERIVATIVE_SCOPE',json.dumps(preview(derivative)),flush=True)
