#!/usr/bin/env python3
"""Actual stored P4 moment-polynomial signed source certificate for new centers.
No PDE reconstruction and no endpoint inference. Original accepted polynomial
moment metadata and residual norm/hash ledger, exact H1/H2/H3 affine carry.
P_v = P0 - <Dv,Dr_poly>, GA_v = GA0 - <L v,L r_poly>;
P0=Z'/2+nu*A, GA0=A'/2+nu*B for the exact polynomial center.
Here r_poly=v_t-nu Delta v-N(v,v), and the stored residual polynomial is
r_stored=r_poly+nu Delta(t_p) s^p, so ||D r_poly||<=R1(s)+nu ||D³t_p|| s^p.
Actual heat center differs from polynomial by certified thermal remainders.
G=UA-Z²,F=UB−ZA; common signed center numerator
Gamma_v=2(G GA0−F P0)-2<Dr_poly,(G L−F)Dv>.
Cauchy only AFTER the common contraction:
|delta Gamma_res|<=2||D r_poly|| sqrt(G² B+F² Z−2 G F A).
Apply exact no-C4 cubic perturbation expansion to true error (including tail).
Periodic original trajectory only; no R3 claim; physical D3 untouched.
"""
import json,sys,hashlib,math
from fractions import Fraction as Q
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
def decode(x):
    if isinstance(x,dict):
        if set(x)=={'exact','preview'}:return Q(x['exact'])
        return {k:decode(v) for k,v in x.items()}
    if isinstance(x,list):return [decode(v) for v in x]
    return x
def enc(x):
    if isinstance(x,Q):return str(x)
    if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)):return [enc(v) for v in x]
    return x
def digest(x):return hashlib.sha256(json.dumps(enc(x),sort_keys=True,separators=(',',':')).encode()).hexdigest()
def up(x,d=10**14):
    assert x>=0
    z=-(-x.numerator*d*d//x.denominator); r=math.isqrt(z)
    return Q(r+(r*r<z),d)
def pol(c,t):return sum(x*t**i for i,x in enumerate(c))
def trim(a):
    while len(a)>1 and not a[-1]:a.pop()
    return a
def addp(a,b,f=Q(1)):
    r=[Q(0)]*max(len(a),len(b))
    for k,x in enumerate(a):r[k]+=x
    for k,x in enumerate(b):r[k]+=f*x
    return trim(r)
def mult(a,b):
    r=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):r[i+j]+=x*y
    return trim(r)
def scale(a,f):return trim([x*f for x in a])
def diff(a):return trim([Q(i)*a[i] for i in range(1,len(a))] or [Q(0)])
def interval(poly,l,h):
    lo=hi=Q(0)
    for i,x in enumerate(poly):
        a,b=x*l**i,x*h**i
        lo+=min(a,b);hi+=max(a,b)
    return [lo,hi]
def muliv(a,b):
    if a is None or b is None:return None
    vals=[x*y for x in a for y in b];return [min(vals),max(vals)]
def diviv(a,b):
    if a is None or b is None or b[0]<=0:return None
    return muliv(a,[1/b[1],1/b[0]])
def subiv(a,b):
    if a is None or b is None:return None
    return [a[0]-b[1],a[1]-b[0]]
def sign(iv):
    if iv is None:return 'undecided'
    return 'positive' if iv[0]>0 else ('negative' if iv[1]<0 else 'undecided')
def ceil14(x,d=10**14):return Q(-(-x.numerator*d//x.denominator),d)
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

# Read immutable artifacts only. Separate tagged one-step path; never modify
# or append the fixed-grid JSON. All signed formulas below reuse exact existing
# moment, residual and same-error barriers but with true physical substep.
from pathlib import Path
import copy
def read(root,name):
    return json.loads(next(Path(root).rglob(name)).read_text())
def canonical(obj):
    return hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def ptr(obj):
    data=dict(obj); d=data.pop('payload_sha256'); assert canonical(data)==d; return d
def center_hash(obj):
    sha=hashlib.sha256();sha.update((str(int(obj['denominator']))+'\n').encode())
    modes={tuple(k):tuple(map(int,v)) for k,v in obj['coefficients']}
    assert len(modes)==len(obj['coefficients'])
    for k,v in sorted(modes.items()):
        sha.update((str(k)+':'+','.join(str(x) for x in v)+'\n').encode())
    return sha.hexdigest()
parent=read('parent','resumed_p4_2270_guard.checkpoint.json')
previous=read('previous','extension-state.json')
previousproof=decode(read('previous','extension-proof.json'))
previoussigned_raw=read('previoussigned','p4_tagged_quarter_signed_audit.json')
previoussigned=decode(previoussigned_raw)
extension=read('extension','extension2-state.json')
extproof=decode(read('extension','extension2-proof.json'))
payload=ptr(parent); prevpayload=ptr(previous);newpayload=ptr(extension)
signed_without=dict(previoussigned_raw);prevsignedpayload=signed_without.pop('audit_payload_sha256');assert canonical(signed_without)==prevsignedpayload
assert payload=='182c90966c04b143e10f21c9169d5d25dac304a998130c9a6ff671a8cbe4a54d'
assert prevpayload=='2b886a06f785ffcc42bfc88a90e4609988ec1e4091465c67eefb2ee00471b2e8'
assert prevsignedpayload=='bcb8b013a902dedbaeb31d685f384a1912e37303d0a0728e90019d8ab96210ed'
assert newpayload=='3bebda2a9a9819b05206e883cd8db2255955f856b81c0254d7919d40789eea3b'
assert parent['schema']=='drnas-rational-carry-v1' and parent['accepted_count']==73
assert previous['schema']=='drnas-variable-h-single-extension-state-v1'
assert extension['schema']=='drnas-variable-h-chain-state-v2'
assert previous['parent_payload']==payload==previousproof['parent_payload']==extension['fixed_payload']==extproof['fixed_payload']
assert extension['previous_tagged_payload']==prevpayload==extproof['parent_payload']
assert extension['previous_tagged_signed_payload']==prevsignedpayload==extproof['parent_signed_payload']
assert canonical(previoussigned_raw['dependency'])==previoussigned['tagged_dependency_hash']==extproof['parent_signed_dependency']==extension['previous_tagged_signed_dependency']
assert extension['original_count']==73 and extension['original_microintervals']==2273 and extension['tagged_interval_count']==2
assert extension['initial_hash']==parent['initial_hash']==previous['initial_hash']
assert extension['params']==parent['params']==previous['params']
assert center_hash(parent)==parent['center_hash']==previous['parent_center']==previousproof['parent_center']==extension['fixed_center']
assert center_hash(previous)==previous['center_hash']==previousproof['end_center']=='ba39c1796aba787e3272a964b2e3b439e79733cefb46490ee60fac53d90fa598'
assert center_hash(previous)==extension['previous_tagged_center']==extproof['parent_center']==previoussigned['dependency']['recentered']
assert center_hash(extension)==extension['center_hash']==extproof['end_center']=='b9a51ed2b2d37f01c6609c8aa8fe31d2ee86b3525acceecf36c0bc0adce578b3'
assert previousproof['status']=='accepted separate variable-h step' and previousproof['verified_prefix'] is True
assert extproof['status']=='accepted separate second variable-h step' and extproof['verified_fixed_prefix'] is True and extproof['verified_previous_tagged'] is True
assert extproof['extension_payload']==newpayload
assert previoussigned['fixed_grid_count']==2273 and previoussigned['tagged_interval_count']==1
assert previoussigned['dependency']['parent_payload']==payload and previoussigned['dependency']['extension_payload']==prevpayload
assert previoussigned['Q_WJ_Bessel']['record']=='all' and previoussigned['Q_WJ_Bessel']['Zprime_sign']=='positive'
assert all(x=='positive' for x in previoussigned['signed']['signs'].values())
assert all(x['Omega']=='active' for x in previoussigned['signed']['gates'].values())
rec0=decode(previous['record']);assert rec0==previousproof['record']
rec=decode(extension['record'])
assert rec==extproof['record'] and rec['status']=='accepted_variable_h_recenter'
d=rec['data']; assert d==extproof['data']
start,end=Q(rec['start']),Q(rec['end']); h=Q(rec['local_step'])
fixedstart=Q(parent['t'])
assert fixedstart==Q(2273,10000)==Q(previoussigned['fixed_grid_terminal_time'])==Q(rec0['start'])
assert start==Q(previous['t'])==Q(9093,40000)==Q(previoussigned['tagged_end_time'])==Q(rec0['end'])
assert end==Q(extension['t'])==Q(145489,640000) and h==end-start==Q(1,640000)
assert rec['steps']==1 and rec['segment']==74
assert rec['center_input_hash']==previous['center_hash'] and rec['change']['new_hash']==extension['center_hash']
assert rec['initialE']==Q(previous['E'])==Q(rec0['postjumpE'])==Q(extension['previous_tagged_E'])
assert rec['initialX']==Q(previous['X'])==Q(rec0['postjumpX'])==Q(extension['previous_tagged_X'])
assert rec['postjumpE']==Q(extension['E'])==Q(1743672051,10**15)
assert rec['postjumpX']==Q(extension['X'])==Q(62497291167,10**15)
assert len(extproof['attempts'])==4 and [x['h'] for x in extproof['attempts']]==[Q(1,80000),Q(1,160000),Q(1,320000),h]
assert all(x['first_failure']=='Xn>guard' and not x['guard_pass'] for x in extproof['attempts'][:3])
a=extproof['attempts'][-1];assert a['accepted'] is True and a['guard_pass'] and a['budget_pass']
assert a['rounding_attempts']==rec['attempts'] and len(rec['attempts'])==2
assert rec['attempts'][0]['rounding']['dyadic_bits']==44 and not rec['attempts'][0]['round1_pass']
assert rec['attempts'][1]['rounding']['dyadic_bits']==48 and rec['change']==rec['attempts'][1]['rounding']
assert rec['attempts'][1]['round0_pass'] and rec['attempts'][1]['round1_pass'] and rec['attempts'][1]['post_guard_pass']

# SHA-pinned existing full dependency and signed audit artifact. Rehash every
# fixed-grid dependency row and every segment proof; verify all Q and dynamic
# row ownership and fixed-grid time endpoints, without recomputing old PDE.
chain=read('prior','p4_interval_chain_2273.json')
dyn0=read('prior','p4_dynamic_h23_affine_2273.json')
bar=decode(read('prior','p4_moment_barriers_73.json'))
oldsign=decode(read('prior','p4_signed_append2273.json'))
oldQ=decode(read('prior','p4_Q_A_over_Z5third_2273.json'))
prior_terminal='91d5bbf7cc37b156a0bef22fef68a9b5c46ea70e955779236cc3b2570a4a230f'
assert chain['terminal_hash']==dyn0['chain_terminal']==oldsign['chain_terminal']==oldQ['chain_terminal']==prior_terminal
assert chain['checkpoint_payload']==dyn0['checkpoint_payload']==bar['payload_sha256']==oldsign['checkpoint_payload']==oldQ['checkpoint_payload']==payload
assert len(chain['rows'])==len(dyn0['rows'])==len(oldQ['rows'])==2273 and len(chain['segment_proofs'])==len(bar['segments'])==73
for i,br in enumerate(chain['segment_proofs']):
    x=dict(br); bh=x.pop('proof_hash'); assert canonical(x)==bh and br['segment']==i
ph=chain['root_hash']
for i,(ch,dr,qr) in enumerate(zip(chain['rows'],dyn0['rows'],oldQ['rows'])):
    x=dict(ch); rh=x.pop('row_hash');assert canonical(x)==rh
    assert ch['parent_hash']==ph and ch['index']==dr['index']==qr['index']==i
    assert Q(ch['start'])==Q(dr['start'])==Q(qr['start'])==Q(i,10000)
    assert Q(ch['end'])==Q(dr['end'])==Q(qr['end'])==Q(i+1,10000)
    assert dr['dependency']==qr['dependency']==rh and ch['segment']==dr['segment']==qr['segment']
    assert ch['barrier_proof_hash']==chain['segment_proofs'][ch['segment']]['proof_hash']
    ph=rh
assert ph==prior_terminal and Q(chain['terminal_time'])==fixedstart
assert oldsign['verified_prefix_rows']==2270 and len(oldsign['appended_rows'])==3
for r,ch in zip(oldsign['appended_rows'],chain['rows'][-3:]):
    assert r['dependency']==ch['row_hash'] and r['index']==ch['index'] and Q(r['start'])==Q(ch['start']) and Q(r['end'])==Q(ch['end'])
assert oldsign['all_Gamma_signs']==dict(positive=2273,negative=0,zero=0,undecided=0)
assert all(x['Zprime_sign']=='positive' and x['record']=='all' for x in oldQ['rows'])
assert all(Q(x)>=Q(y) for x,y in zip(chain['terminal_radii'][2:],dyn0['terminal']))
assert list(map(Q,chain['terminal_radii'][:2]))==[Q(parent['E']),Q(parent['X'])]
assert bar['radii'][:2]==[Q(parent['E']),Q(parent['X'])]
print('EXACT_ORIGINAL_2273_PREFIX_PASS',ph,flush=True)

# Crosscheck all tagged predecessor ownership, then use its exact carried
# H²/H³ terminal and prior signed totals, not fixed-grid terminal radii.
assert previoussigned['fixed_grid_parent_hash']==prior_terminal
assert previoussigned['dependency']['start']==str(fixedstart) and previoussigned['dependency']['end']==str(start)
bar0=previoussigned['dependency']['barrier']
q0=previoussigned['Q_WJ_Bessel']
# First tagged signed artifact serializes exact Fraction leaves as strings.
def rationalize(v):
    if isinstance(v,str):return Q(v)
    if isinstance(v,list):return [rationalize(x) for x in v]
    if isinstance(v,dict):return {k:rationalize(x) for k,x in v.items()}
    return v
q0['totals_including_tagged']=rationalize(q0['totals_including_tagged'])
q0['endpoint_moment_intervals']=rationalize(q0['endpoint_moment_intervals'])
assert Q(bar0['E'])==rec0['prejumpE'] and Q(bar0['X'])==rec0['prejumpX']
assert list(map(Q,q0['endpoint_error_radii']))==[Q(previous['E']),Q(previous['X']),Q(bar0['postY']),Q(bar0['postW'])]
assert previoussigned['source']['dependency']==previoussigned['signed']['dependency']==q0['dependency']==previoussigned['tagged_dependency_hash']
print('EXACT_PREVIOUS_TAGGED_SIGNED_PASS',prevsignedpayload,flush=True)
for k in ('1/2','1'):
    oldsign['combined_totals'][k]=rationalize(previoussigned['signed']['gates'][k]['combined_totals_including_tagged'])
oldsign['M_final']=q0['endpoint_moment_intervals'][1]
# Recheck same accepted H1 recurrence and barrier on [0,h], no restart,
# use actual dynamic prefix terminal Y,W rather than zero. Prefix H2/H3
# stationary caps remain recorded independently.
nu=Q(1,1000);pdeg=d['degree']; assert pdeg==4
c0,c1,c2=[x*h**(pdeg+1) for x in d['tail_remainder_coeff']]
m0,m1,m2=[pol(xs,h) for xs in d['M0l1']]
alpha=pol(d['M1'],h)+c1; V2=pol(d['M2'],h)+c2
rem0=c0*m1+m0*c1+c0*c1
rem1=c1*m1+c0*m2+m1*c1+m0*c2+c1*c1+c0*c2
I0=sum(x*h**(i+1)/(i+1) for i,x in enumerate(d['R0']))
I1=sum(x*h**(i+1)/(i+1) for i,x in enumerate(d['R1']))
ceil15=lambda x:Q(-(-x.numerator*10**15//x.denominator),10**15)
E=ceil15((rec['initialE']+I0+h*rem0)/(1-alpha*h))
X=ceil15((rec['initialX']+V2*h*E+I1+h*rem1)/(1-2*alpha*h))
assert 2*alpha*h<1 and E==rec['prejumpE'] and X==rec['prejumpX']
assert X<=Q(extension['params']['guard']) and X-rec['initialX']<=Q(extension['params']['budget'])
assert rec['expJ0']==c0 and rec['expJ1']==c1
assert rec['combinedJ0']==rec['change']['J0']+c0 and rec['combinedJ1']==rec['change']['J1']+c1
assert rec['combinedJ0']<=Q(extension['params']['jump_rate'])*h and rec['combinedJ1']<=Q(extension['params']['jump_rate'])*h
assert rec['change']['unretained']==0 and rec['change']['tail0square']==rec['change']['tail1square']==0
assert ceil15(E+rec['combinedJ0'])==rec['postjumpE'] and ceil15(X+rec['combinedJ1'])==rec['postjumpX']<=Q(extension['params']['guard'])
Kv=2*max(max(map(abs,k)) for k,v in previous['coefficients'])
assert d['mode']=='retained_heat_tail'
Kr=max(max(d['residual_supports']),2*Kv) if c0 or c1 or c2 else max(d['residual_supports'])
r1=pol(d['R1'],h)+rem1; V3=2*Kv*V2; r2=2*Kr*r1
Yprev,Wprev=map(Q,(bar0['postY'],bar0['postW']))
assert Yprev>0 and Wprev>0
def pos2(R):return 6*alpha*R*R+6*V2*X*R+(V2*E+r1+52*up(X*R**3))**2/nu
def stat2(R):return nu*R**4/X**2>pos2(R)
Rs=search_stationary(Yprev,10**14,stat2)
dam0=nu*Yprev**4/X**2
def dyn2(R):return R>=Yprev and (R*R-Yprev*Yprev)/h>max(Q(0),pos2(R)-dam0)
Y,why2=dynamic(Yprev,Rs,10**14,dyn2)
assert (dyn2(Y) if why2=='finite_time' else stat2(Y))
def pos3(T):return (8*alpha+338*up(Y*T))*T*T+(12*V2*Y+8*V3*X)*T+(V3*E+r2)**2/nu
def stat3(T):return nu*max(T**4/Y**2,T**3/X)>pos3(T)
Ts=search_stationary(Wprev,10**13,stat3)
dam3=nu*max(Wprev**4/Y**2,Wprev**3/X)
def dyn3(T):return T>=Wprev and (T*T-Wprev*Wprev)/h>max(Q(0),pos3(T)-dam3)
W,why3=dynamic(Wprev,Ts,10**13,dyn3)
assert (dyn3(W) if why3=='finite_time' else stat3(W))
Kjump=2*max(Kv,rec['change']['K']); postY=ceil14(Y+Kjump*rec['combinedJ1']);postW=ceil14(W+Kjump**2*rec['combinedJ1'])
barrier=dict(inputY=Yprev,inputW=Wprev,Y=Y,W=W,E=E,X=X,postY=postY,postW=postW,methodY=why2,methodW=why3,
    alpha=alpha,V2=V2,V3=V3,r1=r1,r2=r2,Kv=Kv,Kr=Kr,Kjump=Kjump,
    stationaryY=Rs,stationaryW=Ts,dynamic_margin2=(Y*Y-Yprev*Yprev)/h-max(Q(0),pos2(Y)-dam0),
    dynamic_margin3=(W*W-Wprev*Wprev)/h-max(Q(0),pos3(W)-dam3),
    stationary_margin2=nu*Y**4/X**2-pos2(Y),stationary_margin3=nu*max(W**4/Y**2,W**3/X)-pos3(W))
print('TAGGED_H23_PASS',float(Y),float(W),float(postY),float(postW),flush=True)

# Exact signed center polynomial machinery, local range [0,h]; no PDE build.
assert len(d['center_moment_polynomials'])==4 and all(len(z)==2*pdeg+1 for z in d['center_moment_polynomials'])
rem=d['center_moment_tail_remainder_coeff'];assert rem[:3]==d['tail_remainder_coeff']
assert len(rem)==4 and len(d['center_tail_top_derivative_l1mom'])==4
assert len(d['center_coefficient_supports'])==pdeg+1
U,Z,A,B=map(trim,[list(z) for z in d['center_moment_polynomials']])
P0=addp(scale(diff(Z),Q(1,2)),scale(A,nu)); GA0=addp(scale(diff(A),Q(1,2)),scale(B,nu))
G=addp(mult(U,A),mult(Z,Z),-1); Fpair=addp(mult(U,B),mult(Z,A),-1)
Gamma0=scale(addp(mult(G,GA0),mult(Fpair,P0),-1),2)
common=addp(addp(mult(mult(G,G),B),mult(mult(Fpair,Fpair),Z)),mult(mult(G,Fpair),A),-2)
K=2*max(d['center_coefficient_supports'])
radii=[E+rem[0]*h**(pdeg+1),X+rem[1]*h**(pdeg+1),Y+rem[2]*h**(pdeg+1),W+rem[3]*h**(pdeg+1)]
Ep,Xp,Yp,Wp=radii;D_e=13*up(Yp*Wp)
moment=[interval(v,Q(0),h) for v in (U,Z,A,B)];hi=[max(Q(0),v[1]) for v in moment];n=list(map(up,hi))
rp1=pol(d['R1'],h)+nu*d['center_tail_top_derivative_l1mom'][1]*h**pdeg
pv=interval(P0,Q(0),h);gav=interval(GA0,Q(0),h)
rp=n[1]*rp1;rga=n[3]*rp1
Piv=[pv[0]-rp,pv[1]+rp];GAiv=[gav[0]-rga,gav[1]+rga]
common_iv=interval(common,Q(0),h);assert common_iv[1]>=0
residual_Gamma=2*rp1*up(common_iv[1])
gamma0iv=interval(Gamma0,Q(0),h);center_gamma=[gamma0iv[0]-residual_Gamma,gamma0iv[1]+residual_Gamma]
cross=[Ep,Xp,min(K*Xp,Yp),min(K*K*Xp,K*Yp,Wp)]
delta=[2*v*c+r*r for v,c,r in zip(n,cross,radii)]
du,dz,da,db=delta
dg=hi[2]*du+hi[0]*da+2*hi[1]*dz+du*da+dz*dz
df=hi[3]*du+hi[0]*db+hi[2]*dz+hi[1]*da+du*db+dz*da
Giv=interval(G,Q(0),h);Fiv=interval(Fpair,Q(0),h)
M1=pol(d['M0l1'][1],h);M2=pol(d['M2'],h)
dP=3*M1*n[1]*Xp+3*M1*Xp**2+D_e*Xp**2
dGA=Xp*(6*M1*n[3]+8*M2*n[2])+9*M2*Xp*Yp+3*M1*Yp**2+3*Yp**2*D_e
absmax=lambda v:max(map(abs,v))
parts=[2*(max(Q(0),Giv[1])+dg)*dGA,2*(max(Q(0),Fiv[1])+df)*dP,2*dg*absmax(GAiv),2*df*absmax(Piv)]
Gamma=[center_gamma[0]-sum(parts),center_gamma[1]+sum(parts)]
true_mom=[[max(Q(0),v[0]-dd),v[1]+dd] for v,dd in zip(moment,delta)]
Ptrue=[Piv[0]-dP,Piv[1]+dP];GAtrue=[GAiv[0]-dGA,GAiv[1]+dGA]
Gtrue=[max(Q(0),Giv[0]-dg),Giv[1]+dg];Ftrue=[max(Q(0),Fiv[0]-df),Fiv[1]+df]
Uiv,Ziv,Aiv,Biv=true_mom;m=diviv(Aiv,Ziv);c=diviv(Ziv,Uiv);Delta=subiv(m,c);V=subiv(diviv(Biv,Aiv),m)
ell=diviv(Ftrue,Gtrue);ellP=muliv(ell,Ptrue);CN=subiv(diviv(GAtrue,Aiv),diviv(Ptrue,Ziv))
SoA=diviv(Gamma,muliv([Q(2),Q(2)],muliv(Aiv,Gtrue)))
signs={k:sign(v) for k,v in [('Gamma',Gamma),('P',Ptrue),('GA',GAtrue),('ellP',ellP)]}
assert all(v is not None for v in (m,c,Delta,V,ell,ellP,CN,SoA))
# Separate canonical dependency, NOT a new fixed row index.
dep=dict(schema='drnas-tagged-signed-variable-h-v1',parent_fixed_terminal=prior_terminal,parent_payload=prevpayload,parent_signed_payload=prevsignedpayload,parent_signed_dependency=previoussigned['tagged_dependency_hash'],extension_payload=newpayload,start=start,end=end,step=h,
    barrier=barrier,residual_hashes=d['residual_hashes'],center=previous['center_hash'],recentered=extension['center_hash'])
dep_hash=digest(dep)
source=dict(schema='drnas-tagged-source-v1',dependency=dep_hash,start=start,end=end,actual_center_error_radii=[E,X,Y,W],error_radii=radii,
    center_moments=moment,center_P=Piv,center_GA=GAiv,center_Gamma=center_gamma,
    center_P0=pv,center_GA0=gav,center_Gamma0=gamma0iv,common_residual_norm_square=common_iv,
    polynomial_residual_H1_upper=rp1,center_residual_P=rp,center_residual_GA=rga,center_residual_Gamma=residual_Gamma,
    delta_moments=delta,delta_P=dP,delta_GA=dGA,delta_Gram1=dg,delta_Gram2=df,Gamma_defect=sum(parts),
    true_moments=true_mom,true_P=Ptrue,true_GA=GAtrue,true_G=Gtrue,true_F=Ftrue,true_Gamma=Gamma,
    m=m,c=c,Delta=Delta,V=V,ell=ell,ellP=ellP,C_N=CN,S_o_over_A=SoA,signs=signs)
print('TAGGED_SOURCE_SIGNS',signs,float(Gamma[0]),float(Gamma[1]),flush=True)

# Directed hull at the same precision as older signed compact proof.
D=10**24
lo24=lambda x:Q(x.numerator*D//x.denominator,D)
hi24=lambda x:Q(-(-x.numerator*D//x.denominator),D)
hull=lambda iv:(lo24(iv[0]),hi24(iv[1]))
r={'true_moments':[hull(v) for v in true_mom]}
for k,v in [('true_P',Ptrue),('true_GA',GAtrue),('true_G',Gtrue),('true_F',Ftrue),('true_Gamma',Gamma),
    ('m',m),('c',c),('Delta',Delta),('V',V),('ell',ell),('ellP',ellP),('S_o_over_A',SoA)]:r[k]=hull(v)
# Shared baseline 10^14 directed reducer operations.
S=10**14
def dn(x):return Q(x.numerator*S//x.denominator,S)
def ru(x):return Q(-(-x.numerator*S//x.denominator),S)
def mul(a,b):
    v=[x*y for x in a for y in b];return dn(min(v)),ru(max(v))
def add(a,b):return dn(a[0]+b[0]),ru(a[1]+b[1])
def sub(a,b):return add(a,(-b[1],-b[0]))
def div(a,b):assert b[0]>0;return mul(a,(1/b[1],1/b[0]))
def sc(a,x):return mul(a,(Q(x),Q(x)))
def inter(a,b):
    c=(max(a[0],b[0]),min(a[1],b[1]));assert c[0]<=c[1],(a,b);return c
def sig(a):return 'positive' if a[0]>0 else 'negative' if a[1]<0 else 'zero' if tuple(a)==(0,0) else 'undecided'
Uiv,Ziv,Aiv,Biv=r['true_moments'];Pv=r['true_P'];GAv=r['true_GA'];Gam=r['true_Gamma']
Gm=inter(r['true_G'],sub(mul(Uiv,Aiv),mul(Ziv,Ziv)));assert Gm[0]>0
Fp=inter(r['true_F'],sub(mul(Uiv,Biv),mul(Ziv,Aiv)))
m=inter(r['m'],div(Aiv,Ziv));c=inter(r['c'],div(Ziv,Uiv));Delta=inter(r['Delta'],div(Gm,mul(Uiv,Ziv)))
V=inter(r['V'],sub(div(Biv,Aiv),m));V=inter(V,(Q(0),V[1]))
ell=inter(r['ell'],div(Fp,Gm));ellPv=inter(r['ellP'],mul(ell,Pv))
GA_A=div(GAv,Aiv);ellP_A=div(ellPv,Aiv)
J=inter(inter(r['S_o_over_A'],div(Gam,sc(mul(Gm,Aiv),2))),sub(GA_A,ellP_A))
Z0=Q(137,16);E0=Q(99,32);U0=Q(99,16);A0=Q(219,16)
Mlo,Mhi=oldsign['M_final'];Mlo=max(Mlo,Ziv[0]);Mhi=max(Mhi,Ziv[1]);M=(Mlo,Mhi)
Xrecord=(Mlo/Z0,Mhi/Z0)
Krec=(max(Uiv[0]*Aiv[0],Ziv[0]**2+Gm[0])/Mhi**2,Uiv[1]*Aiv[1]/Mlo**2)
QJ=(2*E0**2*Aiv[0]/(Mhi*(Uiv[1]/2)*Z0),2*E0**2*Aiv[1]/(Mlo*(Uiv[0]/2)*Z0))
Wrec=div(J,Xrecord);B_A=div(Biv,Aiv)
costplus=sc(add(B_A,c),nu)
costminus=inter(sc(sub(B_A,c),nu),sc(add(V,Delta),nu))
JE=add(V,div((Delta[0]**2,Delta[1]**2),m));nuJE=sc(JE,nu);slack=sc(div(mul(c,Delta),m),nu)
gamma=inter(div(c,m),(Q(0),Q(1)))
gamma=inter(gamma,sub((Q(1),Q(1)),div(Gm,mul(Uiv,Aiv))))
costnet=inter(sc(mul(c,sub((Q(3),Q(3)),gamma)),nu),sub(costplus,nuJE))
assert costnet[0]>0
net=inter(sub(GA_A,costnet),add(sub(GA_A,costplus),nuJE))
phys=dict(GA_over_A=GA_A,ellP_over_A=ellP_A,S_over_A=J,nu_B_over_A_plus_c=costplus,nu_B_over_A_minus_c=costminus,JE_over_A=JE,nu_JE_over_A=nuJE,nu_slack=slack,nu_c_3_minus_gamma=costnet,n=net)
rates=dict(Gamma=Gam,J_over_A=J,J_over_AX=Wrec,**phys)
rates.update({k+'_over_X':div(v,Xrecord) for k,v in phys.items()})
signed=dict(schema='drnas-tagged-signed-reducer-v1',dependency=dep_hash,start=start,end=end,step=h,M=M,X=Xrecord,K=Krec,QJ=QJ,
    signs={k:sig(v) for k,v in dict(G=Gm,V=V,P=Pv,GA=GAv,ellP=ellPv,Gamma=Gam,n=net,nu_c_3_minus_gamma=costnet).items()},gates={})
for key in ('1/2','1'):
    threshold=Q(key);omega='active' if Krec[0]>threshold else 'inactive' if Krec[1]<=threshold else 'undecided'
    T={};combined={}
    assert set(rates)==set(oldsign['combined_totals'][key])
    for mname,v in rates.items():
        a=v if omega!='inactive' else (Q(0),Q(0))
        lo,hi=a; pos=(max(Q(0),lo),max(Q(0),hi));neg=(max(Q(0),-hi),max(Q(0),-lo))
        if omega=='undecided':lo,hi=min(Q(0),lo),max(Q(0),hi);pos=(Q(0),pos[1]);neg=(Q(0),neg[1])
        T[mname]=dict(signed=sc((lo,hi),h),positive=sc(pos,h),negative_magnitude=sc(neg,h))
        orig=oldsign['combined_totals'][key][mname]
        combined[mname]={k:add(orig[k],v) for k,v in T[mname].items()}
    for tmap in (T,combined):
        for x in tmap.values():
            x['signed_from_variations']=sub(x['positive'],x['negative_magnitude'])
            x['signed_tight']=inter(x['signed'],x['signed_from_variations'])
        for suffix in ('','_over_X'):
            x=tmap['S_over_A'+suffix];x['signed_component_difference']=sub(tmap['GA_over_A'+suffix]['signed'],tmap['ellP_over_A'+suffix]['signed'])
            x['signed_tight']=inter(x['signed_tight'],x['signed_component_difference'])
    for mname,x in combined.items():x['signed_tight']=inter(x['signed_tight'],add(oldsign['combined_totals'][key][mname]['signed_tight'],T[mname]['signed_tight']))
    signed['gates'][key]=dict(Omega=omega,rate=rates,tagged_increment=T,combined_totals_including_tagged=combined)
print('TAGGED_SIGNED_REDUCER',signed['signs'],flush=True)

# Common weighted Fourier transfer, same residual contraction before absolutes.
N0=addp(scale(mult(Z,GA0),3),scale(mult(A,P0),5),-1)
C=addp(scale(mult(mult(Z,Z),B),9),scale(mult(Z,mult(A,A)),5),-1)
Niv=interval(N0,Q(0),h);Civ=interval(C,Q(0),h);assert Civ[1]>=0
residual=rp1*up(Civ[1]);Nv=[Niv[0]-residual,Niv[1]+residual]
_,Zv,Av,_=moment
defect=3*((Zv[1]+dz)*dGA+dz*absmax(GAiv))+5*((Av[1]+da)*dP+da*absmax(Piv))
Nt=inter([Nv[0]-defect,Nv[1]+defect],sub(sc(mul(Ziv,GAv),3),sc(mul(Aiv,Pv),5)))
N5_AZ=div(Nt,sc(mul(Aiv,Ziv),3))
triad=dict(N5_poly=Niv,common_residual_normsquare=Civ,residual_error=residual,N5_center=Nv,true_error=defect,N5_true=Nt,
    transfer_N5_over3AZ=N5_AZ,integral_N5_over3AZ=sc(N5_AZ,h),integral_N5_over3AZX=sc(div(N5_AZ,Xrecord),h),sign=sig(Nt))
# Q/W/WJ and Bessel original formula using same h, prefix record history and
# original exact initial moments; signed old prefix already SHA-pinned.
def rootfloor(x,n,d=S):
    assert x>=0
    y=x.numerator*d**n//x.denominator
    if n==4:r=math.isqrt(math.isqrt(y))
    else:
        assert n==3
        l,r=0,1<<(y.bit_length()//3+1)
        while l+1<r:
            m0=(l+r)//2
            if m0**3<=y:l=m0
            else:r=m0
        r=l
    assert r**n<=y<(r+1)**n
    return Q(r,d)
def rootiv(a,n):return rootfloor(a[0],n),rootfloor(a[1],n)+Q(1,S)
zprime=sc(sub(Pv,sc(Aiv,nu)),2);zlog=div(zprime,Ziv)
b=div(Biv,Aiv);pn=div(Pv,Ziv)
Q3=div((Aiv[0]**3,Aiv[1]**3),(Ziv[0]**5,Ziv[1]**5));Qratio=rootiv(Q3,3)
Dlog=sc(sub(sub(GA_A,sc(pn,3)),sc(sub(b,sc(m,3)),nu)),2)
qlog=sc(sub(sub(GA_A,sc(pn,Q(5,3))),sc(sub(b,sc(m,Q(5,3))),nu)),2)
N=sc(sub(Nt,sc(sub(sc(mul(Ziv,Biv),3),sc((Aiv[0]**2,Aiv[1]**2),5)),nu)),2)
qlog=inter(qlog,div(N,sc(mul(Aiv,Ziv),3)))
qlog=inter(qlog,add(Dlog,sc(zlog,Q(4,3))))
rr=rrstar=gap=None
if Pv[0]>0 and ell[0]>0 and ellPv[0]>0 and pn[0]>0:
    rr=sub((Q(1),Q(1)),div(GAv,ellPv))
    rrstar=sub((Q(1),Q(1)),mul(div(m,ell),add((Q(5,3),Q(5,3)),div(sc(sub(b,sc(m,Q(5,3))),nu),pn))))
    gap=inter(sub(rrstar,rr),div(qlog,sc(div(ellPv,Aiv),2)))
record='all' if zprime[0]>0 else 'none' if Ziv[1]<oldsign['M_final'][0] else 'undecided'
Miv=inter(M,Ziv) if record=='all' else M
rec_rate=rootiv(div((Aiv[0]**3,Aiv[1]**3),Ziv),4)
if record=='none':rec_rate=(Q(0),Q(0))
elif record=='undecided':rec_rate=(Q(0),rec_rate[1])
Wq=div(qlog,Ziv)
delta_b0=sub(m,c);delta_b0=(max(Q(0),delta_b0[0]),delta_b0[1])
j=add(sub(b,m),div((delta_b0[0]**2,delta_b0[1]**2),m))
j=inter(j,add(sub(b,sc(c,2)),div((c[0]**2,c[1]**2),m)));j=(max(Q(0),j[0]),j[1])
WJ_t=add(qlog,sc(sub(j,c),2*nu))
viscq=sc(add(sub(sc(m,Q(5,3)),sc(c,3)),div((c[0]**2,c[1]**2),m)),nu)
WJ_t=inter(WJ_t,sc(add(sub(GA_A,sc(pn,Q(5,3))),viscq),2))
WJ_t=inter(WJ_t,sc(add(N5_AZ,viscq),2))
WJ=div(WJ_t,Ziv);JE_t=sc(j,2*nu)
logUQ_t=inter(sub(qlog,sc(c,2*nu)),sub(WJ_t,JE_t))
bessel=None
if record=='all':
    Kb=div(mul(Uiv,Aiv),(Ziv[0]**2,Ziv[1]**2))
    delta_b=inter(sub((Q(1),Q(1)),div(c,m)),sub((Q(1),Q(1)),div((Q(1),Q(1)),Kb)))
    assert delta_b[0]>0 and Kb[0]>1
    Kminus=sub(Kb,(Q(1),Q(1)))
    Ggeom=inter(div(mul(mul(m,(delta_b[0]**2,delta_b[1]**2)),(Kb[0]**2,Kb[1]**2)),(Uiv[0]**2,Uiv[1]**2)),
        div(mul(mul(Ziv,Kb),(Kminus[0]**2,Kminus[1]**2)),(Uiv[0]**3,Uiv[1]**3)))
    Bd0=rootiv(mul(mul((Ziv[0]**2,Ziv[1]**2),(m[0]**3,m[1]**3)),(delta_b[0]**2,delta_b[1]**2)),4)
    gquarter=rootiv(Ggeom,4);Bd0=inter(Bd0,mul(Ziv,gquarter))
    CB_eta=div(pn,Bd0);CB_eta_nu=div(sc(m,nu),Bd0)
    hs=div(sub(Pv,sc(Aiv,nu)),(Ziv[0]**2,Ziv[1]**2))
    CB_eps=inter(div(sub(pn,sc(m,nu)),Bd0),div(hs,gquarter))
    CB_eps=inter(CB_eps,sub(CB_eta,CB_eta_nu));hs=inter(hs,mul(gquarter,CB_eps))
    ratio=inter(div(CB_eps,hs),div((Q(1),Q(1)),gquarter)) if hs[0]>0 else None
    fast0=inter(sub(zlog,sc(c,2*nu)),mul(Bd0,sc(sub(CB_eps,div(CB_eta_nu,Kb)),2)))
    bessel=dict(Krec=Kb,delta=delta_b,Ggeom=Ggeom,Bd_over_CB=Bd0,CB_eta=CB_eta,CB_eta_nu=CB_eta_nu,CB_epsilon=CB_eps,h=hs,
        CB_epsilon_over_h=ratio,mu=zlog,fast0_margin=fast0,fast0_sign=sig(fast0))
# Monotone enclosed endpoint moments from actual saved new coefficients and
# full carried postjump radius. This code never reuses prior endpoint as new.
den=int(extension['denominator'])
mom_end=[Q(sum(sum(int(a)*int(a) for a in v)*sum(int(kj)**2 for kj in k)**order for k,v in extension['coefficients']),den**2) for order in range(4)]
r_end=[Q(extension['E']),Q(extension['X']),postY,postW]
def sqrtlo(x,d=10**14):return Q(math.isqrt(x.numerator*d*d//x.denominator),d)
end_mom=[]
for order,(mm,rrad) in enumerate(zip(mom_end,r_end)):
    crosscap=rrad
    if order>=2:
        Kterm=2*rec['change']['K'];crosscap=min(Kterm**(order-1)*r_end[1],rrad)
        if order==3:crosscap=min(crosscap,Kterm*r_end[2])
    end_mom.append((max(Q(0),sqrtlo(mm)-crosscap)**2,mm+2*up(mm)*crosscap+rrad**2))
Ue,Ze,Ae,_=end_mom
Q3end=inter(div((Ae[0]**3,Ae[1]**3),(Ze[0]**5,Ze[1]**5)),Q3)
lastq=oldQ['rows'][-1]
def logiv(x):
    assert x>0
    z=(x-1)/(x+1);q=abs(z);term=z;v=Q(0)
    for n0 in range(128):
        v+=2*term/(2*n0+1);term*=z*z
    rem=2*q**257/(257*(1-q*q))
    return dn(v-rem),ru(v+rem)
Q30=A0**3/Z0**5
Qlog=sc((logiv(Q3end[0]/Q30)[0],logiv(Q3end[1]/Q30)[1]),Q(1,3))
clock_direct=add(q0['totals_including_tagged']['energy_clock'],sc(Ziv,h))
clock_total=inter(clock_direct,((U0-Ue[1])/(2*nu),(U0-Ue[0])/(2*nu)))
Qtotal_direct=add(q0['totals_including_tagged']['integral_logQ'],sc(qlog,h));Qtotal=inter(Qtotal_direct,Qlog)
# Inherit exact previous tightened interval too, independently.
Qtotal=inter(Qtotal,add(q0['totals_including_tagged']['integral_logQ'],sc(qlog,h)))
WJtotal=add(q0['totals_including_tagged']['integral_WJ_ds'],sc(WJ_t,h));WJtotal=inter(WJtotal,add(q0['totals_including_tagged']['integral_WJ_ds'],sc(WJ_t,h)))
JEtotal=add(q0['totals_including_tagged']['integral_JE_cost'],sc(JE_t,h))
logUQtotal=add(q0['totals_including_tagged']['integral_logUQ'],sc(logUQ_t,h))
logU=(logiv(Ue[0]/U0)[0],logiv(Ue[1]/U0)[1])
logUQtotal=inter(logUQtotal,add(logU,Qtotal))
WJtotal=inter(WJtotal,add(logUQtotal,JEtotal))
qp=dict(schema='drnas-tagged-Q-WJ-Bessel-v1',dependency=dep_hash,start=start,end=end,step=h,Q3=Q3,Q=Qratio,logQprime=qlog,logQsign=sig(qlog),
    Zprime=zprime,Zprime_sign=sig(zprime),record=record,M=Miv,D=Dlog,r=rr,rstar=rrstar,rstar_minus_r=gap,gap_sign=sig(gap) if gap is not None else 'undefined',
    W=Wq,Wsign=sig(Wq),WJ=WJ,WJ_sign=sig(WJ),j=j,JE_t=JE_t,logUQ_t=logUQ_t,
    bessel=bessel,endpoint_center_moments=mom_end,endpoint_error_radii=r_end,endpoint_moment_intervals=end_mom,Q3end=Q3end,Qend=rootiv(Q3end,3),
    appended=dict(integral_logQ=sc(qlog,h),record_cost=sc(rec_rate,h),energy_clock=sc(Ziv,h),WJ_ds=sc(WJ_t,h),JE_cost=sc(JE_t,h),logUQ=sc(logUQ_t,h)),
    totals_including_tagged=dict(integral_logQ_direct=Qtotal_direct,integral_logQ=Qtotal,integral_WJ_ds=WJtotal,energy_clock_direct=clock_direct,energy_clock=clock_total,
        record_cost=add(q0['totals_including_tagged']['record_cost'],sc(rec_rate,h)),integral_JE_cost=JEtotal,integral_logUQ=logUQtotal,
        logQ_positive_variation=add(q0['totals_including_tagged']['logQ_positive_variation'],sc(tuple(max(Q(0),v) for v in qlog),h)),
        logQ_negative_magnitude=add(q0['totals_including_tagged']['logQ_negative_magnitude'],sc((max(Q(0),-qlog[1]),max(Q(0),-qlog[0])),h)),
        WJ_positive_variation=add(q0['totals_including_tagged']['WJ_positive_variation'],sc(tuple(max(Q(0),v) for v in WJ_t),h)),
        WJ_negative_magnitude=add(q0['totals_including_tagged']['WJ_negative_magnitude'],sc((max(Q(0),-WJ_t[1]),max(Q(0),-WJ_t[0])),h))),
    W_s_status='not_certified; higher signed derivatives absent',WJ_s_status='not_certified; GAprime and Pprime absent; Bprime cancels')
out=dict(scope='exact same periodic P4 tagged fractional interval, fixed-grid parent unchanged, no new fixed-grid row, no R3 claim',fixed_grid_count=2273,tagged_interval_count=2,
    fixed_grid_terminal_time=fixedstart,tagged_end_time=end,fixed_grid_parent_hash=prior_terminal,dependency=dep,tagged_dependency_hash=dep_hash,
    source=source,signed=signed,weighted_triad=triad,Q_WJ_Bessel=qp,prior_artifacts=dict(parent_payload=payload,previous_payload=prevpayload,previous_signed_payload=prevsignedpayload,extension_payload=newpayload,prior_terminal=prior_terminal))
raw=enc(out);out_sha=canonical(raw);raw['audit_payload_sha256']=out_sha
Path('p4_tagged_step2_signed_audit.json').write_text(json.dumps(raw,sort_keys=True,separators=(',',':')))
print('TAGGED2_SIGNED_AUDIT_FINAL',out_sha,str(start),str(end),'fixed_grid_rows_unchanged',2273,'signed',signed['signs'],'gates',{k:v['Omega'] for k,v in signed['gates'].items()},
    'Q_WJ_Bessel',{k:qp[k] for k in ('logQsign','Zprime_sign','Wsign','WJ_sign','record')},'bessel_fast0',None if bessel is None else bessel['fast0_sign'],flush=True)
print('TAGGED2_NUMERIC_PREVIEW',json.dumps({'signed_n_over_X_add':[float(x) for x in signed['gates']['1']['tagged_increment']['n_over_X']['signed_tight']],
    'signed_n_over_X_combined':[float(x) for x in signed['gates']['1']['combined_totals_including_tagged']['n_over_X']['signed_tight']],
    'QWJ':{k:[float(x) for x in v] for k,v in qp['totals_including_tagged'].items()}}),flush=True)
