#!/usr/bin/env python3
"""Independent exact rational audit of every accepted P4 microinterval.
Inputs: SHA-pinned original checkpoint + SHA-pinned signed barrier artifact.
No numerical solution or convolution is recomputed; verify original exact
residual/moment metadata + all analytic carry arithmetic. Chain scope:
same periodic initial field, not R3 regularity. Physical D3 untouched.
"""
import json,sys,hashlib,math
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
def digest(x):
    return hashlib.sha256(json.dumps(enc(x),sort_keys=True,separators=(',',':')).encode()).hexdigest()
def ceil(x,d=10**15):return Q(-(-x.numerator*d//x.denominator),d)
def sup_sqrt(x,d=10**14):
    n=-(-x.numerator*d*d//x.denominator); r=math.isqrt(n)
    return Q(r+(r*r<n),d)
def pol(c,t):return sum(x*t**i for i,x in enumerate(c))
def integ(c,a,b):return sum(x*(b**(i+1)-a**(i+1))/Q(i+1) for i,x in enumerate(c))
obj=json.load(open(sys.argv[1]));payload=obj.pop('payload_sha256')
assert digest(obj)==payload
bar=decode(json.load(open(sys.argv[2])));assert bar['payload_sha256']==payload
st=decode(obj['accepted_state']);segs=st['segments'];brows=bar['segments'];assert len(segs)==len(brows)==46
assert obj['schema']=='drnas-rational-carry-v1' and st['final']==bar['terminal_time']==Q('2070/10000')
nu=Q(1,1000);step=st['step'];guard=st['guard'];budget=st['local_error_increment'];jump=st['jump_rate']
E=X=Yprev=Wprev=tglobal=Q(0);K=1
center=obj['initial_hash'];prior=json.load(open(sys.argv[4]));assert len(prior['rows'])==2059 and len(prior['segment_proofs'])==45
root_hash=prior['root_hash']
parent=root_hash;chain=[];proofs=[]
for i,(seg,br) in enumerate(zip(segs,brows)):
    assert seg['segment']==br['segment']==i and seg['status']=='accepted_recenter'
    assert seg['start']==br['start']==tglobal and seg['end']==br['end']
    assert seg['initialE']==E and seg['initialX']==X and seg['center_input_hash']==center
    h=seg['end']-tglobal; n=seg['steps'];assert n*step==h
    data=seg['data'];p=data['degree'];ee=seg['prejumpE'];xx=seg['prejumpX']
    d0,d1,d2=[c*h**(p+1) for c in data['tail_remainder_coeff']]
    m0,m1,m2=[pol(c,h) for c in data['M0l1']]
    alpha=pol(data['M1'],h)+d1; H=pol(data['M2'],h)+d2
    r1=pol(data['R1'],h)+d1*m1+d0*m2+m1*d1+m0*d2+d1*d1+d0*d2
    Kv=(p+1)*K if data['mode']=='full_no_spatial_truncation' else 2*K
    Kr=max(data['residual_supports'])
    if d0 or d1 or d2:Kr=max(Kr,2*Kv)
    V3=2*Kv*H;r2=2*Kr*r1
    assert (ee,xx,alpha,H,V3,r1,r2,Kv,Kr)==tuple(br[k] for k in ('E','X','V1','V2','V3','r1','r2','Kv','Kr'))
    R,T=br['Y'],br['W'];assert R>=Yprev and T>=Wprev
    f2=H*ee+r1+52*sup_sqrt(xx*R**3)
    margin2=nu*R**4/xx**2-(6*alpha*R**2+6*H*xx*R+f2**2/nu)
    margin3=nu*max(T**4/R**2,T**3/xx)-(
        (8*alpha+338*sup_sqrt(R*T))*T**2+(12*H*R+8*V3*xx)*T+(V3*ee+r2)**2/nu)
    assert margin2>0 and margin3>0
    brproof=dict(segment=i,center_input=center,center_output=seg['change']['new_hash'],
        inputY=Yprev,inputW=Wprev,Y=R,W=T,E_upper=ee,X_upper=xx,
        alpha=alpha,V2=H,V3=V3,r1=r1,r2=r2,Kv=Kv,Kr=Kr,
        margin2=margin2,margin3=margin3,residual_hashes=data['residual_hashes'],
        lemma='signed H2/H3 differentiated energy + same-error spectral moment coercivity + strict first exit')
    proofhash=digest(brproof);proofs.append(dict(**brproof,proof_hash=proofhash))
    direct0=direct1=exp0=exp1=hess=Q(0);initialX=X
    local=Q(0)
    for k in range(n):
        b=local+step;assert b<=h
        q0,q1,q2=[c*b**(p+1) for c in data['tail_remainder_coeff']]
        M0,M1,M2=[pol(c,b) for c in data['M0l1']]
        rem0=q0*M1+M0*q1+q0*q1
        rem1=q1*M1+q0*M2+M1*q1+M0*q2+q1*q1+q0*q2
        a=pol(data['M1'],b)+q1;L=pol(data['M2'],b)+q2
        assert 2*a*step<1
        I0=integ(data['R0'],local,b);I1=integ(data['R1'],local,b)
        En=ceil((E+I0+step*rem0)/(1-a*step))
        Hess=L*step*En
        Xn=ceil((X+Hess+I1+step*rem1)/(1-2*a*step))
        assert Xn<=guard and Xn-initialX<=budget
        assert En<=ee and Xn<=xx
        direct0+=I0;direct1+=I1;exp0+=step*rem0;exp1+=step*rem1;hess+=Hess
        row=dict(index=len(chain),segment=i,local_index=k,start=tglobal+local,end=tglobal+b,
            input_bounds=[E,X,Yprev if k==0 else R,Wprev if k==0 else T],
            H1_step_alpha=a,H1_step_hessian=L,H1_I0=I0,H1_I1=I1,
            H1_tail_rem0=rem0,H1_tail_rem1=rem1,H1_hess_cost=Hess,
            H1_denom0=1-a*step,H1_denom1=1-2*a*step,
            within_bounds=[En,Xn,R,T],within_H1_square=En**2+Xn**2,
            lemma=['exact rational H1 transport/strain recurrence','signed H2/H3 spectral barrier'],
            barrier_proof_hash=proofhash,parent_hash=parent,center_input=center)
        E,X=En,Xn;local=b
        if k==n-1:
            assert local==h and E==ee and X==xx
            J0=seg['combinedJ0'];J1=seg['combinedJ1']
            assert J0==seg['change']['J0']+seg['expJ0'] and J1==seg['change']['J1']+seg['expJ1']
            assert J0<=jump*h and J1<=jump*h and seg['change']['unretained']==0
            assert seg['change']['tail0square']==seg['change']['tail1square']==0
            Knew=seg['change']['K'];Kjump=2*max(Kv,Knew);assert Kjump==br['Kjump']
            E=ceil(E+J0);X=ceil(X+J1);Yprev=ceil(R+Kjump*J1,10**14);Wprev=ceil(T+Kjump**2*J1,10**14)
            assert E==seg['postjumpE'] and X==seg['postjumpX'] and X<=guard
            assert Yprev==br['postY'] and Wprev==br['postW']
            row.update(recenter=dict(J0=J0,J1=J1,Kjump=Kjump,J2_upper=Kjump*J1,J3_upper=Kjump**2*J1,
                lemma='finite center-difference support and exact accepted jump carry',center_output=seg['change']['new_hash']))
            row['output_bounds']=[E,X,Yprev,Wprev]
            K=Knew;center=seg['change']['new_hash']
        else:
            row['output_bounds']=[E,X,R,T]
        row['output_H1_square']=E**2+X**2
        parent=digest(row);row['row_hash']=parent;chain.append(row)
    ledger=seg['ledger']
    assert (direct0,direct1,exp0,exp1,hess)==tuple(ledger[k] for k in ('directR0','directR1','tail_exp_nonlinear_R0','tail_exp_nonlinear_R1','hessian'))
    assert ledger['strain_plus_round']==xx-initialX-direct1-exp1-hess
    assert ledger['rounding_upper']==n*Q(1,10**15)
    tglobal=seg['end'];print("SEGMENT_CHAIN_PASS",i,len(chain),str(tglobal),parent,flush=True)
assert len(chain)==2070 and tglobal==st['final'] and center==obj['center_hash']
assert E==Q(obj['E']) and X==Q(obj['X'])
assert [E,X,Yprev,Wprev]==bar['radii']
assert enc(chain[:2059])==prior['rows'] and enc(proofs[:45])==prior['segment_proofs'] and chain[2058]['row_hash']==prior['terminal_hash']
print('MICROINTERVAL_PREFIX_EXACT_PASS',2059,len(chain),prior['terminal_hash'],flush=True)
print("FINAL_CHAIN_PASS",len(chain),str(tglobal),parent,"radii",list(map(str,[E,X,Yprev,Wprev])),flush=True)
json.dump(enc(dict(scope='periodic original P4; analytic arithmetic and dependency replay; no new PDE calculation or R3 claim',
    schema='drnas-p4-interval-chain-v1',checkpoint_payload=payload,root_hash=root_hash,terminal_hash=parent,
    constants=dict(nu=nu,step=step,guard=guard,local_budget=budget,jump_rate=jump,
        norm_order=['L2 error','H1 gradient error','H2 derivative error','H3 derivative error']),
    segment_proofs=proofs,rows=chain,terminal_radii=[E,X,Yprev,Wprev],terminal_time=tglobal)),
    open(sys.argv[3],'w'),sort_keys=True,separators=(',',':'))
