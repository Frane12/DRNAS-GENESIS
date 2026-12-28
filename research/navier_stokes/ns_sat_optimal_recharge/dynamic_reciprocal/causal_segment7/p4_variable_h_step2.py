#!/usr/bin/env python3
"""Second independent tagged variable-h continuation, no fixed-grid rewrite."""
import json,time,copy
from pathlib import Path
import original_axial_gmp_streamed_moment_resume_h1 as stream
import original_axial_gmp_durable_checkpoint_h1 as d
import original_axial_gmp_segmented_resume_h1 as seg
from original_axial_highorder_h1_exact import Q,ceil,coeffsum,verify,encode,log,projection,reduce_map,l2square,sqrtceil
from original_axial_adaptive_h1_recenter import hash_map,support,recenter,near_div
def read(root,name):
    return json.loads(next(Path(root).rglob(name)).read_text())
def ptr(x,key):
    a=dict(x);h=a.pop(key);assert d.canonical_hash(a)==h;return h
src=next(Path('parent').rglob('resumed_p4_2270_guard.checkpoint.json'))
old=json.loads(src.read_text());params=old['params']
u0,state,fixed_payload=d.load_checkpoint(str(src),params)
assert old['accepted_count']==len(state['segments'])==73
assert state['final']==Q(2273,10000)
assert state['E']==Q(217885629,125000000000000) and state['X']==Q(12491046163,200000000000000)
assert hash_map(u0)=='66f230a645fd7abd1b18614d5a8a6fe5934ba25b4b5643845b348509ce22bfd1'
assert fixed_payload=='182c90966c04b143e10f21c9169d5d25dac304a998130c9a6ff671a8cbe4a54d'
prev=read('previous','extension-state.json')
proof=read('previous','extension-proof.json')
signed=read('signed','p4_tagged_quarter_signed_audit.json')
previous_payload=ptr(prev,'payload_sha256');signed_payload=ptr(signed,'audit_payload_sha256')
assert previous_payload=='2b886a06f785ffcc42bfc88a90e4609988ec1e4091465c67eefb2ee00471b2e8'
assert signed_payload=='bcb8b013a902dedbaeb31d685f384a1912e37303d0a0728e90019d8ab96210ed'
assert prev['schema']=='drnas-variable-h-single-extension-state-v1'
assert prev['parent_payload']==fixed_payload and prev['initial_hash']==old['initial_hash']
assert prev['parent_center']==hash_map(u0) and prev['params']==params
assert prev['original_count']==73 and prev['original_microintervals']==2273
assert proof['status']=='accepted separate variable-h step' and proof['extension_payload']==previous_payload and proof['verified_prefix']
assert prev['record']==proof['record']
assert signed['fixed_grid_parent_hash']=='91d5bbf7cc37b156a0bef22fef68a9b5c46ea70e955779236cc3b2570a4a230f'
assert signed['fixed_grid_count']==2273 and signed['tagged_interval_count']==1
assert Q(signed['fixed_grid_terminal_time'])==Q(2273,10000)
assert signed['dependency']['parent_payload']==fixed_payload and signed['dependency']['extension_payload']==previous_payload
assert d.canonical_hash(signed['dependency'])==signed['tagged_dependency_hash']
assert signed['dependency']['center']==prev['parent_center'] and signed['dependency']['recentered']==prev['center_hash']
assert all(s=='positive' for s in signed['signed']['signs'].values())
assert all(g['Omega']=='active' for g in signed['signed']['gates'].values())
assert signed['Q_WJ_Bessel']['record']=='all'
record0=d.decode_state(prev['record'])
t,E,X=Q(prev['t']),Q(prev['E']),Q(prev['X'])
assert t==Q(9093,40000)==Q(signed['tagged_end_time'])
assert E==Q(435909203,250000000000000) and X==Q(62494816933,1000000000000000)
assert record0['initialE']==state['E'] and record0['initialX']==state['X']
assert record0['postjumpE']==E and record0['postjumpX']==X
assert record0['start']==state['final'] and record0['end']==t and record0['local_step']==Q(1,40000)
assert record0['status']=='accepted_variable_h_recenter'
assert Q(signed['dependency']['barrier']['E'])==record0['prejumpE'] and Q(signed['dependency']['barrier']['X'])==record0['prejumpX']
assert Q(signed['Q_WJ_Bessel']['endpoint_error_radii'][0])==E and Q(signed['Q_WJ_Bessel']['endpoint_error_radii'][1])==X
assert Q(signed['Q_WJ_Bessel']['endpoint_error_radii'][2])==Q(signed['dependency']['barrier']['postY'])
assert Q(signed['Q_WJ_Bessel']['endpoint_error_radii'][3])==Q(signed['dependency']['barrier']['postW'])
u=(int(prev['denominator']),{tuple(k):tuple(map(int,v)) for k,v in prev['coefficients']})
assert len(u[1])==len(prev['coefficients'])
verify(u)
assert hash_map(u)==prev['center_hash']=='ba39c1796aba787e3272a964b2e3b439e79733cefb46490ee60fac53d90fa598'
p=params['degree'];threshold=Q(params['threshold']);budget=Q(params['budget'])
h0=Q(params['step']);guard=Q(params['guard']);rate=Q(params['jump_rate'])
assert p==4 and h0==Q(1,10000) and guard==Q(1,16000)-Q(1,10**9) and budget==Q(1,10**6)
assert params['enrich']==256 and not params['force_tail'] and threshold==Q(1,10**9)
assert guard-X==Q(4183067,1000000000000000)
log('TAGGED_LOADER_PASS',dict(t=t,E=E,X=X,headroom=guard-X,fixed_payload=fixed_payload,previous_payload=previous_payload,signed_payload=signed_payload,previous_dependency=signed['tagged_dependency_hash'],guard=guard,local_budget=budget,rate=rate,center=hash_map(u)))

# Same full residual build exactly once. No evolution when loader fails.
seg.preflight(); stream.preflight()
seg.packed.packed_raw=seg.segmented
d.packed_raw=seg.segmented; d.whole_raw=seg.whole_guarded
seg.deadline=time.monotonic()+6600
a,data=stream.streamed_retained_build(p,u,threshold,params['max_bytes'],params['enrich'],params['force_tail'],with_moments=True)
data['mode']='retained_heat_tail'
assert len(a)==p+1 and len(data['R0'])==len(data['R1'])==2*p+1
assert all(data[k]==v for k,v in stream.verify_moment_metadata(a,data).items())
report=dict(schema='drnas-variable-h-step2-proof-v2',fixed_payload=fixed_payload,fixed_center=hash_map(u0),fixed_count=73,fixed_microintervals=2273,
    fixed_time=state['final'],parent_payload=previous_payload,parent_signed_payload=signed_payload,parent_signed_dependency=signed['tagged_dependency_hash'],
    parent_center=hash_map(u),parent_time=t,parent_E=E,parent_X=X,guard=guard,local_increment_budget=budget,step0=h0,attempts=[],data=data,
    status='no accepted extension',verified_fixed_prefix=True,verified_previous_tagged=True)
def save():d.atomic_json('extension2-proof.json',encode(report))

def exact_full_recenter_at_bits(A,bits,limit):
    # Same complete untruncated support; precision change is explicit. No
    # jump is waived: both actual projected roundoff norms checked exactly
    # using the original square and outward sqrt resolution.
    den,m=A
    rounded_d=1<<bits
    rounded=(rounded_d,{k:tuple(near_div(x*rounded_d,den) for x in v) for k,v in m.items()})
    new=projection(reduce_map(rounded[0],{k:v for k,v in rounded[1].items() if any(v)}));verify(new)
    diff=coeffsum([(*A,Q(1)),(*new,Q(-1))])
    s0,s1=l2square(diff,0),l2square(diff,1)
    J0,J1=sqrtceil(s0),sqrtceil(s1)
    return new,dict(J0=J0,J1=J1,exactJ0square=s0,exactJ1square=s1,tail0square=Q(0),tail1square=Q(0),
        round0square=s0,round1square=s1,kept=len(new[1]),unretained=0,K=support(new),old_hash=hash_map(A),new_hash=hash_map(new),
        cap=len(m),Kmax=support(A),dyadic_bits=bits,passes=(J0<=limit and J1<=limit))
# Predeclared finite dyadic choices, strictly less than prior h; only the
# first passing actual step accepted. No hidden re-centering cost.
for j in range(3,14):
    h=h0/2**j
    assert h<record0['local_step']
    d0,d1,d2=[x*h**(p+1) for x in data['tail_remainder_coeff']]
    M0,M1,M2=[sum(x*h**i for i,x in enumerate(z)) for z in data['M0l1']]
    rem0=d0*M1+M0*d1+d0*d1
    rem1=d1*M1+d0*M2+M1*d1+M0*d2+d1*d1+d0*d2
    alpha=sum(x*h**i for i,x in enumerate(data['M1']))+d1
    B=sum(x*h**i for i,x in enumerate(data['M2']))+d2
    I0=sum(data['R0'][i]*h**(i+1)/(i+1) for i in range(2*p+1))
    I1=sum(data['R1'][i]*h**(i+1)/(i+1) for i in range(2*p+1))
    r=dict(h=h,alpha=alpha,B=B,I0=I0,I1=I1,rem0=rem0,rem1=rem1,headroom=guard-X,denominator_pass=2*alpha*h<1)
    report['attempts'].append(r)
    accepted,et,xt,ledger=d.advance_tail(p,data,E,X,1,h,budget)
    if not r['denominator_pass']:
        assert not accepted
        r['first_failure']='2*alpha*h>=1'; log('TAGGED2_ATTEMPT',r);save();continue
    en=ceil((E+I0+h*rem0)/(1-alpha*h)); hh=B*h*en
    xn=ceil((X+hh+I1+h*rem1)/(1-2*alpha*h))
    r.update(E_prejump=en,X_prejump=xn,hessian=hh,increment=xn-X,
        guard_pass=xn<=guard,budget_pass=xn-X<=budget,
        guard_excess=xn-guard,budget_excess=xn-X-budget)
    assert bool(accepted)==(r['guard_pass'] and r['budget_pass'])
    if not accepted:
        r['first_failure']='Xn>guard' if not r['guard_pass'] else 'Xn-X>budget'
        log('TAGGED2_ATTEMPT',r);save();continue
    assert (et,xt)==(en,xn)
    end=coeffsum([(*x,h**i) for i,x in enumerate(a)]);verify(end)
    trial=[]
    accepted_center=None
    for bits in (44,48,52,56):
        if bits==44:new,info=recenter(end,len(end[1]),support(end),rate*h)
        else:new,info=exact_full_recenter_at_bits(end,bits,rate*h)
        assert not info['tail0square'] and not info['tail1square'] and info['unretained']==0
        ej0,ej1=[data['tail_remainder_coeff'][k]*h**(p+1) for k in (0,1)]
        j0,j1=info['J0']+ej0,info['J1']+ej1
        postE,postX=ceil(en+j0),ceil(xn+j1)
        rr=dict(h=h,rounding=info,expJ0=ej0,expJ1=ej1,combinedJ0=j0,combinedJ1=j1,postE=postE,postX=postX,
            round0_pass=j0<=rate*h,round1_pass=j1<=rate*h,post_guard_pass=postX<=guard)
        trial.append(rr)
        if rr['round0_pass'] and rr['round1_pass'] and rr['post_guard_pass']:
            accepted_center=(new,info,ej0,ej1,j0,j1,postE,postX)
            break
    r['rounding_attempts']=trial
    if accepted_center is None:
        r['first_failure']='recenter_jump_or_post_guard'
        log('TAGGED2_ATTEMPT',r);save();continue
    new,info,ej0,ej1,j0,j1,postE,postX=accepted_center
    record=dict(segment=74,center_input_hash=hash_map(u),start=t,end=t+h,local_step=h,steps=1,
        initialE=E,initialX=X,prejumpE=en,prejumpX=xn,postjumpE=postE,postjumpX=postX,
        change=info,expJ0=ej0,expJ1=ej1,combinedJ0=j0,combinedJ1=j1,ledger=ledger,data=data,
        attempts=trial,status='accepted_variable_h_recenter')
    extension=dict(schema='drnas-variable-h-chain-state-v2',fixed_payload=fixed_payload,fixed_center=hash_map(u0),
        initial_hash=old['initial_hash'],params=params,original_count=73,original_microintervals=2273,
        tagged_interval_count=2,previous_tagged_payload=previous_payload,previous_tagged_center=hash_map(u),
        previous_tagged_signed_payload=signed_payload,previous_tagged_signed_dependency=signed['tagged_dependency_hash'],
        previous_tagged_time=str(t),previous_tagged_E=str(E),previous_tagged_X=str(X),
        t=str(t+h),E=str(postE),X=str(postX),center_hash=hash_map(new),
        denominator=str(new[0]),coefficients=[[list(k),[str(z) for z in vv]] for k,vv in sorted(new[1].items())],
        record=encode(record))
    extension['payload_sha256']=d.canonical_hash(extension)
    d.atomic_json('extension2-state.json',extension)
    assert json.loads(src.read_text())==old
    assert read('previous','extension-state.json')==prev
    assert read('signed','p4_tagged_quarter_signed_audit.json')==signed
    verify(new)
    report.update(status='accepted separate second variable-h step',end=t+h,end_E=postE,end_X=postX,
        end_center=hash_map(new),extension_payload=extension['payload_sha256'],record=record)
    r['accepted']=True;log('TAGGED2_ATTEMPT',r);save()
    log('TAGGED2_EXTENSION_ACCEPTED',dict(h=h,t=t+h,E=postE,X=postX,center=hash_map(new),payload=extension['payload_sha256'],
        headroom=guard-postX,dyadic_bits=info['dyadic_bits']))
    break
save()
log('TAGGED2_FINAL',dict(status=report['status'],old_t=t,attempts=len(report['attempts']),end=report.get('end',t),end_X=report.get('end_X',X)))
