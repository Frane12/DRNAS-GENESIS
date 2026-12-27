#!/usr/bin/env python3
"""Separate variable-h one-step proof, immutable original fixed-grid prefix."""
import json, time, copy
from pathlib import Path
import original_axial_gmp_streamed_moment_resume_h1 as stream
import original_axial_gmp_durable_checkpoint_h1 as d
import original_axial_gmp_segmented_resume_h1 as seg
from original_axial_highorder_h1_exact import Q, ceil, coeffsum, verify, encode, log
from original_axial_adaptive_h1_recenter import hash_map, support, recenter
src=Path('parent/resumed_p4_2270_guard.checkpoint.json')
old=json.loads(src.read_text())
assert old['payload_sha256']=='182c90966c04b143e10f21c9169d5d25dac304a998130c9a6ff671a8cbe4a54d'
params=old['params']
u,state,digest=d.load_checkpoint(str(src),params)
assert old['accepted_count']==len(state['segments'])==73
t,E,X=state['final'],state['E'],state['X']
assert t==Q(2273,10000) and E==Q(217885629,125000000000000) and X==Q(12491046163,200000000000000)
assert hash_map(u)=='66f230a645fd7abd1b18614d5a8a6fe5934ba25b4b5643845b348509ce22bfd1'
p=params['degree']; threshold=Q(params['threshold']); budget=Q(params['budget'])
h0=Q(params['step']); guard=Q(params['guard']); rate=Q(params['jump_rate'])
assert p==4 and h0==Q(1,10000) and guard==Q(1,16000)-Q(1,10**9) and budget==Q(1,10**6)
assert params['enrich']==256 and not params['force_tail'] and threshold==Q(1,10**9)
seg.preflight(); stream.preflight()
seg.packed.packed_raw=seg.segmented
d.packed_raw=seg.segmented; d.whole_raw=seg.whole_guarded
seg.deadline=time.monotonic()+6600
a,data=stream.streamed_retained_build(p,u,threshold,params['max_bytes'],params['enrich'],params['force_tail'],with_moments=True)
data['mode']='retained_heat_tail'
assert len(a)==p+1 and len(data['R0'])==len(data['R1'])==2*p+1
assert all(data[k]==v for k,v in stream.verify_moment_metadata(a,data).items())
report=dict(schema='drnas-variable-h-single-extension-v1',parent_payload=digest,parent_center=hash_map(u),original_count=73,original_microintervals=2273,original_time=t,original_E=E,original_X=X,guard=guard,local_increment_budget=budget,step0=h0,attempts=[],data=data,status='no accepted extension',verified_prefix=True)
def save(): d.atomic_json('extension-proof.json',encode(report))
# Mirror advance_tail first-step formula exactly, with rejected inequalities exposed.
for j in range(9):
    h=h0/2**j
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
        r['first_failure']='2*alpha*h>=1'; log('VARIABLE_H_ATTEMPT',r);save();continue
    en=ceil((E+I0+h*rem0)/(1-alpha*h)); hh=B*h*en
    xn=ceil((X+hh+I1+h*rem1)/(1-2*alpha*h))
    r.update(E_prejump=en,X_prejump=xn,hessian=hh,increment=xn-X,
        guard_pass=xn<=guard,budget_pass=xn-X<=budget,
        guard_excess=xn-guard,budget_excess=xn-X-budget)
    assert bool(accepted)==(r['guard_pass'] and r['budget_pass'])
    if not accepted:
        r['first_failure']='Xn>guard' if not r['guard_pass'] else 'Xn-X>budget'
        log('VARIABLE_H_ATTEMPT',r);save();continue
    assert (et,xt)==(en,xn)
    end=coeffsum([(*x,h**i) for i,x in enumerate(a)]);verify(end)
    new,info=recenter(end,len(end[1]),support(end),rate*h)
    assert not info['tail0square'] and not info['tail1square'] and info['unretained']==0
    ej0,ej1=[data['tail_remainder_coeff'][k]*h**(p+1) for k in (0,1)]
    j0,j1=info['J0']+ej0,info['J1']+ej1
    postE,postX=ceil(en+j0),ceil(xn+j1)
    r.update(rounding=info,expJ0=ej0,expJ1=ej1,combinedJ0=j0,combinedJ1=j1,
        postE=postE,postX=postX,round0_pass=j0<=rate*h,round1_pass=j1<=rate*h,
        post_guard_pass=postX<=guard)
    if not (j0<=rate*h and j1<=rate*h and postX<=guard):
        r['first_failure']='recenter_jump_or_post_guard'
        log('VARIABLE_H_ATTEMPT',r);save();continue
    record=dict(segment=73,center_input_hash=hash_map(u),start=t,end=t+h,local_step=h,steps=1,
        initialE=E,initialX=X,prejumpE=en,prejumpX=xn,postjumpE=postE,postjumpX=postX,
        change=info,expJ0=ej0,expJ1=ej1,combinedJ0=j0,combinedJ1=j1,ledger=ledger,data=data,
        attempts=[dict(h=h,rounding=info,expJ0=ej0,expJ1=ej1,combinedJ0=j0,combinedJ1=j1)],status='accepted_variable_h_recenter')
    # The original fixed-grid checkpoint is NEVER modified, and this separate
    # state is not advertised as a fixed-grid checkpoint or new original row.
    extension=dict(schema='drnas-variable-h-single-extension-state-v1',parent_payload=digest,parent_center=hash_map(u),
        initial_hash=old['initial_hash'],params=params,original_count=73,original_microintervals=2273,
        t=str(t+h),E=str(postE),X=str(postX),center_hash=hash_map(new),
        denominator=str(new[0]),coefficients=[[list(k),[str(z) for z in vv]] for k,vv in sorted(new[1].items())],
        record=encode(record))
    extension['payload_sha256']=d.canonical_hash(extension)
    d.atomic_json('extension-state.json',extension)
    assert json.loads(src.read_text())==old # exact immutable original certified prefix
    verify(new)
    report.update(status='accepted separate variable-h step',end=t+h,end_E=postE,end_X=postX,
        end_center=hash_map(new),extension_payload=extension['payload_sha256'],record=record)
    r['accepted']=True;log('VARIABLE_H_ATTEMPT',r);save()
    log('VARIABLE_H_EXTENSION_ACCEPTED',dict(h=h,t=t+h,E=postE,X=postX,center=hash_map(new),payload=extension['payload_sha256']))
    break
save()
log('VARIABLE_H_FINAL',dict(status=report['status'],old_t=t,attempts=len(report['attempts']),end=report.get('end',t),end_X=report.get('end_X',X)))
