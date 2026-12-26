#!/usr/bin/env python3
"""Dormant exact checkpoint order-transition adapter; no replay/reset.
Run only after completing and validating previous exact numerical certificate lane.
"""
import argparse,json,time
from pathlib import Path
import original_axial_gmp_durable_checkpoint_h1 as durable
import original_axial_gmp_segmented_resume_h1 as seg
from original_axial_highorder_h1_exact import Q,log

def promote(parent,target,newdegree):
    a=json.load(open(parent))
    oldparams=a['params']
    olddegree=oldparams['degree']
    assert olddegree<newdegree<=5, 'only historical-order promotion'
    # Existing immutable proof is loaded with its original params.
    u,state,old_payload=durable.load_checkpoint(parent,oldparams)
    assert state['degree']==olddegree and len(state['segments'])==a['accepted_count']
    newparams=dict(oldparams,degree=newdegree)
    change=dict(old_degree=olddegree,new_degree=newdegree,t=state['final'],E=state['E'],X=state['X'],
                accepted_count=len(state['segments']),center_hash=a['center_hash'],
                origin_payload_sha256=old_payload)
    state.setdefault('degree_transitions',[]).append(change)
    state['degree']=newdegree
    # Change metadata only. All inherited center coefficients, classification and
    # exact accepted segment ledger remain byte-equivalent under canonical JSON.
    b=durable.save_checkpoint(target,u,state,newparams)
    for k in ['initial_hash','center_hash','denominator','coefficients',
              'core_keys','tail_keys','t','E','X','accepted_count']:
        assert a[k]==b[k], ('inherited checkpoint changed',k)
    assert a['accepted_state']['segments']==b['accepted_state']['segments']
    assert all(v==b['params'][k] for k,v in oldparams.items() if k!='degree')
    # Prove the promoted state can be restored by normal loader with identical bytes.
    uu,ss,digest=durable.load_checkpoint(target,newparams)
    assert durable.hash_map(uu)==a['center_hash']
    assert (ss['final'],ss['E'],ss['X'])==(state['final'],state['E'],state['X'])
    log('DEGREE_PROMOTION_VERIFIED',dict(change=change,promoted_payload_sha256=digest))
    return newparams

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--parent',required=True)
    ap.add_argument('--prefix',required=True)
    ap.add_argument('--degree',type=int,default=5,choices=[4,5])
    ap.add_argument('--max-segments',type=int,default=20)
    ap.add_argument('--deadline-seconds',type=int,default=1800)
    ap.add_argument('--metadata-only',action='store_true')
    x=ap.parse_args()
    target=x.prefix+'.promoted-parent.checkpoint.json'
    np=promote(x.parent,target,x.degree)
    if x.metadata_only:return
    seg.preflight()
    seg.packed.packed_raw=seg.segmented
    durable.packed_raw=seg.segmented
    durable.whole_raw=seg.whole_guarded
    seg.deadline=time.monotonic()+x.deadline_seconds
    durable.runpilot(Q(np['threshold']),x.max_segments,np['max_bytes'],np['enrich'],
        np['force_tail'],np['degree'],Q(np['budget']),np['max_steps'],x.prefix,target,
        deadline=x.deadline_seconds)

if __name__=='__main__':main()
