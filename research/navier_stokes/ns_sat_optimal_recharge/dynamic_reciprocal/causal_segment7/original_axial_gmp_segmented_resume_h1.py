#!/usr/bin/env python3
"""Exact resource-bounded spatial segmentation adapter.
No Fourier mode or temporal residual term discarded. Checkpoint params unchanged.
"""
import argparse, os, time, gc, json
from original_axial_highorder_h1_exact import *
from original_axial_adaptive_h1_recenter import ComputeLimit
import original_axial_gmp_packed_h1 as packed
import original_axial_gmp_durable_checkpoint_h1 as durable
original_pack=packed.packed_raw
original_whole=durable.whole_raw
deadline=None
rss_limit=5_500_000 # KiB, conservative vs previous 4.21 GB RSS and runner
cgroup_limit=None
try:
    rawmax=open('/sys/fs/cgroup/memory.max').read().strip()
    if rawmax!='max':
        cgroup_limit=int(rawmax)
        rss_limit=min(rss_limit,(cgroup_limit*3//4)//1024)
except (OSError,ValueError):pass

def resource_guard():
    if deadline is not None and time.monotonic()>=deadline:
        raise ComputeLimit('segmented adapter wall guard; no partial residual admitted')
    try:
        rss=next(int(s.split()[1]) for s in open('/proc/self/status') if s.startswith('VmRSS:'))
        if rss>rss_limit:
            raise ComputeLimit(f'segmented adapter RSS guard {rss}>{rss_limit} KiB; no partial residual admitted')
        if cgroup_limit:
            cur=int(open('/sys/fs/cgroup/memory.current').read())
            if cur>cgroup_limit*3//4:
                raise ComputeLimit(f'segmented adapter cgroup guard {cur}; no partial residual admitted')
    except (OSError,StopIteration,ValueError):pass

def span(A):
    return [max(k[j] for k in A[1])-min(k[j] for k in A[1]) for j in range(3)]

def partition(A):
    d,m=A
    if len(m)<2:return None
    ax=max(range(3),key=lambda j:span(A)[j])
    keys=sorted(m,key=lambda k:(k[ax],k))
    i=len(keys)//2
    # Prefer actual spatial-plane division near median if possible.
    planes=[q for q in range(1,len(keys)) if keys[q-1][ax]!=keys[q][ax]]
    if planes:i=min(planes,key=lambda q:abs(q-i))
    assert 0<i<len(keys)
    L={k:m[k] for k in keys[:i]};R={k:m[k] for k in keys[i:]}
    assert len(L)+len(R)==len(m)
    return (d,L),(d,R)

def segmented(A,B,paired=False,diagonal=False,max_bytes=32<<20,stats=None,sparse_limit=4096):
    counters=dict(calls=0,splits=0,packed_leaves=0,sparse_leaves=0)
    def rec(U,V,pair,diag):
        resource_guard()
        counters['calls']+=1
        if counters['calls']>256:
            raise ComputeLimit('segmented adapter subtree cap; no partial residual admitted')
        if not U[1] or not V[1]:return (1,{})
        try:
            x=original_pack(U,V,paired=pair,diagonal=diag,max_bytes=max_bytes)
            counters['packed_leaves']+=1
            return x
        except ComputeLimit:
            pass
        if len(U[1])*len(V[1])<=sparse_limit or (len(U[1])==1 and len(V[1])==1):
            # exact Fourier direct product; no spatial padding/truncation
            x=raw(U,V)
            if pair:x=coeffsum([(*x,Q(1)),(*raw(V,U),Q(1))])
            counters['sparse_leaves']+=1
            return x
        counters['splits']+=1
        if diag:
            parts=partition(U);assert parts is not None
            left,right=parts
            # One cross pair, which itself contains both ordered products.
            z=rec(left,left,False,True)
            z=coeffsum([(*z,Q(1)),(*rec(left,right,True,False),Q(1))])
            z=coeffsum([(*z,Q(1)),(*rec(right,right,False,True),Q(1))])
            return z
        # Ordered and symmetrized products are each bilinear.
        split_u=(len(U[1])>1 and (len(V[1])==1 or max(span(U))>=max(span(V))))
        parts=partition(U if split_u else V);assert parts is not None
        l,r=parts
        if split_u:
            z=rec(l,V,pair,False)
            return coeffsum([(*z,Q(1)),(*rec(r,V,pair,False),Q(1))])
        z=rec(U,l,pair,False)
        return coeffsum([(*z,Q(1)),(*rec(U,r,pair,False),Q(1))])
    out=rec(A,B,paired,diagonal)
    if stats is not None:stats.append(dict(segmented=True,max_scalar_bytes=max_bytes,**counters))
    if counters['splits']:
        log('SEGMENTED_CONV_EXACT',dict(input_modes=[len(A[1]),len(B[1])],
             output_modes=len(out[1]),paired=paired,diagonal=diagonal,max_scalar_bytes=max_bytes,**counters))
    return out

def whole_guarded(a,max_bytes=32<<20):
    resource_guard()
    return original_whole(a,max_bytes)

def preflight():
    u=initial();verify(u)
    a=projection(raw(u,u));verify(a)
    for U,V,pair,diag in [(u,u,False,True),(u,a,False,False),(u,a,True,False),(a,a,False,True)]:
        expected=raw(U,V)
        if pair:expected=coeffsum([(*expected,Q(1)),(*raw(V,U),Q(1))])
        plain_stats=[]
        plain=original_pack(U,V,paired=pair,diagonal=diag,stats=plain_stats)
        assert packed.equal(expected,plain)
        stats=[]
        # Deliberately 3/4 of its exact packed size and small direct leaf threshold force
        # genuine partition, then recombine every ordered coefficient exactly.
        actual=segmented(U,V,paired=pair,diagonal=diag,max_bytes=plain_stats[-1]['scalar_bytes']*3//4,stats=stats,sparse_limit=4)
        assert stats[-1]['splits']>0 and packed.equal(actual,expected)
        log('SEGMENTED_PREFLIGHT',stats[-1])
    print('SEGMENTED_PREFLIGHT_EXACT_PASS ordered, symmetric unequal and diagonal',flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--threshold',default='1e-9')
    ap.add_argument('--max-segments',type=int,default=20)
    ap.add_argument('--max-bytes',type=int,default=32<<20)
    ap.add_argument('--enrich',type=int,default=256)
    ap.add_argument('--force-tail',type=int,choices=[0,1],default=0)
    ap.add_argument('--degree',type=int,choices=[3,4,5],default=4)
    ap.add_argument('--budget',default='1e-6')
    ap.add_argument('--max-steps',type=int,default=100)
    ap.add_argument('--prefix',required=True)
    ap.add_argument('--resume',required=True)
    ap.add_argument('--deadline-seconds',type=int,default=1800)
    x=ap.parse_args()
    preflight()
    packed.packed_raw=segmented
    durable.packed_raw=segmented
    durable.whole_raw=whole_guarded
    deadline=time.monotonic()+x.deadline_seconds
    log('SEGMENTED_RESOURCE_POLICY',dict(rss_limit_kib=rss_limit,cgroup_limit_bytes=cgroup_limit,
        deadline_seconds=x.deadline_seconds,max_scalar_bytes=x.max_bytes))
    durable.runpilot(Q(x.threshold),x.max_segments,x.max_bytes,x.enrich,bool(x.force_tail),
        x.degree,Q(x.budget),x.max_steps,x.prefix,x.resume,x.deadline_seconds)
