#!/usr/bin/env python3
"""Exact streaming residual reconstruction, no cached pair maps/whole-time maps.
Preserve mathematical p4 history, 32MiB per packed scalar, exact residual norms.
"""
import argparse,time,gc
from original_axial_highorder_h1_exact import *
from original_axial_adaptive_h1_recenter import hash_map,support
import original_axial_gmp_durable_checkpoint_h1 as durable
import original_axial_gmp_segmented_resume_h1 as seg

def signed_streamed_retained_build(p,U,threshold,max_bytes,enrich,force_tail):
    seg.resource_guard()
    C,T,keys=durable.split(U,threshold)
    N0=projection(durable.packed_raw(U,U,diagonal=True,max_bytes=max_bytes))
    before=l2square(durable.cutkeys(N0,set(N0[1])-keys),1)
    ranked=[]
    for k,v in N0[1].items():
        nk=tuple(-x for x in k)
        if k>nk or k in keys or nk in keys:continue
        ranked.append((-k2(k)*sum(x*x for x in v),k,nk))
    ranked.sort();added=set()
    for score,k,nk in ranked:
        if len(added|{k,nk})>enrich:break
        added|={k,nk}
    del ranked
    promoted=added&set(T[1]);newkeys=added-set(U[1]);keys|=added
    after=l2square(durable.cutkeys(N0,set(N0[1])-keys),1)
    assert after<=before
    C=durable.cutkeys(U,keys);T=durable.cutkeys(U,set(U[1])-keys)
    assert durable.equal(U,coeffsum([(*C,Q(1)),(*T,Q(1))]))
    tailkeys=set(T[1]);v=[U];cc=C;tt=T;qs=[]
    # Verify same exact four-block source decomposition, one block at a time.
    block_sum=(1,{});block_counts=[];block_squares=[]
    for X,Y in [(C,C),(C,T),(T,C),(T,T)]:
        seg.resource_guard()
        rawblock=(1,{}) if not X[1] or not Y[1] else (
            raw(X,Y) if len(X[1])*len(Y[1])<=20000
            else durable.packed_raw(X,Y,diagonal=X is Y,max_bytes=max_bytes))
        b=projection(rawblock);del rawblock
        block_counts.append(len(b[1]));block_squares.append(l2square(b,1))
        block_sum=coeffsum([(*block_sum,Q(1)),(*b,Q(1))]);del b
    assert durable.equal(N0,block_sum);del block_sum
    summary=[]
    allkeys=keys|tailkeys
    early=[]
    P=[Q(0)]*(3*p+1);GA=[Q(0)]*(3*p+1)
    RP=[Q(0)]*(3*p+1);RGA=[Q(0)]*(3*p+1)
    def accumulate(n,src,target1,target2):
        ds,ms=src
        for i,(di,mi) in enumerate(v):
            a,b=(mi,ms) if len(mi)<=len(ms) else (ms,mi)
            z1=z2=0
            for k,ak in a.items():
                bk=b.get(k)
                if bk is None:continue
                q=sum(x*y for x,y in zip(ak,bk))*k2(k)
                z1+=q;z2+=q*k2(k)
            target1[i+n]+=Q(z1,di*ds);target2[i+n]+=Q(z2,di*ds)

    def record(n,r):
        verify(r)
        if n<p:assert not durable.cutkeys(r,keys)[1]
        q0=l2square(r,0);q1=l2square(r,1)
        summary.append(dict(n=n,count=len(r[1]),support=support(r),
                            R0=sqrtceil(q0),R1=sqrtceil(q1),R0square=q0,R1square=q1,
                            hash=hash_map(r)))
        log('STREAMED_RESIDUAL_EXACT',dict(n=n,count=len(r[1]),hash=summary[-1]['hash']))
    def source(n):
        seg.resource_guard()
        total=(1,{})
        for i in range(len(v)):
            j=n-i
            if i<=j<len(v):
                seg.resource_guard()
                pair=durable.pair(v,i,j,max_bytes)
                total=coeffsum([(*total,Q(1)),(*pair,Q(1))])
                del pair
        projected=projection(total)
        return projected
    # Orders 0..p-1 are produced exactly once while growing the coefficients,
    # then their actual residual is formed immediately before discarding raw map.
    for n in range(p):
        seg.resource_guard()
        s=N0 if n==0 else source(n)
        dcc=diffusion(cc)
        newc=durable.cutkeys(scale(coeffsum([(*s,Q(1)),(*dcc,Q(1))]),Q(1,n+1)),keys)
        q=durable.cutkeys(s,tailkeys) if force_tail else (1,{})
        qs.append(q)
        newt=scale(coeffsum([(*q,Q(1)),(*diffusion(tt),Q(1))]),Q(1,n+1))
        v.append(coeffsum([(*newc,Q(1)),(*newt,Q(1))]));verify(v[-1])
        r=coeffsum([(*s,Q(-1)),(*dcc,Q(-1)),(*newc,Q(n+1)),(*q,Q(1))])
        record(n,r)
        # Future coefficient support is fixed by allocated keys; retain only
        # the source/residual intersection until all coefficients exist.
        early.append((n,durable.cutkeys(s,allkeys),durable.cutkeys(r,allkeys)))
        del r,s,dcc
        if n==0:del N0
        cc,tt=newc,newt
        gc.collect()
    for n,ss,rr in early:
        accumulate(n,ss,P,GA);accumulate(n,rr,RP,RGA)
    early.clear();del ss,rr
    # Remaining orders p..2p: compute each raw temporal degree via exact
    # symmetric spatial pairs; no cache or retained nr/residue maps.
    for n in range(p,2*p+1):
        seg.resource_guard()
        s=source(n)
        ops=[(*s,Q(-1))]
        if n==p:ops.append((*diffusion(cc),Q(-1)))
        r=coeffsum(ops);record(n,r)
        accumulate(n,s,P,GA);accumulate(n,r,RP,RGA)
        if n==p:
            # Full polynomial residual contains -nu Delta(t_p), unlike
            # actual heat-center residual which treats it exactly.
            absent=scale(diffusion(tt),Q(-1));accumulate(n,absent,RP,RGA);del absent
        del r,s,ops
        gc.collect()
    assert [z['n'] for z in summary]==list(range(2*p+1))
    err=[durable.forced_error_coeff(T,qs,p,j) for j in range(3)]
    data=dict(degree=p,threshold=threshold,enrichment_modes=len(added),promoted_heat_modes=len(promoted),
        new_zero_modes=len(newkeys),promoted_amplitude_H1square=l2square(durable.cutkeys(U,promoted),1),
        force_tail=force_tail,forced_tail_q_H1squares=[l2square(q,1) for q in qs],
        exterior_forcing_before_H1square=before,exterior_forcing_after_H1square=after,
        core_modes=len(C[1]),tail_modes=len(T[1]),full_modes=len(U[1]),core_hash=hash_map(C),
        tail_hash=hash_map(T),tail0square=l2square(T,0),tail1square=l2square(T,1),
        coeff_counts=[len(x[1]) for x in v],residual_counts=[x['count'] for x in summary],
        residual_supports=[x['support'] for x in summary],R0=[x['R0'] for x in summary],
        R1=[x['R1'] for x in summary],R0square=[x['R0square'] for x in summary],
        R1square=[x['R1square'] for x in summary],M1=[sharp(x,1) for x in v],
        M2=[sharp(x,2) for x in v],M0l1=[[durable.l1mom(x,j) for x in v] for j in range(3)],
        tail_remainder_coeff=err,backend='streamed_paired_exact',packed_meta={},
        residual_hashes=[x['hash'] for x in summary],four_n0_block_counts=block_counts,
        four_n0_block_H1square=block_squares)
    return v,data,P,GA,RP,RGA


def preflight_signed():
    # Match exact original generated coefficients/metadata on both tail fixtures.
    from original_axial_moment_poly import norm_polynomials
    def tr(a):
        while len(a)>1 and a[-1]==0:a.pop()
        return a
    def pd(a):return [Q(i)*a[i] for i in range(1,len(a))]
    def combine(a,b,c):
        out=[Q(0)]*max(len(a),len(b),len(c))
        for i,x in enumerate(a):out[i]+=x/2
        for i,x in enumerate(b):out[i]+=x/1000
        for i,x in enumerate(c):out[i]-=x
        return tr(out)
    u=initial()
    for force in [False,True]:
        ref,dr=durable.retained_build(3,u,Q('0.45'),32<<20,4,force)
        v,dn,P,GA,RP,RGA=signed_streamed_retained_build(3,u,Q('0.45'),32<<20,4,force)
        assert len(ref)==len(v) and all(durable.equal(a,b) for a,b in zip(ref,v))
        assert set(dr)==set(dn)
        for k in dr:
            if k not in ('backend','packed_meta'):assert dr[k]==dn[k],k
        U,Z,A,B=norm_polynomials(v)
        assert tr(P)==combine(pd(Z),A,RP) and tr(GA)==combine(pd(A),B,RGA)
        log('SIGNED_STREAM_PREFLIGHT_PASS',dict(force_tail=force,coefficients=len(v),all_residual_hashes=dn['residual_hashes']))
