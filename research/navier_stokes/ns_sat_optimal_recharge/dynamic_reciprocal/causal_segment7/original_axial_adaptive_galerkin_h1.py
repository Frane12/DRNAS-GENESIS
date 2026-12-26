#!/usr/bin/env python3
"""Galerkin polynomial *center* with exact full residual exterior, no reset.
Only the approximate Taylor coefficients are restricted to K. Every
generated residual mode and temporal power (including n<p) is charged.
"""
from original_axial_highorder_h1_exact import *
from original_axial_adaptive_h1_recenter import hash_map,support,recenter,ComputeLimit
from original_axial_adaptive_packed_h1 import packed_raw,test as test_spatial
from original_axial_whole_time_packed import whole_raw,equal
def cut(A,K):return reduce_map(A[0],{k:v for k,v in A[1].items() if max(map(abs,k))<=K})
def raw_pair(a,i,j,max_bytes):
    count=len(a[i][1])*len(a[j][1])
    if count<=20000:
        r=raw(a[i],a[j])
        if i!=j:r=coeffsum([(*r,Q(1)),(*raw(a[j],a[i]),Q(1))])
        return r
    return packed_raw(a[i],a[j],paired=i!=j,diagonal=i==j,max_bytes=max_bytes)
def test_whole():
    a=[initial()]
    for n in range(1,3):
        nr=coeffsum([(*raw_pair(a,i,n-1-i,32<<20),Q(1)) for i in range(n) if i<=n-1-i])
        a.append(scale(coeffsum([(*projection(nr),Q(1)),(*diffusion(a[n-1]),Q(1))]),Q(1,n)))
    out,meta=whole_raw(a)
    for n,r in enumerate(out):
        d=coeffsum([(*raw_pair(a,i,n-i,32<<20),Q(1)) for i in range(3) if i<=n-i<3]);assert equal(r,d)
    print('WHOLE_PREFLIGHT exact all 5 raw time coefficients',flush=True)
def build(p,u0,K,max_bytes):
    assert support(u0)<=K
    a=[u0];cache={}
    def cp(i,j):
        if (i,j) not in cache:cache[i,j]=raw_pair(a,i,j,max_bytes)
        return cache[i,j]
    def Nraw(n):return coeffsum([(*cp(i,n-i),Q(1)) for i in range(len(a)) if i<=n-i<len(a)])
    for n in range(1,p+1):
        full=scale(coeffsum([(*projection(Nraw(n-1)),Q(1)),(*diffusion(a[n-1]),Q(1))]),Q(1,n))
        a.append(cut(full,K));verify(a[-1]);log('GALERKIN_COEFF',dict(n=n,modes=len(a[-1][1]),full_modes=len(full[1]),K=support(a[-1]),outside_centermodes=len(full[1])-len(a[-1][1])))
    packed_meta={}
    try:
        nr,packed_meta=whole_raw(a,max_bytes)
        # Recheck all coefficients used in the center recurrence, exact equality.
        for n in range(p):assert equal(nr[n],Nraw(n))
        backend='whole_time'
    except ComputeLimit as ex:
        log('WHOLE_CAP_PAIR_FALLBACK',dict(reason=str(ex)))
        nr=[Nraw(n) for n in range(2*p+1)];backend='paired'
    residues=[]
    for n in range(2*p+1):
        ops=[(*projection(nr[n]),Q(-1))]
        if n<=p:ops.append((*diffusion(a[n]),Q(-1)))
        if n<p:ops.append((*a[n+1],Q(n+1)))
        r=coeffsum(ops);verify(r)
        # Correct test is low-order residual zero INSIDE the center, not all modes.
        if n<p:assert not cut(r,K)[1]
        residues.append(r);log('FULL_RESIDUAL',dict(n=n,modes=len(r[1]),K=support(r),inside=len(cut(r,K)[1])))
    data=dict(degree=p,K=K,coeff_counts=[len(x[1]) for x in a],coeff_supports=[support(x) for x in a],residual_counts=[len(x[1]) for x in residues],residual_supports=[support(x) for x in residues],residual_inside=[len(cut(x,K)[1]) for x in residues],backend=backend,packed_meta=packed_meta,
              M1=[sharp(x,1) for x in a],M2=[sharp(x,2) for x in a],R0=[sqrtceil(l2square(x,0)) for x in residues],R1=[sqrtceil(l2square(x,1)) for x in residues],
              R0square=[l2square(x,0) for x in residues],R1square=[l2square(x,1) for x in residues],coeff_hashes=[hash_map(x) for x in a],residual_hashes=[hash_map(x) for x in residues])
    return a,data
def evolve_all(p,data,E,X,nsteps,step,budget):
    t=Q(0);initialX=X;guard=Q(1,16000)-Q(1,10**9);actual=0;direct0=Q(0);direct1=Q(0);hess=Q(0)
    for i in range(nsteps):
        b=t+step
        alpha=sum(x*b**j for j,x in enumerate(data['M1']));B=sum(x*b**j for j,x in enumerate(data['M2']))
        if 2*alpha*step>=1:break
        I0=sum(data['R0'][j]*(b**(j+1)-t**(j+1))/(j+1) for j in range(0,2*p+1))
        I1=sum(data['R1'][j]*(b**(j+1)-t**(j+1))/(j+1) for j in range(0,2*p+1))
        En=ceil((E+I0)/(1-alpha*step));H=B*step*En;Xn=ceil((X+H+I1)/(1-2*alpha*step))
        if Xn>guard or Xn-initialX>budget:break
        E,X,t=En,Xn,b;actual+=1;direct0+=I0;direct1+=I1;hess+=H
    return actual,E,X,dict(directR0=direct0,directR1=direct1,hessian=hess,strain_plus_round=X-initialX-direct1-hess,rounding_upper=actual*Q(1,10**15))
def runpilot(p,max_segments,max_bytes):
    test_spatial();test_whole()
    u=initial();verify(u);time_global=E=X=Q(0);step=Q(1,10000);jump_rate=Q(2,100000);budget=Q(3,10**6);guard=Q(1,16000)-Q(1,10**9);K0=p+1;K=K0
    state=dict(degree=p,step=step,max_segments=max_segments,packed_scalar_cap=max_bytes,jump_rate=jump_rate,local_error_increment=budget,guard=guard,K0=K0,segments=[],final=Q(0),E=E,X=X,stop='running')
    def write():
        with open(f'adaptive_galerkin_degree{p}_exact_h1.json','w') as f:json.dump(encode(state),f,indent=2,sort_keys=True)
    for si in range(max_segments):
        log('SEGMENT_BEGIN',dict(segment=si,time=time_global,E=E,X=X,center_modes=len(u[1]),K=support(u),center_hash=hash_map(u)))
        start_E,start_X=E,X;chosen=None;Kattempts=[]
        for Ktest in range(K,min(K0+1,K+1)+1):
            try:a,data=build(p,u,Ktest,max_bytes)
            except ComputeLimit as ex:
                Kattempts.append(dict(K=Ktest,stop=str(ex)));break
            maxstep,Etemp,Xtemp,ledger=evolve_all(p,data,E,X,300 if p==5 else 220,step,budget)
            Kattempts.append(dict(K=Ktest,maxstep=maxstep,ledger=ledger,data=data))
            if chosen is None or maxstep>chosen[0]:chosen=(maxstep,Etemp,Xtemp,a,data,ledger,Ktest)
            if maxstep>=50:break
        if not chosen or not chosen[0]:state['stop']='no next interval under full residual and carried guard';break
        maxstep,Etemp,Xtemp,a,data,ledger,K=chosen
        candidate=maxstep;accepted=None;attempts=[]
        while candidate>=1:
            actual,En,Xn,ledger=evolve_all(p,data,E,X,candidate,step,budget);assert actual==candidate
            h=step*candidate;end=coeffsum([(*x,h**j) for j,x in enumerate(a)]);verify(end)
            new,info=recenter(end,(2*K+1)**3,K,jump_rate*h)
            attempts.append(dict(h=h,info=info))
            if info['passes'] and Xn+info['J1']<=guard:
                accepted=(candidate,h,En,Xn,new,info,ledger);break
            candidate//=2
        if not accepted:
            h=step*maxstep;state['segments'].append(dict(segment=si,start=time_global,end=time_global+h,initialE=E,initialX=X,prejumpE=Etemp,prejumpX=Xtemp,status='terminal_no_recenter',data=data,attempts=attempts,Kattempts=Kattempts))
            time_global+=h;E,X=Etemp,Xtemp;state['stop']='no recentered center passed exact h-dependent jump budget';break
        n,h,En,Xn,new,info,ledger=accepted
        E=ceil(En+info['J0']);X=ceil(Xn+info['J1']);assert X<=guard and info['J1']<=jump_rate*h and info['J0']<=jump_rate*h
        record=dict(segment=si,K=K,start=time_global,end=time_global+h,steps=n,initialE=start_E,initialX=start_X,prejumpE=En,prejumpX=Xn,postjumpE=E,postjumpX=X,ledger=ledger,change=info,attempts=attempts,data=data,Kattempts=Kattempts,status='accepted_recenter')
        state['segments'].append(record);time_global+=h;u=new
        state.update(final=time_global,E=E,X=X);log('SEGMENT_ACCEPTED',record);write()
    else:state['stop']='requested segment count completed; further carry possible but not computed'
    state.update(final=time_global,E=E,X=X);write();log('FINAL_ADAPTIVE_GALERKIN',dict(degree=p,final=time_global,E=E,X=X,segments=len(state['segments']),stop=state['stop'],intervals=[dict(start=r['start'],end=r['end'],status=r['status']) for r in state['segments']]))
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--degree',type=int,required=True,choices=[4,5]);ap.add_argument('--max-segments',type=int,default=5);ap.add_argument('--max-bytes',type=int,default=32<<20);x=ap.parse_args();runpilot(x.degree,x.max_segments,x.max_bytes)
