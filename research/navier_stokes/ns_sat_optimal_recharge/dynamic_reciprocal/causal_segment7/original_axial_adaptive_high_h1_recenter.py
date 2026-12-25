#!/usr/bin/env python3
"""Adaptive degree 4/5 original axial H1 pilot; no mathematical reset.
Exact signed full residual per local interval. Every center change adds
actual full Fourier jump norm to inherited errors. Compute caps never cut
a residual coefficient. Only permit a finite center if its exact jump fits.
"""
from original_axial_highorder_h1_exact import *
import hashlib
class ComputeLimit(Exception):pass
def hash_map(A):
    d,m=A;sha=hashlib.sha256();sha.update((str(d)+'\n').encode())
    for k,v in sorted(m.items()):sha.update((str(k)+':'+','.join(str(x) for x in v)+'\n').encode())
    return sha.hexdigest()
def support(A):return max((max(map(abs,k)) for k in A[1]),default=0)
def build(p,u0,pair_cap):
    a=[u0];cache={}
    def conv(i,j):
        if (i,j) not in cache:
            count=len(a[i][1])*len(a[j][1])
            if count>pair_cap:raise ComputeLimit(f'raw pair count {count} exceeds {pair_cap}; leave previous accepted bound intact')
            cache[i,j]=raw(a[i],a[j])
        return cache[i,j]
    def N(n):
        ops=[(*conv(i,n-i),Q(1)) for i in range(len(a)) if 0<=n-i<len(a)]
        return projection(coeffsum(ops))
    for n in range(1,p+1):
        a.append(scale(coeffsum([(*N(n-1),Q(1)),(*diffusion(a[n-1]),Q(1))]),Q(1,n)))
        verify(a[-1]);log('LOCAL_COEFF',dict(n=n,modes=len(a[-1][1]),K=support(a[-1])))
    rs=[]
    for n in range(2*p+1):
        ops=[(*N(n),Q(-1))]
        if n<=p:ops.append((*diffusion(a[n]),Q(-1)))
        if n<p:ops.append((*a[n+1],Q(n+1)))
        r=coeffsum(ops);verify(r)
        if n<p:assert not r[1]
        rs.append(r);log('LOCAL_RESIDUAL',dict(n=n,modes=len(r[1]),K=support(r)))
    data=dict(degree=p,coeff_counts=[len(x[1]) for x in a],coeff_supports=[support(x) for x in a],residual_counts=[len(x[1]) for x in rs],residual_supports=[support(x) for x in rs],
              M1=[sharp(x,1) for x in a],M2=[sharp(x,2) for x in a],R0=[sqrtceil(l2square(x,0)) for x in rs],R1=[sqrtceil(l2square(x,1)) for x in rs],
              R0square=[l2square(x,0) for x in rs],R1square=[l2square(x,1) for x in rs],coeff_hashes=[hash_map(x) for x in a],residual_hashes=[hash_map(x) for x in rs])
    return a,data
def near_div(n,d):
    # nearest integer, ties away from zero, conjugate oddness exact
    return (1 if n>=0 else -1)*((2*abs(n)+d)//(2*d))
def recenter(A,cap,Kmax,jump_limit):
    d,m=A
    # select conjugate pairs by exact H1 mass, no residual truncation
    ranked=[]
    for k,v in m.items():
        nk=tuple(-x for x in k)
        if k>nk:continue
        if max(map(abs,k))>Kmax:continue
        score=k2(k)*sum(x*x for x in v)
        ranked.append((-score,k,nk))
    ranked.sort()
    keep=set()
    for sc,k,nk in ranked:
        new={k,nk}
        if len(keep|new)>cap:break
        keep.update(new)
    selected=(d,{k:v for k,v in m.items() if k in keep})
    rounded_d=1<<44
    rounded=(rounded_d,{k:tuple(near_div(x*rounded_d,d) for x in v) for k,v in selected[1].items()})
    new=projection(reduce_map(rounded[0],{k:v for k,v in rounded[1].items() if any(v)}));verify(new)
    diff0=coeffsum([(*A,Q(1)),(*selected,Q(-1))]);diff1=coeffsum([(*selected,Q(1)),(*new,Q(-1))]);jump=coeffsum([(*A,Q(1)),(*new,Q(-1))])
    J0=sqrtceil(l2square(jump,0));J1=sqrtceil(l2square(jump,1))
    return new,dict(J0=J0,J1=J1,exactJ0square=l2square(jump,0),exactJ1square=l2square(jump,1),tail0square=l2square(diff0,0),tail1square=l2square(diff0,1),round0square=l2square(diff1,0),round1square=l2square(diff1,1),kept=len(new[1]),unretained=len(m)-len(selected[1]),K=support(new),old_hash=hash_map(A),new_hash=hash_map(new),cap=cap,Kmax=Kmax,dyadic_bits=44,passes=(J0<=jump_limit and J1<=jump_limit))
def evolve(p,data,E,X,nsteps,step,budget):
    t=Q(0);initialX=X;guard=Q(1,16000)-Q(1,10**9);actual=0
    for i in range(nsteps):
        b=t+step
        alpha=sum(x*b**j for j,x in enumerate(data['M1']));B=sum(x*b**j for j,x in enumerate(data['M2']))
        if 2*alpha*step>=1:break
        I0=sum(data['R0'][j]*(b**(j+1)-t**(j+1))/(j+1) for j in range(p,2*p+1))
        I1=sum(data['R1'][j]*(b**(j+1)-t**(j+1))/(j+1) for j in range(p,2*p+1))
        En=ceil((E+I0)/(1-alpha*step));Xn=ceil((X+B*step*En+I1)/(1-2*alpha*step))
        if Xn>guard or Xn-initialX>budget:break
        E,X,t=En,Xn,b;actual+=1
    return actual,E,X
def runpilot(p,max_segments,pair_cap):
    u=initial();verify(u);time_global=E=X=Q(0);step=Q(1,10000);jump_limit=Q(2,10**7);budget=Q(3,10**6);guard=Q(1,16000)-Q(1,10**9)
    state=dict(degree=p,step=step,max_segments=max_segments,pair_cap=pair_cap,jump_limit=jump_limit,local_error_increment=budget,guard=guard,segments=[],final=Q(0),E=E,X=X,stop='running')
    def write():
        with open(f'adaptive_high_degree{p}_exact_h1.json','w') as f:json.dump(encode(state),f,indent=2,sort_keys=True)
    for si in range(max_segments):
        log('SEGMENT_BEGIN',dict(segment=si,time=time_global,E=E,X=X,center_modes=len(u[1]),K=support(u),center_hash=hash_map(u)))
        try:a,data=build(p,u,pair_cap)
        except ComputeLimit as ex:
            state['stop']=str(ex);break
        start_E,start_X=E,X
        maxstep,Etemp,Xtemp=evolve(p,data,E,X,450 if p==5 else 320,step,budget)
        if maxstep==0:state['stop']='no next interval under carried guard/budget';break
        candidate=maxstep;accepted=None;attempts=[]
        caplist=[64,96,144,192] if p==5 else [96,144,192,256]
        while candidate>=1:
            actual,En,Xn=evolve(p,data,E,X,candidate,step,budget);assert actual==candidate
            h=step*candidate;end=coeffsum([(*x,h**j) for j,x in enumerate(a)]);verify(end)
            for cap in caplist:
                new,info=recenter(end,cap,4,jump_limit)
                attempts.append(dict(h=h,cap=cap,info=info))
                if info['passes'] and Xn+info['J1']<=guard:
                    accepted=(candidate,h,En,Xn,end,new,info);break
            if accepted:break
            candidate//=2
        if not accepted:
            # Valid last slab already proved by evolve; no attempt to use the rejected center.
            h=step*maxstep;state['segments'].append(dict(segment=si,start=time_global,end=time_global+h,initialE=E,initialX=X,prejumpE=Etemp,prejumpX=Xtemp,status='terminal_no_recenter',data=data,attempts=attempts))
            time_global+=h;E,X=Etemp,Xtemp;state['stop']='no recentered center passed exact jump/cap budget';break
        n,h,En,Xn,end,new,info=accepted
        # only combined jump charged ONCE; previous errors + actual jump.
        E=ceil(En+info['J0']);X=ceil(Xn+info['J1']);assert X<=guard
        record=dict(segment=si,start=time_global,end=time_global+h,steps=n,initialE=start_E,initialX=start_X,prejumpE=En,prejumpX=Xn,postjumpE=E,postjumpX=X,change=info,attempts=attempts,data=data,status='accepted_recenter')
        state['segments'].append(record);time_global+=h;u=new
        state.update(final=time_global,E=E,X=X);log('SEGMENT_ACCEPTED',record);write()
    else:state['stop']='requested segment count completed; further carry possible but not computed'
    state.update(final=time_global,E=E,X=X);write();log('FINAL_ADAPTIVE',dict(degree=p,final=time_global,E=E,X=X,segments=len(state['segments']),stop=state['stop'],intervals=[dict(start=r['start'],end=r['end'],status=r['status']) for r in state['segments']]))
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--degree',type=int,required=True,choices=[4,5]);ap.add_argument('--max-segments',type=int,default=3);ap.add_argument('--pair-cap',type=int,default=12000000);x=ap.parse_args();runpilot(x.degree,x.max_segments,x.pair_cap)
