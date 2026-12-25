#!/usr/bin/env python3
"""Retained spectral tail pilot: linear heat evolution with certified exponential
remainder; exact full core-core/core-tail/tail-tail polynomial residual.
All tail modes persist explicitly; no repeated omission charge.
"""
from original_axial_highorder_h1_exact import *
from original_axial_adaptive_h1_recenter import hash_map,support,recenter,ComputeLimit,evolve
from original_axial_gmp_packed_h1 import build as full_build,packed_raw,test as test_spatial
from original_axial_gmp_whole_time_packed import whole_raw,equal
from original_axial_adaptive_galerkin_h1 import test_whole
def cutkeys(A,keys):return reduce_map(A[0],{k:v for k,v in A[1].items() if k in keys})
def split(A,threshold):
    d,m=A
    corekeys={k for k,v in m.items() if Q(k2(k)*sum(x*x for x in v),d*d)>threshold*threshold or not k2(k)}
    C=cutkeys(A,corekeys);T=cutkeys(A,set(m)-corekeys);verify(C);verify(T)
    assert equal(A,coeffsum([(*C,Q(1)),(*T,Q(1))]))
    return C,T,corekeys
def tail_coeff(T,p):
    d,m=T;out=[]
    for j in range(p+1):
        dj=d*1000**j*math.factorial(j)
        out.append(reduce_map(dj,{k:tuple(x*(-k2(k))**j for x in v) for k,v in m.items()}))
    return out
def tail_error_coeff(T,p,j):
    # ||D^j (exp−Taylor_p) T||_{Fourier l1} <= C_j s^(p+1)
    d,m=T
    return sum((sqrtceil(Q(sum(x*x for x in v),d*d))*sum(abs(x) for x in k)**j*Q(k2(k),1000)**(p+1)/math.factorial(p+1) for k,v in m.items()),Q(0))
def l1mom(A,j):
    # Euclidean |k|^j <= |k|_1^j, vector norm upper by exact sqrtceil
    d,m=A;return sum((sum(abs(x) for x in k)**j*sqrtceil(Q(sum(x*x for x in v),d*d)) for k,v in m.items()),Q(0))
def pair(a,i,j,max_bytes):
    if len(a[i][1])*len(a[j][1])<=20000:
        r=raw(a[i],a[j])
        if i!=j:r=coeffsum([(*r,Q(1)),(*raw(a[j],a[i]),Q(1))])
        return r
    return packed_raw(a[i],a[j],paired=i!=j,diagonal=i==j,max_bytes=max_bytes)
def forced_error_coeff(T,qs,p,j):
    # Taylor remainder of exact forced heat: initial term plus exact Duhamel
    # q_n integration remainder. Every term has s^(p+1) outside.
    out=tail_error_coeff(T,p,j)
    for n,(d,m) in enumerate(qs):
        out+=sum((sqrtceil(Q(sum(x*x for x in v),d*d))*sum(abs(x) for x in k)**j*Q(k2(k),1000)**(p-n)*Q(math.factorial(n),math.factorial(p+1)) for k,v in m.items()),Q(0))
    return out

def retained_build(p,U,threshold,max_bytes,enrich,force_tail):
    C,T,keys=split(U,threshold)
    N0=projection(packed_raw(U,U,diagonal=True,max_bytes=max_bytes));before=cutkeys(N0,set(N0[1])-keys)
    ranked=[]
    for k,v in N0[1].items():
        nk=tuple(-x for x in k)
        if k>nk or k in keys or nk in keys:continue
        ranked.append((-k2(k)*sum(x*x for x in v),k,nk))
    ranked.sort();added=set()
    for score,k,nk in ranked:
        if len(added|{k,nk})>enrich:break
        added|={k,nk}
    promoted=added&set(T[1]);newkeys=added-set(U[1])
    keys|=added;after=cutkeys(N0,set(N0[1])-keys)
    assert l2square(after,1)<=l2square(before,1)
    # Existing amplitudes are moved unchanged into active class (no physical jump).
    C=cutkeys(U,keys);T=cutkeys(U,set(U[1])-keys)
    assert equal(U,coeffsum([(*C,Q(1)),(*T,Q(1))]))
    tailkeys=set(T[1]);tc=[T];qs=[];c=[C];v=[U];cache={}
    def cp(i,j):
        if (i,j) not in cache:cache[i,j]=pair(v,i,j,max_bytes)
        return cache[i,j]
    def Nraw(n):return coeffsum([(*cp(i,n-i),Q(1)) for i in range(len(v)) if i<=n-i<len(v)])
    for n in range(1,p+1):
        source=projection(Nraw(n-1))
        cc=scale(coeffsum([(*source,Q(1)),(*diffusion(c[-1]),Q(1))]),Q(1,n))
        q=cutkeys(source,tailkeys) if force_tail else (1,{})
        qs.append(q)
        tc.append(scale(coeffsum([(*q,Q(1)),(*diffusion(tc[-1]),Q(1))]),Q(1,n)))
        c.append(cutkeys(cc,keys));v.append(coeffsum([(*c[-1],Q(1)),(*tc[n],Q(1))]));verify(v[-1])
    try:
        nr,meta=whole_raw(v,max_bytes)
        for n in range(p):assert equal(nr[n],Nraw(n))
        backend='whole_time'
    except ComputeLimit:
        nr=[Nraw(n) for n in range(2*p+1)];meta={};backend='paired'
    residues=[]
    for n in range(2*p+1):
        # true v = core polynomial + exact exponential tail, tail_t−νΔtail cancels
        # r_poly = core_t−νΔcore−N(v_poly,v_poly); actual error only nonlinear delta-tail.
        ops=[(*projection(nr[n]),Q(-1))]
        if n<=p:ops.append((*diffusion(c[n]),Q(-1)))
        if n<p:
            ops.append((*c[n+1],Q(n+1)))
            ops.append((*qs[n],Q(1)))
        r=coeffsum(ops);verify(r)
        if n<p:assert not cutkeys(r,keys)[1]
        residues.append(r)
    # Verify exact independent core-core/core-tail/tail-core/tail-tail sum at n=0.
    # This is stronger than treating tail damping as deletion. All higher products
    # are included by the exact whole polynomial equality above.
    blocks=[projection(coeffsum([(*raw(C,C),Q(1))])),projection(coeffsum([(*raw(C,T),Q(1))])),projection(coeffsum([(*raw(T,C),Q(1))])),projection(coeffsum([(*raw(T,T),Q(1))]))]
    assert equal(projection(nr[0]),coeffsum([(*b,Q(1)) for b in blocks]))
    # T(t) difference from Taylor_p, C_j positive all spectral moments retained.
    err=[forced_error_coeff(T,qs,p,j) for j in range(3)]
    data=dict(degree=p,threshold=threshold,enrichment_modes=len(added),promoted_heat_modes=len(promoted),new_zero_modes=len(newkeys),promoted_amplitude_H1square=l2square(cutkeys(U,promoted),1),force_tail=force_tail,forced_tail_q_H1squares=[l2square(q,1) for q in qs],exterior_forcing_before_H1square=l2square(before,1),exterior_forcing_after_H1square=l2square(after,1),core_modes=len(C[1]),tail_modes=len(T[1]),full_modes=len(U[1]),core_hash=hash_map(C),tail_hash=hash_map(T),tail0square=l2square(T,0),tail1square=l2square(T,1),
              coeff_counts=[len(x[1]) for x in v],residual_counts=[len(x[1]) for x in residues],residual_supports=[support(x) for x in residues],R0=[sqrtceil(l2square(x,0)) for x in residues],R1=[sqrtceil(l2square(x,1)) for x in residues],
              R0square=[l2square(x,0) for x in residues],R1square=[l2square(x,1) for x in residues],M1=[sharp(x,1) for x in v],M2=[sharp(x,2) for x in v],M0l1=[[l1mom(x,j) for x in v] for j in range(3)],
              tail_remainder_coeff=err,backend=backend,packed_meta=meta,residual_hashes=[hash_map(x) for x in residues],four_n0_block_counts=[len(x[1]) for x in blocks],four_n0_block_H1square=[l2square(x,1) for x in blocks])
    return v,data

def advance_tail(p,data,E,X,nsteps,step,budget):
    t=Q(0);initialX=X;guard=Q(1,16000)-Q(1,10**9);actual=0;direct0=Q(0);direct1=Q(0);exp0=Q(0);exp1=Q(0);hess=Q(0)
    for i in range(nsteps):
        b=t+step
        d0,d1,d2=[x*b**(p+1) for x in data['tail_remainder_coeff']]
        M0,M1,M2=[sum(x*b**j for j,x in enumerate(z)) for z in data['M0l1']]
        # Both mixed nonlinear products plus tail-tail delta. All inequalities
        # use Fourier l1 and hence also bound L2/H1 by triangle; no untracked mode.
        rem0=d0*M1+M0*d1+d0*d1
        rem1=d1*M1+d0*M2+M1*d1+M0*d2+d1*d1+d0*d2
        alpha=sum(x*b**j for j,x in enumerate(data['M1']))+d1
        B=sum(x*b**j for j,x in enumerate(data['M2']))+d2
        if 2*alpha*step>=1:break
        I0=sum(data['R0'][j]*(b**(j+1)-t**(j+1))/(j+1) for j in range(0,2*p+1))
        I1=sum(data['R1'][j]*(b**(j+1)-t**(j+1))/(j+1) for j in range(0,2*p+1))
        En=ceil((E+I0+step*rem0)/(1-alpha*step));H=B*step*En;Xn=ceil((X+H+I1+step*rem1)/(1-2*alpha*step))
        if Xn>guard or Xn-initialX>budget:break
        E,X,t=En,Xn,b;actual+=1;direct0+=I0;direct1+=I1;exp0+=step*rem0;exp1+=step*rem1;hess+=H
    return actual,E,X,dict(directR0=direct0,directR1=direct1,tail_exp_nonlinear_R0=exp0,tail_exp_nonlinear_R1=exp1,hessian=hess,strain_plus_round=X-initialX-direct1-exp1-hess,rounding_upper=actual*Q(1,10**15))
import os,hashlib,time,tempfile

def atomic_json(path,obj):
    parent=os.path.dirname(os.path.abspath(path));os.makedirs(parent,exist_ok=True)
    fd,tmp=tempfile.mkstemp(prefix='.carry-',dir=parent)
    try:
        with os.fdopen(fd,'w') as f:
            json.dump(obj,f,sort_keys=True,separators=(',',':'));f.flush();os.fsync(f.fileno())
        os.replace(tmp,path)
        d=os.open(parent,os.O_DIRECTORY)
        try:os.fsync(d)
        finally:os.close(d)
    finally:
        if os.path.exists(tmp):os.unlink(tmp)
def decode_state(x):
    if isinstance(x,dict):
        if set(x)=={'exact','preview'}:return Q(x['exact'])
        return {k:decode_state(v) for k,v in x.items()}
    if isinstance(x,list):return [decode_state(v) for v in x]
    return x
def canonical_hash(obj):
    return hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def save_checkpoint(path,u,state,params):
    verify(u);d,m=u;C,T,keys=split(u,Q(params['threshold']))
    assert equal(u,coeffsum([(*C,Q(1)),(*T,Q(1))]))
    rows=[[list(k),[str(z) for z in v]] for k,v in sorted(m.items())]
    obj=dict(schema='drnas-rational-carry-v1',params=params,initial_hash=hash_map(initial()),center_hash=hash_map(u),
             denominator=str(d),coefficients=rows,core_keys=[list(k) for k in sorted(C[1])],tail_keys=[list(k) for k in sorted(T[1])],
             t=str(state['final']),E=str(state['E']),X=str(state['X']),accepted_count=len(state['segments']),accepted_state=encode(state))
    obj['payload_sha256']=canonical_hash(obj);atomic_json(path,obj)
    return obj
def load_checkpoint(path,params):
    with open(path) as f:obj=json.load(f)
    digest=obj.pop('payload_sha256');assert canonical_hash(obj)==digest
    assert obj['schema']=='drnas-rational-carry-v1' and obj['params']==params and obj['initial_hash']==hash_map(initial())
    rows=obj['coefficients'];m={tuple(k):tuple(int(z) for z in v) for k,v in rows};assert len(m)==len(rows)
    u=(int(obj['denominator']),m);verify(u);assert hash_map(u)==obj['center_hash']
    C,T,keys=split(u,Q(params['threshold']));assert obj['core_keys']==[list(k) for k in sorted(C[1])] and obj['tail_keys']==[list(k) for k in sorted(T[1])]
    assert equal(u,coeffsum([(*C,Q(1)),(*T,Q(1))]))
    state=decode_state(obj['accepted_state']);segs=state['segments']
    assert len(segs)==obj['accepted_count'] and all(z['status']=='accepted_recenter' for z in segs)
    t,E,X=Q(0),Q(0),Q(0);prevhash=hash_map(initial());guard=state['guard']
    for i,z in enumerate(segs):
        assert z['segment']==i and z['start']==t and z['initialE']==E and z['initialX']==X
        assert z['end']>t and z['steps']*state['step']==z['end']-t
        assert z['change']['tail0square']==0 and z['change']['tail1square']==0 and z['change']['unretained']==0
        assert z['combinedJ0']==z['change']['J0']+z['expJ0'] and z['combinedJ1']==z['change']['J1']+z['expJ1']
        assert z['combinedJ0']<=state['jump_rate']*(z['end']-t) and z['combinedJ1']<=state['jump_rate']*(z['end']-t)
        assert z['postjumpE']==ceil(z['prejumpE']+z['combinedJ0']) and z['postjumpX']==ceil(z['prejumpX']+z['combinedJ1'])<=guard
        assert z['center_input_hash']==prevhash
        t,E,X=z['end'],z['postjumpE'],z['postjumpX'];prevhash=z['change']['new_hash']
    assert prevhash==obj['center_hash'] and t==Q(obj['t'])==state['final'] and E==Q(obj['E'])==state['E'] and X==Q(obj['X'])==state['X']
    return u,state,digest
def runpilot(threshold,max_segments,max_bytes,enrich,force_tail,p,budget,max_steps,outprefix,resume=None,deadline=1400):
    test_spatial();test_whole();u=initial();verify(u);time_global=E=X=Q(0);step=Q(1,10000);jump_rate=Q(2,100000);guard=Q(1,16000)-Q(1,10**9)
    state=dict(degree=p,threshold=threshold,enrich=enrich,force_tail=force_tail,step=step,max_segments=max_segments,packed_scalar_cap=max_bytes,jump_rate=jump_rate,local_error_increment=budget,guard=guard,segments=[],final=Q(0),E=E,X=X,stop='running')
    params=dict(degree=p,threshold=str(threshold),enrich=enrich,force_tail=force_tail,budget=str(budget),max_steps=max_steps,max_bytes=max_bytes,step=str(step),jump_rate=str(jump_rate),guard=str(guard))
    starttime=time.monotonic()
    if resume:
        u,state,digest=load_checkpoint(resume,params);time_global,E,X=state['final'],state['E'],state['X']
        state['stop']='running';log('RESUME_VERIFIED',dict(t=time_global,E=E,X=X,center_hash=hash_map(u),payload_sha256=digest,accepted_count=len(state['segments'])))
    begin=len(state['segments']);state['max_segments']=begin+max_segments
    def write():atomic_json(outprefix+'.ledger.json',encode(state))
    # Persist initial/resumed exact state before computation; accepted-only checkpoint never overwritten by terminal-no-recenter.
    save_checkpoint(outprefix+'.checkpoint.json',u,state,params);write()
    for si in range(begin,begin+max_segments):
        if time.monotonic()-starttime>=deadline:state['stop']='wall-time stop before fresh segment; last accepted checkpoint preserved';break
        input_hash=hash_map(u)
        log('SEGMENT_BEGIN',dict(segment=si,time=time_global,E=E,X=X,center_modes=len(u[1]),K=support(u),center_hash=hash_map(u)))
        start_E,start_X=E,X
        try:
            if si==0 or threshold==0:
                a,data=full_build(p,u,max_bytes)
                data['tail_remainder_coeff']=[Q(0)]*3;data['M0l1']=[[l1mom(x,j) for x in a] for j in range(3)]
                data.update(core_modes=len(u[1]),tail_modes=0,threshold=threshold,full_modes=len(u[1]),mode='full_no_spatial_truncation')
            else:
                a,data=retained_build(p,u,threshold,max_bytes,enrich,force_tail);data['mode']='retained_heat_tail'
        except ComputeLimit as ex:state['stop']=str(ex);break
        maxstep,Etemp,Xtemp,ledger=advance_tail(p,data,E,X,max_steps,step,budget)
        if not maxstep:state['stop']='no next interval under full residual and carried guard';break
        candidate=maxstep;accepted=None;attempts=[]
        while candidate>=1:
            actual,En,Xn,ledger=advance_tail(p,data,E,X,candidate,step,budget);assert actual==candidate
            h=step*candidate;end=coeffsum([(*x,h**j) for j,x in enumerate(a)]);verify(end)
            # Exact exponential value error at endpoint: only decayed tail eval
            # remainder is charged, NOT full retained tail amplitude.
            expJ0=data['tail_remainder_coeff'][0]*h**(p+1);expJ1=data['tail_remainder_coeff'][1]*h**(p+1)
            new,info=recenter(end,len(end[1]),support(end),jump_rate*h)
            assert not info['tail0square'] and not info['tail1square'],'no represented mode dropped by recenter'
            combined0=info['J0']+expJ0;combined1=info['J1']+expJ1
            attempts.append(dict(h=h,rounding=info,expJ0=expJ0,expJ1=expJ1,combinedJ0=combined0,combinedJ1=combined1))
            if combined0<=jump_rate*h and combined1<=jump_rate*h and Xn+combined1<=guard:
                accepted=(h,actual,En,Xn,new,info,ledger,expJ0,expJ1,combined0,combined1);break
            candidate//=2
        if not accepted:
            h=step*maxstep;state['segments'].append(dict(segment=si,start=time_global,end=time_global+h,initialE=E,initialX=X,prejumpE=Etemp,prejumpX=Xtemp,status='terminal_no_recenter',data=data,attempts=attempts))
            time_global+=h;E,X=Etemp,Xtemp;state['stop']='no recentered center passed exact h-dependent jump budget';break
        h,n,En,Xn,new,info,ledger,expJ0,expJ1,combined0,combined1=accepted
        E=ceil(En+combined0);X=ceil(Xn+combined1);assert X<=guard and combined1<=jump_rate*h and combined0<=jump_rate*h
        record=dict(segment=si,center_input_hash=input_hash,start=time_global,end=time_global+h,steps=n,initialE=start_E,initialX=start_X,prejumpE=En,prejumpX=Xn,postjumpE=E,postjumpX=X,change=info,expJ0=expJ0,expJ1=expJ1,combinedJ0=combined0,combinedJ1=combined1,ledger=ledger,data=data,attempts=attempts,status='accepted_recenter')
        state['segments'].append(record);time_global+=h;u=new
        state.update(final=time_global,E=E,X=X);save_checkpoint(outprefix+'.checkpoint.json',u,state,params);write();log('SEGMENT_ACCEPTED',record)
    else:state['stop']='requested segment count completed; further carry possible but not computed'
    state.update(final=time_global,E=E,X=X);write();log('FINAL_GMP_HIGHORDER_CARRY',dict(degree=p,threshold=threshold,enrich=enrich,force_tail=force_tail,final=time_global,E=E,X=X,segments=len(state['segments']),stop=state['stop'],intervals=[dict(start=r['start'],end=r['end'],status=r['status']) for r in state['segments']]))
def fixture():
    # One uninterrupted two-segment exact p3 carry versus one segment then file-only resume.
    args=(Q('1e-9'),32<<20,128,False,3,Q('3e-6'),10)
    with tempfile.TemporaryDirectory() as d:
        a,b,c=[os.path.join(d,n) for n in ('straight','split1','split2')]
        runpilot(args[0],2,*args[1:],a,deadline=600)
        runpilot(args[0],1,*args[1:],b,deadline=600)
        runpilot(args[0],1,*args[1:],c,resume=b+'.checkpoint.json',deadline=600)
        one=json.load(open(a+'.checkpoint.json'));two=json.load(open(c+'.checkpoint.json'))
        assert one['accepted_count']==two['accepted_count']==2 and one['t']==two['t'] and one['E']==two['E'] and one['X']==two['X']
        assert one['center_hash']==two['center_hash'] and one['denominator']==two['denominator'] and one['coefficients']==two['coefficients']
        assert one['core_keys']==two['core_keys'] and one['tail_keys']==two['tail_keys']
        assert one['accepted_state']['segments']==two['accepted_state']['segments']
        log('RESUME_FIXTURE_EXACT_PASS',dict(t=one['t'],E=one['E'],X=one['X'],center_hash=one['center_hash'],mode_count=len(one['coefficients']),segments=2,comparison='exact coefficient map, denominator, partitions, E/X and each accepted segment'))
        atomic_json('resume_fixture_verified.json',dict(t=one['t'],E=one['E'],X=one['X'],center_hash=one['center_hash'],mode_count=len(one['coefficients']),segments=2,status='PASS'))
if __name__=='__main__':
    import sys
    if '--fixture' in sys.argv:fixture()
    else:
        ap=argparse.ArgumentParser();ap.add_argument('--threshold',type=str,default='1e-9');ap.add_argument('--max-segments',type=int,default=20);ap.add_argument('--max-bytes',type=int,default=32<<20);ap.add_argument('--enrich',type=int,default=256);ap.add_argument('--force-tail',type=int,default=0,choices=[0,1]);ap.add_argument('--degree',type=int,default=4,choices=[3,4,5]);ap.add_argument('--budget',type=str,default='1e-6');ap.add_argument('--max-steps',type=int,default=100);ap.add_argument('--prefix',default='durable_p4');ap.add_argument('--resume');ap.add_argument('--deadline-seconds',type=int,default=1400);x=ap.parse_args();runpilot(Q(x.threshold),x.max_segments,x.max_bytes,x.enrich,bool(x.force_tail),x.degree,Q(x.budget),x.max_steps,x.prefix,x.resume,x.deadline_seconds)
