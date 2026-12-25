#!/usr/bin/env python3
"""Exact signed packed Kronecker Fourier convolution with balanced, carry-safe digits.
No FFT rounding or spatial aliasing. Solenoidal flux symmetry halves paired orders.
"""
from original_axial_highorder_h1_exact import *
from original_axial_adaptive_h1_recenter import hash_map,support,recenter,evolve,ComputeLimit
import hashlib
from gmpy2 import mpz, version as gmp_version

def mul_exact(a,b):
    if max(abs(a).bit_length(),abs(b).bit_length())<4096:return a*b
    return int(mpz(a)*mpz(b))


def bounds(m):
    return [min(k[j] for k in m) for j in range(3)],[max(k[j] for k in m) for j in range(3)]
def unpack(P,N,block,bits):
    # one exact byte conversion; balanced digit borrow/carry recovered left-to-right
    B=1<<bits;half=B>>1;carry=0
    data=P.to_bytes((N+1)*block,'little',signed=True)
    out=[]
    for i in range(N):
        d=int.from_bytes(data[i*block:(i+1)*block],'little')+carry
        if d>=half:d-=B;carry=1
        else:carry=0
        out.append(d)
    top=int.from_bytes(data[N*block:(N+1)*block],'little')+carry
    if top>=half:top-=B
    assert top==0,'balanced decoder overflow'
    return out

def packed_raw(A,B,paired=False,diagonal=False,max_bytes=32<<20,stats=None):
    da,ma=A;db,mb=B
    if not ma or not mb:return 1,{}
    # Flux: for divergence-free A, -P(A·∇B) = -P div(B⊗A).
    alo,ahi=bounds(ma);blo,bhi=bounds(mb)
    lo=[alo[j]+blo[j] for j in range(3)]
    shp=[ahi[j]-alo[j]+bhi[j]-blo[j]+1 for j in range(3)]
    nx,ny,nz=shp;N=nx*ny*nz
    M1=max(abs(x) for v in ma.values() for x in v);M2=max(abs(x) for v in mb.values() for x in v)
    # Real AND imag coefficient of either one or symmetric two complex products
    # <=4 min(nnzA,nnzB)*M1*M2. Strict balanced digit bound B/2.
    bnd=4*min(len(ma),len(mb))*M1*M2
    bits=((2*bnd).bit_length()+8)//8*8;block=max(1,bits//8);bits=block*8
    assert (1<<(bits-1))>bnd
    packbytes=(N+1)*block
    if packbytes>max_bytes:raise ComputeLimit(f'packed scalar {packbytes} bytes exceeds {max_bytes}; no uncomputed residual admitted')
    def pack_field(m,start):
        idx=[((k[0]-start[0])+nx*((k[1]-start[1])+ny*(k[2]-start[2])),v) for k,v in m.items()]
        size=(1+max(i for i,v in idx))*block
        result=[]
        for j in range(6):
            pos=bytearray(size);neg=bytearray(size)
            for i,v in idx:
                n=v[j]
                if n>0:pos[i*block:(i+1)*block]=n.to_bytes(block,'little')
                elif n<0:neg[i*block:(i+1)*block]=(-n).to_bytes(block,'little')
            result.append(int.from_bytes(pos,'little')-int.from_bytes(neg,'little'))
        return result
    pa=pack_field(ma,alo);pb=pa if diagonal else pack_field(mb,blo)
    def cp(i,j):
        ar,ai=pa[2*i:2*i+2];br,bi=pb[2*j:2*j+2]
        x=mul_exact(ar,br);y=mul_exact(ai,bi)
        return x-y,mul_exact(ar+ai,br+bi)-x-y
    out={}
    def emit(i,j,Pr,Pi,sym):
        re=unpack(Pr,N,block,bits);im=unpack(Pi,N,block,bits)
        for t,(r,v) in enumerate(zip(re,im)):
            if not r and not v:continue
            k=(lo[0]+t%nx,lo[1]+(t//nx)%ny,lo[2]+t//(nx*ny))
            # -i k_i (r+i*v) for output j
            if k[i] or (sym and i!=j and k[j]):
                w=out.setdefault(k,[0]*6)
                w[2*j]+=k[i]*v;w[2*j+1]-=k[i]*r
                if sym and i!=j:w[2*i]+=k[j]*v;w[2*i+1]-=k[j]*r
    if paired or diagonal:
        for i in range(3):
            for j in range(i,3):
                Pr,Pi=cp(i,j)
                if paired:
                    if i==j:Pr*=2;Pi*=2
                    else:
                        Qr,Qi=cp(j,i);Pr+=Qr;Pi+=Qi
                emit(i,j,Pr,Pi,True)
    else:
        for i in range(3):
            for j in range(3):
                Pr,Pi=cp(i,j);emit(i,j,Pr,Pi,False)
    result=reduce_map(da*db,{k:tuple(v) for k,v in out.items() if any(v)})
    if stats is not None:stats.append(dict(shape=shp,scalar_bytes=packbytes,digit_bits=bits,paired=paired,diagonal=diagonal,input_modes=[len(ma),len(mb)],output_modes=len(result[1])))
    return result

def equal(A,B):return not coeffsum([(*A,Q(1)),(*B,Q(-1))])[1]
def test():
    print('GMP_VERSION',gmp_version(),flush=True)
    for a,b in [(2**20000-17,-(2**10001+5)),(-2**12000+3,-2**19000+9),(-2**3000,0)]:assert mul_exact(a,b)==a*b
    u=initial();verify(u)
    r=raw(u,u);assert equal(r,packed_raw(u,u,diagonal=True))
    a1=coeffsum([(*projection(r),Q(1)),(*diffusion(u),Q(1))]);verify(a1)
    assert equal(raw(u,a1),packed_raw(u,a1))
    assert equal(coeffsum([(*raw(u,a1),Q(1)),(*raw(a1,u),Q(1))]),packed_raw(u,a1,paired=True))
    assert equal(raw(a1,a1),packed_raw(a1,a1,diagonal=True))
    print('PACK_PREFLIGHT exact raw, diagonal flux and symmetric unequal pair agree',flush=True)
def build(p,u0,max_bytes):
    a=[u0];cache={};stat=[]
    def conv(i,j):
        assert i<=j
        if (i,j) not in cache:
            count=len(a[i][1])*len(a[j][1]);start=time.monotonic()
            if count<=20000:
                r=raw(a[i],a[j])
                if i!=j:r=coeffsum([(*r,Q(1)),(*raw(a[j],a[i]),Q(1))])
                backend='sparse'
            else:
                r=packed_raw(a[i],a[j],paired=i!=j,diagonal=i==j,max_bytes=max_bytes,stats=stat);backend='packed'
            cache[i,j]=r
            log('PACK_CONV',dict(i=i,j=j,backend=backend,input_pairs=count,output_modes=len(r[1]),seconds=time.monotonic()-start,packing=stat[-1] if backend=='packed' else None))
        return cache[i,j]
    def N(n):
        ops=[(*conv(i,n-i),Q(1)) for i in range(len(a)) if i<=n-i<len(a)]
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
    data=dict(degree=p,coeff_counts=[len(x[1]) for x in a],coeff_supports=[support(x) for x in a],residual_counts=[len(x[1]) for x in rs],residual_supports=[support(x) for x in rs],packed_stats=stat,
              M1=[sharp(x,1) for x in a],M2=[sharp(x,2) for x in a],R0=[sqrtceil(l2square(x,0)) for x in rs],R1=[sqrtceil(l2square(x,1)) for x in rs],
              R0square=[l2square(x,0) for x in rs],R1square=[l2square(x,1) for x in rs],coeff_hashes=[hash_map(x) for x in a],residual_hashes=[hash_map(x) for x in rs])
    return a,data
def runpilot(p,max_segments,max_bytes):
    test()
    u=initial();verify(u);time_global=E=X=Q(0);step=Q(1,10000);jump_rate=Q(2,100000);budget=Q(3,10**6);guard=Q(1,16000)-Q(1,10**9)
    state=dict(degree=p,step=step,max_segments=max_segments,packed_scalar_cap=max_bytes,jump_rate=jump_rate,local_error_increment=budget,guard=guard,segments=[],final=Q(0),E=E,X=X,stop='running')
    def write():
        with open(f'adaptive_packed_degree{p}_exact_h1.json','w') as f:json.dump(encode(state),f,indent=2,sort_keys=True)
    for si in range(max_segments):
        log('SEGMENT_BEGIN',dict(segment=si,time=time_global,E=E,X=X,center_modes=len(u[1]),K=support(u),center_hash=hash_map(u)))
        try:a,data=build(p,u,max_bytes)
        except ComputeLimit as ex:
            state['stop']=str(ex);break
        start_E,start_X=E,X
        maxstep,Etemp,Xtemp=evolve(p,data,E,X,160 if p==3 else 80,step,budget)
        if maxstep==0:state['stop']='no next interval under carried guard/budget';break
        candidate=maxstep;accepted=None;attempts=[]
        caplist=[96,144,192,256,384,512,768] if p==3 else [96,144,192,256,384,512]
        while candidate>=1:
            actual,En,Xn=evolve(p,data,E,X,candidate,step,budget);assert actual==candidate
            h=step*candidate;end=coeffsum([(*x,h**j) for j,x in enumerate(a)]);verify(end)
            # h-dependent jump budget, summable across arbitrary count of accepted intervals
            jump_limit=jump_rate*h
            for cap in caplist:
                new,info=recenter(end,cap,4,jump_limit)
                attempts.append(dict(h=h,cap=cap,info=info))
                if info['passes'] and Xn+info['J1']<=guard:
                    accepted=(candidate,h,En,Xn,end,new,info);break
            if accepted:break
            candidate//=2
        if not accepted:
            h=step*maxstep;state['segments'].append(dict(segment=si,start=time_global,end=time_global+h,initialE=E,initialX=X,prejumpE=Etemp,prejumpX=Xtemp,status='terminal_no_recenter',data=data,attempts=attempts))
            time_global+=h;E,X=Etemp,Xtemp;state['stop']='no recentered center passed exact h-dependent jump/cap budget';break
        n,h,En,Xn,end,new,info=accepted
        E=ceil(En+info['J0']);X=ceil(Xn+info['J1']);assert X<=guard and info['J1']<=jump_rate*h and info['J0']<=jump_rate*h
        record=dict(segment=si,start=time_global,end=time_global+h,steps=n,initialE=start_E,initialX=start_X,prejumpE=En,prejumpX=Xn,postjumpE=E,postjumpX=X,change=info,attempts=attempts,data=data,status='accepted_recenter')
        state['segments'].append(record);time_global+=h;u=new
        state.update(final=time_global,E=E,X=X);log('SEGMENT_ACCEPTED',record);write()
    else:state['stop']='requested segment count completed; further carry possible but not computed'
    state.update(final=time_global,E=E,X=X);write();log('FINAL_ADAPTIVE_PACKED',dict(degree=p,final=time_global,E=E,X=X,segments=len(state['segments']),stop=state['stop'],intervals=[dict(start=r['start'],end=r['end'],status=r['status']) for r in state['segments']]))
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--degree',type=int,required=True,choices=[2,3]);ap.add_argument('--max-segments',type=int,default=5);ap.add_argument('--max-bytes',type=int,default=32<<20);x=ap.parse_args();runpilot(x.degree,x.max_segments,x.max_bytes)
