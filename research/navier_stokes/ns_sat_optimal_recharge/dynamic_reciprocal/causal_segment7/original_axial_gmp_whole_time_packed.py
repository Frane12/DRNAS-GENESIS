#!/usr/bin/env python3
"""Exact four-dimensional time-Fourier packed residual benchmark.
Lift all time coefficients to one integer denominator. Pack time as fourth
non-carry coordinate, symmetric flux components. Every temporal output 0..2p.
"""
from original_axial_highorder_h1_exact import *
from original_axial_adaptive_h1_recenter import hash_map,support,ComputeLimit
from original_axial_gmp_packed_h1 import unpack,packed_raw,test,mul_exact
from original_axial_adaptive_packed_h1 import packed_raw as baseline_packed_raw
def whole_raw(a,max_bytes=32<<20):
    p=len(a)-1;D=math.lcm(*(d for d,m in a))
    lifted={(n,*k):tuple(x*(D//d) for x in v) for n,(d,m) in enumerate(a) for k,v in m.items()}
    keys=list(lifted)
    lo=[min(k[j] for k in keys) for j in [1,2,3]];hi=[max(k[j] for k in keys) for j in [1,2,3]]
    shp=[2*(hi[j]-lo[j])+1 for j in range(3)];nx,ny,nz=shp;Nxyz=nx*ny*nz;N=Nxyz*(2*p+1)
    M=max(abs(x) for v in lifted.values() for x in v);L=len(lifted)
    bound=2*L*M*M;bits=((2*bound).bit_length()+8)//8*8;block=max(1,bits//8);bits=block*8
    assert (1<<(bits-1))>bound
    packbytes=(N+1)*block
    if packbytes>max_bytes:raise ComputeLimit(f'whole-time scalar {packbytes} exceeds {max_bytes}')
    idx=[(n*Nxyz+(k[0]-lo[0])+nx*((k[1]-lo[1])+ny*(k[2]-lo[2])),v) for (n,*k),v in lifted.items()]
    size=(1+max(i for i,v in idx))*block;pa=[]
    for j in range(6):
        pos=bytearray(size);neg=bytearray(size)
        for i,v in idx:
            n=v[j]
            if n>0:pos[i*block:(i+1)*block]=n.to_bytes(block,'little')
            elif n<0:neg[i*block:(i+1)*block]=(-n).to_bytes(block,'little')
        pa.append(int.from_bytes(pos,'little')-int.from_bytes(neg,'little'))
    outs=[{} for n in range(2*p+1)]
    for i in range(3):
        for j in range(i,3):
            ar,ai=pa[2*i:2*i+2];br,bi=pa[2*j:2*j+2];x=mul_exact(ar,br);y=mul_exact(ai,bi)
            re=unpack(x-y,N,block,bits);im=unpack(mul_exact(ar+ai,br+bi)-x-y,N,block,bits)
            for t,(r,v) in enumerate(zip(re,im)):
                if not r and not v:continue
                n,idx0=divmod(t,Nxyz);k=(2*lo[0]+idx0%nx,2*lo[1]+(idx0//nx)%ny,2*lo[2]+idx0//(nx*ny))
                if k[i] or (i!=j and k[j]):
                    w=outs[n].setdefault(k,[0]*6)
                    w[2*j]+=k[i]*v;w[2*j+1]-=k[i]*r
                    if i!=j:w[2*i]+=k[j]*v;w[2*i+1]-=k[j]*r
    result=[reduce_map(D*D,{k:tuple(v) for k,v in out.items() if any(v)}) for out in outs]
    return result,dict(degree=p,shape=shp,time_count=2*p+1,lifted_terms=L,common_denom_bits=D.bit_length(),digit_bits=bits,scalar_bytes=packbytes,modecounts=[len(x[1]) for x in result])
def equal(A,B):return not coeffsum([(*A,Q(1)),(*B,Q(-1))])[1]
def main(p):
    test()
    a=[initial()];cache={}
    def cp(i,j):
        assert i<=j
        if (i,j) not in cache:
            count=len(a[i][1])*len(a[j][1]);start=time.monotonic()
            if count<=20000:
                r=raw(a[i],a[j])
                if i!=j:r=coeffsum([(*r,Q(1)),(*raw(a[j],a[i]),Q(1))])
            else:r=baseline_packed_raw(a[i],a[j],paired=i!=j,diagonal=i==j)
            cache[i,j]=r
        return cache[i,j]
    def Nraw(n):return coeffsum([(*cp(i,n-i),Q(1)) for i in range(len(a)) if i<=n-i<len(a)])
    for n in range(1,p+1):
        a.append(scale(coeffsum([(*projection(Nraw(n-1)),Q(1)),(*diffusion(a[n-1]),Q(1))]),Q(1,n)));verify(a[-1]);log('COEFF',dict(n=n,modes=len(a[-1][1]),K=support(a[-1])))
    t0=time.monotonic()
    try:out,meta=whole_raw(a)
    except ComputeLimit as ex:log('WHOLE_CAP',dict(degree=p,stop=str(ex)));return
    elapsed=time.monotonic()-t0
    log('WHOLE_PACKED',dict(meta=meta,seconds=elapsed))
    t1=time.monotonic();res=[]
    for n,r in enumerate(out):
        direct=Nraw(n)
        assert equal(r,direct),f'packed whole raw mismatch at n={n}'
        ops=[(*projection(r),Q(-1))]
        if n<=p:ops.append((*diffusion(a[n]),Q(-1)))
        if n<p:ops.append((*a[n+1],Q(n+1)))
        rr=coeffsum(ops);verify(rr)
        if n<p:assert not rr[1]
        res.append(dict(n=n,modes=len(rr[1]),K=support(rr),hash=hash_map(rr),R0square=l2square(rr,0),R1square=l2square(rr,1)))
    compare=time.monotonic()-t1
    data=dict(degree=p,meta=meta,whole_seconds=elapsed,additional_pair_reconstruction_seconds=compare,residuals=res,status='exact equality of ALL raw temporal coefficients')
    with open(f'gmp_whole_time_degree{p}_exact.json','w') as f:json.dump(encode(data),f,indent=2,sort_keys=True)
    log('FINAL_GMP_WHOLE_TIME',data)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--degree',type=int,required=True,choices=[2,3,4,5]);main(ap.parse_args().degree)
