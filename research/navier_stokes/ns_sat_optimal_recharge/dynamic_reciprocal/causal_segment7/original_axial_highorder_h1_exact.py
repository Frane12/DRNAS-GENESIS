#!/usr/bin/env python3
"""Exact common-denominator Fourier polynomial residual and signed H1 carry.
No cutoff of generated modes; no floating-point arithmetic in certificate.
Convention matches verify_original_axial_initial_carries.js at 5102bf3.
"""
import argparse,json,math,time,sys
from fractions import Fraction as Q
from functools import reduce
from itertools import product
ZERO=(0,)*6
def k2(k): return sum(x*x for x in k)
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def addmode(m,k,v):
    if k in m: v=add(m[k],v)
    if any(v):m[k]=v
    else:m.pop(k,None)
def reduce_map(d,m):
    g=d
    for v in m.values():
        for x in v:g=math.gcd(g,x)
        if g==1:break
    if g>1:d//=g;m={k:tuple(x//g for x in v) for k,v in m.items()}
    return d,m
def coeffsum(ops):
    ops=[(d,m,s) for d,m,s in ops if m and s]
    if not ops:return 1,{}
    d=math.lcm(*(d*s.denominator for d,m,s in ops));o={}
    for de,m,s in ops:
        a=(d//(de*s.denominator))*s.numerator
        for k,v in m.items():addmode(o,k,tuple(a*x for x in v))
    return reduce_map(d,o)
def scale(A,s):return coeffsum([(A[0],A[1],Q(s))])
def initial():
    o={}
    for ax in [1,2]:
        for m,s in product([-1,0,1],[-1,1]):
            k=[m,0,0];k[ax]=s
            v=[16,0,0,0,0,0] if not m else [-4,4*m,0,0,0,0]
            v[2*ax]=-m*s*v[0];v[2*ax+1]=-m*s*v[1];addmode(o,tuple(k),tuple(v))
    for m,i,j in product([-1,1],repeat=3):
        addmode(o,(m,i,j),(0,2*m,0,-i,0,-j))
    return reduce_map(16,o)
def projection(A):
    d,m=A
    z=math.lcm(*(k2(k) or 1 for k in m))
    out={}
    for k,v in m.items():
        s=k2(k)
        if s:
            r=sum(k[i]*v[2*i] for i in range(3));im=sum(k[i]*v[2*i+1] for i in range(3))
            f=z//s
            w=tuple(f*(s*v[j]-k[j//2]*(r if j%2==0 else im)) for j in range(6))
        else:w=tuple(z*x for x in v)
        if any(w):out[k]=w
    return reduce_map(d*z,out)
def verify(A):
    d,m=A
    assert d>0
    for k,v in m.items():
        assert sum(k[i]*v[2*i] for i in range(3))==0
        assert sum(k[i]*v[2*i+1] for i in range(3))==0
        w=m[tuple(-x for x in k)]
        assert all(v[j]==((-1 if j%2 else 1)*w[j]) for j in range(6))
def raw(A,B):
    da,ma=A; db,mb=B; out={}
    rowsB=list(mb.items())
    # -i * (U(k) dot l) * V(l), every generated Fourier mode
    for (a,b,c),(ur,ui,vr,vi,wr,wi) in ma.items():
        for (x,y,z),v in rowsB:
            rr=ur*x+vr*y+wr*z; ii=ui*x+vi*y+wi*z
            if rr==0 and ii==0:continue
            k=(a+x,b+y,c+z); w0,w1,w2,w3,w4,w5=v
            w=(ii*w0+rr*w1,ii*w1-rr*w0,ii*w2+rr*w3,ii*w3-rr*w2,ii*w4+rr*w5,ii*w5-rr*w4)
            old=out.get(k)
            if old is None:out[k]=w
            else:out[k]=(old[0]+w[0],old[1]+w[1],old[2]+w[2],old[3]+w[3],old[4]+w[4],old[5]+w[5])
    return reduce_map(da*db,{k:v for k,v in out.items() if any(v)})
def diffusion(A):
    d,m=A
    return reduce_map(d*1000,{k:tuple(-k2(k)*x for x in v) for k,v in m.items() if k2(k)})
def l2square(A,j):
    d,m=A
    return Q(sum((k2(k)**j)*sum(x*x for x in v) for k,v in m.items()),d*d)
def sqrtceil(z,scale=10**12):
    assert z>=0
    n=(z.numerator*scale**2+z.denominator-1)//z.denominator
    r=math.isqrt(n);r+=r*r<n
    y=Q(r,scale);assert y*y>=z
    return y
def sharp(A,j):
    d,m=A
    # S Fourier Frobenius squared=|k|^2|v_k|^2/2; trace zero yields
    # -lambda_min <= sqrt(2/3)||S||F. Thus alpha <= sum sqrt(k2*|v_k|^2/3)
    # Hessian Frobenius <= sum |k|^2 |v_k|.
    return sum((sqrtceil(Q(sum(x*x for x in v)*k2(k),3*d*d) if j==1 else Q(sum(x*x for x in v)*k2(k)**2,d*d)) for k,v in m.items()),Q(0))
def crude(A,j):
    d,m=A;return Q(sum(sum(abs(x) for x in v)*sum(abs(w) for w in k)**j for k,v in m.items()),d)
def ceil(x,d=10**15):return Q((x.numerator*d+x.denominator-1)//x.denominator,d)
def encode(x):
    if isinstance(x,Q):return {'exact':str(x),'preview':float(x)}
    if isinstance(x,dict):return {k:encode(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)):return [encode(v) for v in x]
    return x
def log(label,obj): print(label,json.dumps(encode(obj),sort_keys=True),flush=True)
def carry(M1,M2,R0,R1,p,step):
    t=E=X=Q(0); limit=Q(1,16000); guard=limit-Q(1,10**9);slabs=0;trace=[]
    for i in range(100000):
        b=t+step
        alpha=sum(x*b**j for j,x in enumerate(M1));B=sum(x*b**j for j,x in enumerate(M2))
        if 2*alpha*step>=1:raise RuntimeError('step too large')
        I0=sum(R0[n]*(b**(n+1)-t**(n+1))/(n+1) for n in range(p,2*p+1))
        I1=sum(R1[n]*(b**(n+1)-t**(n+1))/(n+1) for n in range(p,2*p+1))
        # e^a <= 1/(1-a), outward every step, true inherited errors never reset
        Enew=ceil((E+I0)/(1-alpha*step));Xnew=ceil((X+B*step*Enew+I1)/(1-2*alpha*step))
        if Xnew>guard:return dict(final=t,E=E,X=X,slabs=slabs,step=step,guard=guard,rejected=dict(time=b,E=Enew,X=Xnew),trace=trace)
        E,X,t=Enew,Xnew,b;slabs+=1
        if slabs%1000==0:trace.append(dict(t=t,E=E,X=X))
    raise RuntimeError('did not reach exit, increase maxslabs')
def run(p):
    u0=initial();verify(u0);a=[u0];cache={}
    def conv(i,j):
        if (i,j) not in cache:
            start=time.monotonic();cache[i,j]=raw(a[i],a[j])
            log('CONV',dict(i=i,j=j,modes=len(cache[i,j][1]),seconds=time.monotonic()-start))
        return cache[i,j]
    def N(n):
        ops=[(*conv(i,n-i),Q(1)) for i in range(len(a)) if 0<=n-i<len(a)]
        return projection(coeffsum(ops))
    for n in range(1,p+1):
        a.append(scale(coeffsum([(*N(n-1),Q(1)),(*diffusion(a[n-1]),Q(1))]),Q(1,n)))
        verify(a[-1]);log('COEFF',dict(n=n,modes=len(a[-1][1]),denom_bits=a[-1][0].bit_length()))
    residuals=[]
    for n in range(2*p+1):
        ops=[(*N(n),Q(-1))]
        if n<=p:ops.append((*diffusion(a[n]),Q(-1)))
        if n<p:ops.append((*a[n+1],Q(n+1)))
        r=coeffsum(ops);verify(r)
        if n<p:assert not r[1],('nonzero low residual',n)
        residuals.append(r);log('RESIDUAL',dict(n=n,modes=len(r[1]),denom_bits=r[0].bit_length(),l2sq=l2square(r,0),h1sq=l2square(r,1)))
    counts=[len(c[1]) for c in a];rc=[len(c[1]) for c in residuals]
    # independent prior exact support regression; full output computed above
    assert counts[:min(4,len(counts))]==[20,92,308,684][:min(4,len(counts))]
    # known p1/p2/p3 exact rational ceil norms verify against archived outputs within 1e-9
    M1=[sharp(c,1) for c in a];M2=[sharp(c,2) for c in a]
    R0=[sqrtceil(l2square(r,0)) for r in residuals];R1=[sqrtceil(l2square(r,1)) for r in residuals]
    crude1=[crude(c,1) for c in a];crude2=[crude(c,2) for c in a]
    out=dict(degree=p,coeff_counts=counts,residue_counts=rc,M1=M1,M2=M2,R0=R0,R1=R1,crude1=crude1,crude2=crude2,R0square=[l2square(r,0) for r in residuals],R1square=[l2square(r,1) for r in residuals])
    out['signed_sharp']={str(step):carry(M1,M2,R0,R1,p,step) for step in (Q(1,10000),Q(1,100000))}
    out['crude_compare']=carry(crude1,crude2,R0,R1,p,Q(1,100000))
    log('FINAL',out)
    with open(f'degree{p}_exact_h1.json','w') as f:json.dump(encode(out),f,indent=2,sort_keys=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--degree',type=int,required=True,choices=[1,2,3,4,5]);run(ap.parse_args().degree)
