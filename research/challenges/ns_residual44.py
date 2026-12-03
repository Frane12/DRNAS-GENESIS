#!/usr/bin/env python3
"""RESIDUAL44: exact signed convolution and compact gradient cancellation.

Archived dyadic potentials define compact candidates, NOT the true PDE solution.
For each chosen compact-to-compact affine slab, bound the whole-space projected
residual using exact Fourier products and Bernstein time controls.
"""
import argparse, itertools, json, math, operator
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
import ns_clock_certificate43 as cert
import ns_clock_entry42 as entry
try:
    from gmpy2 import mpz as bigint
    FAST=True
except ImportError:
    bigint=int
    FAST=False
NU=cert.NU
SCOPE="EXACT_COMPACT_AFFINE_SLAB_RESIDUAL_BOUND_ONLY"
def req(ok,msg):
    if not ok: raise ValueError(msg)
def dump(p,d):p.write_text(json.dumps(d,sort_keys=True,indent=2,allow_nan=False)+"\n")
def scale(a,k):return cert.scale_exact(a,k)
def embed(a,side):
    n=a.shape[-1];req(side>=n and (side-n)%2==0,"centered support")
    p=(side-n)//2;out=np.zeros(a.shape[:-3]+(side,)*3,dtype=object)
    out[...,p:p+n,p:p+n,p:p+n]=a
    return out
def squares(a,b):
    return int(np.sum(a*a+b*b))
def norm(ar,ai,d,L):return cert.sqrt_up(L**3*Q(squares(ar,ai),d*d))
def pack(a,side,nb):
    # Kronecker encoding, centered indices shifted into nonnegative exponents.
    # Radix side=2*input_side-1 precludes coordinate wrap in products.
    n=a.shape[0];req(a.shape==(n,n,n) and side>=n,"pack shape")
    box=np.zeros((side,side,side),dtype=object);box[:n,:n,:n]=a
    bits=8*nb;mask=(1<<bits)-1;carry=0
    buf=bytearray((side**3+1)*nb)
    for i,v in enumerate(box.flat):
        z=operator.index(v)+carry
        buf[i*nb:(i+1)*nb]=(z&mask).to_bytes(nb,"little")
        carry=z>>bits
    req(carry in (-1,0),"pack carry")
    buf[-nb:]=(carry&mask).to_bytes(nb,"little")
    return bigint(int.from_bytes(buf,"little",signed=True))
def unpack(z,side,nb):
    B=1<<(8*nb);buf=int(z).to_bytes((side**3+1)*nb,"little",signed=True)
    out=[];carry=0
    for i in range(side**3):
        v=int.from_bytes(buf[i*nb:(i+1)*nb],"little")+carry
        if v>=B//2:v-=B;carry=1
        else:carry=0
        out.append(v)
    req(int.from_bytes(buf[-nb:],"little",signed=True)+carry==0,"unpack carry")
    return np.array(out,dtype=object).reshape((side,)*3)
def complex_mul(a,b):
    r=a[0]*b[0];i=a[1]*b[1]
    return r-i,(a[0]+a[1])*(b[0]+b[1])-r-i
def pack_vector(ar,ai,side,nb):
    return [(pack(ar[j],side,nb),pack(ai[j],side,nb)) for j in range(3)]
def packed_add(a,b):
    return [(x+z,y+w) for (x,y),(z,w) in zip(a,b)]
def packed_cross(a,b):
    ans=[]
    for j,k in ((1,2),(2,0),(0,1)):
        x=complex_mul(a[j],b[k]);y=complex_mul(a[k],b[j])
        ans.append((x[0]-y[0],x[1]-y[1]))
    return ans
def control_products(ar,ai,br,bi):
    n=ar.shape[1];r=(n-1)//2;side=2*n-1
    awr,awi=cert.curl(ar,ai,r);bwr,bwi=cert.curl(br,bi,r)
    Amax=max(1,*[int(np.max(np.abs(x))) for x in (ar,ai,br,bi)])
    Wmax=max(1,*[int(np.max(np.abs(x))) for x in (awr,awi,bwr,bwi)])
    # Each real/imag component of a cross product is a signed sum of
    # four convolutions, each coefficient at most n^3*Amax*Wmax.
    # The Bernstein middle control has two such cross products.
    # A generous integer bound also covers the sum-field intermediate.
    bound=32*n**3*Amax*Wmax
    nb=max(1,((2*bound).bit_length()+7)//8)
    req(1<<(8*nb-1)>bound,"balanced digit bound")
    A=pack_vector(ar,ai,side,nb);B=pack_vector(br,bi,side,nb)
    W=pack_vector(awr,awi,side,nb);V=pack_vector(bwr,bwi,side,nb)
    N0=packed_cross(A,W);N2=packed_cross(B,V)
    Ns=packed_cross(packed_add(A,B),packed_add(W,V))
    N1=[(x-a-c,y-b-d) for (x,y),(a,b),(c,d) in zip(Ns,N0,N2)]
    # All products below share denominator 2*d^2.
    return [[(2*x,2*y) for x,y in N0],N1,[(2*x,2*y) for x,y in N2]],side,nb,bound
def load_candidate(path,r):
    with np.load(path,allow_pickle=False) as z:
        R=int(z["r"]);p=int(z["p"]);L=Q(str(float(z["L"])));t=Q(str(float(z["t"])))
        req(1<=r<=R and p==4 and int(z["q"])==3 and int(z["scale"])==cert.SCALE and L==16,"archived candidate metadata")
        req(z["ar"].dtype==np.int64 and z["ai"].dtype==np.int64 and z["ar"].shape==(3,2*R+1,2*R+1,2*R+1) and z["ar"].shape==z["ai"].shape,"dyadic potential shape")
        s=slice(R-r,R+r+1);ar=z["ar"][:,s,s,s].astype(object);ai=z["ai"][:,s,s,s].astype(object)
    req(cert.symmetric(ar,ai),"candidate conjugacy")
    c,d=cert.window(p)
    for axis in (1,2,3):
        ar=cert.conv_axis(ar,c,axis);ai=cert.conv_axis(ai,c,axis)
    rr=r+max(abs(i) for i in c);den=cert.SCALE*d**3
    ur,ui=cert.curl(ar,ai,rr)
    a=cert.norm_data(ur,ui,den,L);a.update(L=L,t=t)
    return a,ur,ui,den
def compact_pressure(rr,ri,den,L,pr=8,p=4):
    # Select a pressure correction heuristically from the low-mode
    # periodic gradient projection. Its accuracy is NOT assumed:
    # any real compact scalar supplies a valid whole-space gradient.
    R=(rr.shape[1]-1)//2;pr=min(pr,R-3*p)
    if pr<1:return norm(rr,ri,den,L)
    s=slice(R-pr,R+pr+1)
    x=rr[:,s,s,s].astype(float)/float(den)
    y=ri[:,s,s,s].astype(float)/float(den)
    m=np.array(np.meshgrid(*([np.arange(-pr,pr+1,dtype=float)]*3),indexing="ij"))
    m2=np.sum(m*m,axis=0)
    z=np.divide(-1j*np.sum(m*(x+1j*y),axis=0),m2,out=np.zeros_like(m2,dtype=complex),where=m2>0)
    z=(z+np.conj(z[::-1,::-1,::-1]))/2
    req(np.all(np.isfinite(z)) and np.max(np.abs(z))*cert.SCALE<2**60,"pressure candidate finite")
    ar=np.rint(z.real*cert.SCALE).astype(np.int64).astype(object)
    ai=np.rint(z.imag*cert.SCALE).astype(np.int64).astype(object)
    c,d=cert.window(p)
    for axis in (0,1,2):
        ar=cert.conv_axis(ar,c,axis);ai=cert.conv_axis(ai,c,axis)
    req(np.array_equal(ar,ar[::-1,::-1,::-1]) and np.array_equal(ai,-ai[::-1,::-1,::-1]),"real compact pressure")
    m=cert.mesh((ar.shape[0]-1)//2)
    pd=cert.SCALE*d**3;D=math.lcm(den,pd)
    side=2*R+1;total=0
    for j in range(3):
        gr=embed(-m[j]*ai,side);gi=embed(m[j]*ar,side)
        a=scale(rr[j],D//den)-scale(gr,D//pd)
        b=scale(ri[j],D//den)-scale(gi,D//pd)
        total+=squares(a,b)
    # grad_theta psi is grad_x(psi/(2*pi/L)); the exact window
    # makes this scalar C^5 when extended by zero to R3.
    return cert.sqrt_up(L**3*Q(total,D*D))
def audit_slab(path0,path1,r,out):
    a,ar,ai,d=load_candidate(path0,r)
    b,br,bi,e=load_candidate(path1,r)
    L=a["L"];h=b["t"]-a["t"]
    req(d==e and L==b["L"] and h==Q(1,10),"consecutive matching snapshots")
    n=ar.shape[1];req(FAST or n<=5,"GMP required for full experiment")
    products,side,nb,bound=control_products(ar,ai,br,bi)
    qlo=2*cert.PI_LO/L;qhi=2*cert.PI_HI/L;q=(qlo+qhi)/2
    # q and q^2 error enclosure, uniformly over the entire time slab.
    wtheta=max(cert.sqrt_up(L**3*x["s1"]) for x in (a,b))
    laptheta=max(cert.sqrt_up(L**3*x["s2"]) for x in (a,b))
    uncertainty=(qhi-qlo)/2*max(a["sup"],b["sup"])*wtheta+NU*max(qhi*qhi-q*q,q*q-qlo*qlo)*laptheta
    uncertainty=cert.ceil_q(uncertainty,10**18)
    cd=1/(h*d);cv=NU*q*q/(2*d);cn=q/(2*d*d)
    D=math.lcm(cd.denominator,cv.denominator,cn.denominator)
    idt,iv,inl=[int(x*D) for x in (cd,cv,cn)]
    m=cert.mesh((n-1)//2);m2=sum(x*x for x in m)
    dur=scale(embed(br-ar,side),idt);dui=scale(embed(bi-ai,side),idt)
    controls=[]
    for j,(xr,xi) in enumerate(((scale(ar,2),scale(ai,2)),(ar+br,ai+bi),(scale(br,2),scale(bi,2)))):
        pr=np.stack([unpack(z[0],side,nb) for z in products[j]])
        pi=np.stack([unpack(z[1],side,nb) for z in products[j]])
        req(max(int(np.max(np.abs(pr))),int(np.max(np.abs(pi))))<=bound,"convolution coefficient bound")
        rr=dur+scale(embed(m2*xr,side),iv)-scale(pr,inl)
        ri=dui+scale(embed(m2*xi,side),iv)-scale(pi,inl)
        req(cert.symmetric(rr,ri),"real residual control")
        raw=norm(rr,ri,D,L)
        press=compact_pressure(rr,ri,D,L)
        controls.append(dict(index=j,raw=str(raw),compact_gradient=str(press),best=str(min(raw,press))))
        print("NS_RESIDUAL44_CONTROL",json.dumps({**controls[-1],"raw_approx":float(raw),"compact_gradient_approx":float(press)}),flush=True)
        del pr,pi,rr,ri
    M,old=cert.slab_bounds(a,b,h,(ar,ai,d),(br,bi,d))
    direct=max(Q(x["raw"]) for x in controls)+uncertainty
    pressure=max(Q(x["best"]) for x in controls)+uncertainty
    chosen=min(old,direct,pressure)
    # This start error is a hypothetical control, NOT a proved PDE endpoint.
    dt,y,steps=cert.propagate(Q(0),h,M,chosen)
    ans=dict(scope=SCOPE,t0=str(a["t"]),t1=str(b["t"]),r=r,
        sources=[cert.sha(path0),cert.sha(path1)],old_R=float(old),
        direct_R=float(direct),pressure_R=float(pressure),chosen_R=float(chosen),
        exact_chosen_R=str(chosen),M=float(M),relative_bound= float(chosen/old) if old else None,
        q_uncertainty=str(uncertainty),bernstein_controls=controls,
        hypothetical_zero_start_advance=float(dt),hypothetical_steps=steps,
        full_actual_smooth_prefix="UNKNOWN",actual_R3_gate_entry="UNKNOWN",
        universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    dump(out/"summary.json",ans);print("NS_RESIDUAL44_SUMMARY",json.dumps(ans),flush=True)
def initial(out):
    a=cert.initial_bounds();Zhi=a["w"]**2/2
    tlo=cert.KLO/(4*NU*Zhi**2)
    result=dict(scope="CLOCK38_ANALYTIC_INITIAL_INTERVAL_CONDITIONAL_ON_INEQUALITY",
        Z0_upper=str(Zhi),strict_horizon_lower=str(tlo),strict_horizon_approx=float(tlo),
        certified_closed_interval_if_lemma_valid=str(tlo/2),
        actual_R3_gate_entry="UNKNOWN",universal_regularity="UNKNOWN")
    dump(out/"initial.json",result);print("NS_RESIDUAL44_INITIAL",json.dumps(result),flush=True)
def selftest():
    cert.verify_pi()
    rng=np.random.default_rng(44)
    for n in (1,2,3,5):
        for _ in range(4):
            a=rng.integers(-10000,10001,size=(n,)*3).astype(object)
            b=rng.integers(-10000,10001,size=(n,)*3).astype(object)
            side=2*n-1;got=unpack(pack(a,side,8)*pack(b,side,8),side,8)
            want=np.zeros_like(got)
            for i,j in itertools.product(np.ndindex(a.shape),np.ndindex(b.shape)):
                want[tuple(x+y for x,y in zip(i,j))]+=a[i]*b[j]
            req(np.array_equal(got,want),"signed convolution replay")
    # Constant exact polynomial cross product control, including signs and
    # the middle Bernstein coefficient (denominator 2).
    ar=np.zeros((3,3,3,3),dtype=object);ai=ar.copy()
    ar[1,0,1,1]=ar[1,2,1,1]=2
    br=-ar;bi=ai.copy()
    p,side,nb,bound=control_products(ar,ai,br,bi)
    for j in range(3):
        for i in range(3):
            req(np.array_equal(unpack(p[0][i][j%2],side,nb),unpack(p[2][i][j%2],side,nb)),"equal endpoint product")
            req(np.array_equal(unpack(p[0][i][j%2],side,nb),-unpack(p[1][i][j%2],side,nb)),"signed midpoint")
    print("NS_RESIDUAL44_SELFTEST",json.dumps(dict(status="PASS",signed_convolutions=16,midpoint_control=True)),flush=True)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--pair",type=Path,nargs=2);p.add_argument("--r",type=int,default=12)
    a=p.parse_args();selftest();a.out.mkdir(parents=True,exist_ok=False);initial(a.out)
    if a.pair:audit_slab(*a.pair,a.r,a.out)
if __name__=="__main__":main()
