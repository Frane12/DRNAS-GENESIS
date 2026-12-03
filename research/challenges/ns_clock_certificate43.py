#!/usr/bin/env python3
"""CERT43: exact compact R3 reconstructions and conservative a posteriori slab attempt.

The floating simulation supplies candidates only. Dyadic potential coefficients
define the reconstructed fields exactly; no FFT roundoff claim is required.
"""
import argparse, hashlib, json, math, operator
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
import ns_clock_exposure41 as bridge
import ns_clock_entry42 as entry

NU=Q(1,4)
SIG=Q(27,20)
AMP=8
BITS=32
SCALE=2**BITS
PI_LO=Q(314159265358979323846,10**20)
PI_HI=PI_LO+Q(1,10**20)
KLO=Q(2**22,27)*PI_LO**2*NU**4
SCOPE="COMPACT_R3_CANDIDATE_NORMS_AND_CONDITIONAL_PREFIX"
def req(ok,msg):
    if not ok: raise ValueError(msg)
def dump(p,d):
    p.write_text(json.dumps(d,sort_keys=True,indent=2,allow_nan=False)+"\n")
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def ceil_q(x,d=10**9):
    x=Q(x)*d
    return Q(-(-x.numerator//x.denominator),d)
def sqrt_up(x,d=10**9):
    x=Q(x); req(x>=0,"sqrt")
    k=math.isqrt(x.numerator*d*d//x.denominator)
    if k*k*x.denominator<x.numerator*d*d:k+=1
    return Q(k,d)
def verify_pi():
    lo,hi=bridge.pi_bounds()
    req(PI_LO<=lo<=hi<=PI_HI,"pi enclosure")
def mul_poly(a,b):
    c={}
    for i,x in a.items():
        for j,y in b.items():c[i+j]=c.get(i+j,0)+x*y
    return {i:x for i,x in c.items() if x}
def power_poly(a,n):
    b={0:1}
    for _ in range(n):b=mul_poly(b,a)
    return b
def window(p,q=3):
    # f(theta)=(1-sin(theta/2)^(2p))^q. Extend by zero at +/- pi.
    req(p>=1 and q>=3,"cutoff regularity")
    s=power_poly({-1:-1,0:2,1:-1},p)
    a={i:-v for i,v in s.items()};a[0]+=4**p
    c=power_poly(a,q);d=4**(p*q)
    req(sum(c.values())==d and sum(v*(-1)**abs(i) for i,v in c.items())==0,"window normalization")
    # exact vanishing of derivatives through order 2q-1 at the box faces
    for j in range(2*q):
        req(sum(v*(-1)**abs(i)*i**j for i,v in c.items())==0,"boundary vanishing")
    return c,d
def scale_exact(a,k):
    # np.pad(object_array) inserts np.int64 zeros on NumPy 2.3.5.
    # Object ufunc multiplication still calls np.int64.__mul__, which
    # converts large Python integers to C long. Normalize EACH operand
    # using operator.index (rejects floats), then multiply Python ints.
    k=operator.index(k)
    return np.frompyfunc(lambda v: operator.index(v)*k,1,1)(
        np.asarray(a,dtype=object))
def conv_axis(a,c,axis):
    r=max(abs(i) for i in c);shape=list(a.shape);shape[axis]+=2*r
    out=np.zeros(shape,dtype=object)
    for i,v in c.items():
        sl=[slice(None)]*a.ndim;sl[axis]=slice(i+r,i+r+a.shape[axis])
        out[tuple(sl)]+=scale_exact(a,v)
    return out
def mesh(r):
    m=np.arange(-r,r+1,dtype=object)
    return m[:,None,None],m[None,:,None],m[None,None,:]
def cross(m,a):
    x,y,z=m
    return np.stack((y*a[2]-z*a[1],z*a[0]-x*a[2],x*a[1]-y*a[0]))
def curl(ar,ai,r):
    m=mesh(r)
    return -cross(m,ai),cross(m,ar)
def symmetric(ar,ai):
    return bool(np.array_equal(ar,ar[:,::-1,::-1,::-1]) and np.array_equal(ai,-ai[:,::-1,::-1,::-1]))
def norm_data(ar,ai,den,L):
    r=(ar.shape[1]-1)//2;m=mesh(r);m2=sum(x*x for x in m)
    req(symmetric(ar,ai),"real field")
    for a in (ar,ai):req(not np.any(sum(m[i]*a[i] for i in range(3))),"exact divergence")
    w=ar*ar+ai*ai
    s0=Q(int(np.sum(w)),den**2)
    s1=Q(int(np.sum(w*m2)),den**2)
    s2=Q(int(np.sum(w*m2*m2)),den**2)
    cr,ci=curl(ar,ai,r)
    req(int(np.sum(cr*cr+ci*ci))==int(np.sum(w*m2)),"curl Parseval replay")
    l1=np.abs(ar)+np.abs(ai)
    v=Q(int(np.sum(l1)),den)
    g=Q(int(np.sum(l1*sum(np.abs(x) for x in m))),den)*2*PI_HI/L
    return dict(s0=s0,s1=s1,s2=s2,u=sqrt_up(L**3*s0),
                w=sqrt_up(L**3*(2*PI_HI/L)**2*s1),
                lap=sqrt_up(L**3*(2*PI_HI/L)**4*s2),sup=v,grad_sup=g,
                gate=Q(27,2**22)*L**4*s0*s1/NU**4)
def error_margin(u,w):
    # Largest millionth (lower bound) strictly passing the conservative endpoint gate.
    lo,hi=0,1000000000
    def ok(i):return (u+Q(i,10**6))**2*(w+Q(i,10**6))**2<4*KLO
    if not ok(0):return None
    while lo+1<hi:
        mid=(lo+hi)//2
        if ok(mid):lo=mid
        else:hi=mid
    return Q(lo,10**6)
def quantized_potential(path,r):
    with np.load(path,allow_pickle=False) as z:
        n=int(z["n"]);L=Q(str(float(z["L"])));t=Q(str(float(z["t"])))
        req(n>=24 and n%2==0 and L in (Q(12),Q(16)) and 0<=t<=3 and float(z["nu"])==.25 and int(z["amplitude"])==8,"source metadata")
        u=z["u"];req(np.all(np.isfinite(u)),"nonfinite source")
        if "r" in z.files:
            rr=int(z["r"]);req(r<=rr and u.shape==(3,2*rr+1,2*rr+1,2*rr+1),"crop")
            s=slice(rr-r,rr+r+1);v=u[:,s,s,s]
        else:
            req(u.shape==(3,n,n,n) and r<n//2,"source shape")
            ix=np.arange(-r,r+1)%n;v=u[:,ix[:,None,None],ix[None,:,None],ix[None,None,:]]
        # Coulomb potential in dimensionless theta coordinates, chosen numerically;
        # the next exact dyadic rounding defines a candidate, not an enclosure of u.
        m=np.array(np.meshgrid(*([np.arange(-r,r+1,dtype=float)]*3),indexing="ij"))
        m2=np.sum(m*m,axis=0);num=1j*np.cross(m,v,axisa=0,axisb=0,axisc=0)
        A=np.divide(num,m2,out=np.zeros_like(num),where=m2>0)
        A=(A+np.conj(A[:,::-1,::-1,::-1]))/2
        req(np.max(np.abs(A))*SCALE<2**60,"potential quantization range")
        ar=np.rint(A.real*SCALE).astype(np.int64);ai=np.rint(A.imag*SCALE).astype(np.int64)
        req(symmetric(ar,ai),"potential conjugacy")
    return ar,ai,L,t,n
def reconstruct(path,r,p,save=None):
    ar,ai,L,t,n=quantized_potential(path,r)
    if save is not None:
        np.savez_compressed(save,ar=ar,ai=ai,r=r,p=p,q=3,scale=SCALE,L=float(L),t=float(t),source_sha256=sha(path))
    ar=ar.astype(object);ai=ai.astype(object)
    ur0,ui0=curl(ar,ai,r);before=norm_data(ur0,ui0,SCALE,L)
    c,d=window(p)
    for axis in (1,2,3):
        ar=conv_axis(ar,c,axis);ai=conv_axis(ai,c,axis)
    rr=r+max(abs(i) for i in c);den=SCALE*d**3
    ur,ui=curl(ar,ai,rr);a=norm_data(ur,ui,den,L)
    # Exact window-induced change on the box relative to the retained
    # quantized periodic candidate, not an R3 solution error.
    pad=rr-r;z=((0,0),(pad,pad),(pad,pad),(pad,pad))
    dr=ur-scale_exact(np.pad(ur0,z),d**3)
    di=ui-scale_exact(np.pad(ui0,z),d**3)
    diff=norm_data(dr,di,den,L)
    a.update(t=t,L=L,n=n,r=r,p=p,source_sha256=sha(path),margin=error_margin(a["u"],a["w"]),
             window_delta_H1=sqrt_up(L**3*(diff["s0"]+(2*PI_HI/L)**2*diff["s1"])),
             retained_periodic_gate=before["gate"])
    return a,(ur,ui,den)
def summary(a):
    return {k:(str(v) if isinstance(v,Q) else v) for k,v in a.items()}|{k+"_approx":float(a[k]) for k in ("gate","u","w","lap","sup","grad_sup","window_delta_H1") if k in a}
def initial_bounds():
    # Entire-space exact Gaussian profile, not a periodic approximation.
    # Fourier Gaussian moment gives derivative bound for every multi-index
    # of total degree k; (2k-1)!! dominates the split coordinate product.
    V=Q(15,4); Binf=[];B2=[]
    req(Q(22,7)*Q(9,5)*SIG**3<16,"Gaussian norm <4")
    for j in range(4):
        bi=bl=Q(0)
        for k in range(j+1):
            df=math.prod(range(1,2*k,2))
            bi+=math.comb(j,k)*sqrt_up(Q(df)/SIG**(2*k))
            bl+=math.comb(j,k)*4*sqrt_up(Q(df)/(2*SIG**2)**k)
        Binf.append(bi);B2.append(bl)
    # Tight initial L2 and curl norms from independent Gaussian moments.
    _,e=bridge.sum_bounds(bridge.WE);_,z=bridge.sum_bounds(bridge.WZ)
    fac=AMP**2*PI_HI*sqrt_up(PI_HI)*SIG**3
    return dict(t=Q(0),u=sqrt_up(fac*e),w=sqrt_up(fac*z),
                sup=2*AMP*V*Binf[1],grad_sup=6*AMP*V*Binf[2],
                lap=6*AMP*V*B2[3])
def slab_bounds(a,b,h,coeff_a=None,coeff_b=None):
    req(h>0,"positive slab")
    # Affine reconstruction: derivative exactly constant, spatial norms
    # convex in time. Bound unprojected residual; Leray is L2 contractive.
    dt=(a["u"]+b["u"])/h
    if coeff_a is not None and coeff_b is not None:
        ar,ai,d=coeff_a;br,bi,e=coeff_b
        req(ar.shape==br.shape and d==e and a["L"]==b["L"],"matching compact representations")
        delta=norm_data(br-ar,bi-ai,d,a["L"])
        dt=delta["u"]/h
        # Include cancellation of time derivative and viscosity exactly:
        # q_x^2 in a rational interval; the affine norm is convex in both
        # interpolation time and q_x^2, so the four corners bound it.
        m=mesh((ar.shape[1]-1)//2);m2=sum(x*x for x in m)
        L=a["L"];lin=Q(0)
        for q2 in ((2*PI_LO/L)**2,(2*PI_HI/L)**2):
            c1=1/h;c2=NU*q2
            D=math.lcm(c1.denominator,c2.denominator)
            v1=int(c1*D);v2=int(c2*D)
            for x,y in ((ar,ai),(br,bi)):
                mscale=scale_exact(m2,v2)
                lr=scale_exact(br-ar,v1)+mscale*x
                li=scale_exact(bi-ai,v1)+mscale*y
                s=Q(int(np.sum(lr*lr+li*li)),(d*D)**2)
                lin=max(lin,sqrt_up(L**3*s))
    else:lin=dt+NU*max(a["lap"],b["lap"])
    R=lin+max(a["sup"],b["sup"])*max(a["w"],b["w"])
    M=max(a["sup"],b["sup"])+max(a["grad_sup"],b["grad_sup"])
    return ceil_q(M),ceil_q(R)
def propagate(y,h,M,R,limit=128):
    # Adaptive rational slabs; rounding outward avoids denominator explosion.
    # Never accept a step whose enclosure touches the strict bootstrap cap.
    pos=Q(0);count=0
    while pos<h and count<limit:
        step=h-pos
        for _ in range(70):
            Y=entry.slab(y,step,M,R)
            if Y is not None:
                Y=ceil_q(Y,2**50)
                if Y<(5*NU/2)**2:break
            step/=2
        else:break
        y=Y;pos+=step;count+=1
    return pos,y,count
def stationary_prefix():
    a=initial_bounds();M,R=slab_bounds(a,a,Q(1))
    # For constant U=u0, time derivative is exactly zero.
    R=ceil_q(a["sup"]*a["w"]+NU*a["lap"])
    h=Q(1)
    while entry.slab(Q(0),h,M,R) is None:h/=2
    y=entry.slab(Q(0),h,M,R)
    req(y is not None and 0<h<=1,"local prefix")
    return dict(scope="EXACT_R3_INITIAL_PROFILE_STATIONARY_REFERENCE",h=str(h),h_approx=float(h),
                M=str(M),R=str(R),H1_error_upper=str(sqrt_up(y)),
                conditional_on_analytic_H1_lemma=True)
def attempt(paths,out,r,p):
    prev=initial_bounds();prev_coeff=None;cert_t=Q(0);y=Q(0);alive=True;rows=[];slabs=[]
    for i,path in enumerate(paths):
        cur,coef=reconstruct(path,r,p,out/("potential_%03d.npz"%i))
        req(cur["t"]>prev["t"],"ordered time checkpoints")
        h=cur["t"]-prev["t"];M,R=slab_bounds(prev,cur,h,prev_coeff,coef)
        s=dict(t0=str(prev["t"]),t1=str(cur["t"]),M=str(M),R=str(R),
               residual_bound_scope="WHOLE_SPACE_AFFINE_RECONSTRUCTION_UNPROJECTED_L2_UPPER")
        if alive:
            advance,y,count=propagate(y,h,M,R)
            cert_t=prev["t"]+advance;alive=advance==h
            s.update(advance=str(advance),H1_error_upper=str(sqrt_up(y)),steps=count,full_slab=alive)
        else:s["status"]="NOT_REACHED_BY_BOOTSTRAP"
        rows.append(summary(cur));slabs.append(s)
        print("NS_CERT43_RECONSTRUCTION",json.dumps(rows[-1]),flush=True)
        print("NS_CERT43_SLAB",json.dumps(s),flush=True)
        prev,prev_coeff=cur,coef
    eps=sqrt_up(y)
    gate=alive and (prev["u"]+eps)**2*(prev["w"]+eps)**2<4*KLO
    ans=dict(scope=SCOPE,checkpoints=len(rows),candidate_endpoint_gate=float(prev["gate"]),
        candidate_endpoint_margin=None if prev["margin"] is None else float(prev["margin"]),
        certified_prefix_by_conditional_lemma=str(cert_t),prefix_approx=float(cert_t),
        stationary_initial_prefix=stationary_prefix(),full_path_bootstrap=alive,
        endpoint_passes_with_propagated_error=gate,
        actual_R3_gate_entry="CANDIDATE_CERTIFICATE_REQUIRES_INDEPENDENT_ANALYTIC_REVIEW" if gate else "UNKNOWN",
        universal_regularity="UNKNOWN",registered_nhc_certificate=False,rows=rows,slabs=slabs)
    dump(out/"summary.json",ans)
    print("NS_CERT43_SUMMARY",json.dumps({k:v for k,v in ans.items() if k not in ("rows","slabs")}),flush=True)
    return ans
def capture_trajectory(out,n,L,r):
    # Reuse the exact ENTRY42 numerical source, adding only sample snapshots.
    parent=Path(__file__).with_name("ns_clock_entry42.py")
    source=parent.read_text();anchor="    def sample(t,a):\n"
    req(source.count(anchor)==1,"parent marker")
    snapshots=out/"snapshots";snapshots.mkdir()
    def capture(t,a,n,L):
        if t==0:return
        ix=np.arange(-r,r+1)%n
        v=a[:,ix[:,None,None],ix[None,:,None],ix[None,None,:]]
        np.savez_compressed(snapshots/("t%04d.npz"%round(t*100)),u=v,n=n,r=r,L=L,t=t,nu=.25,amplitude=8)
    env=dict(__name__="cert43_parent",capture= capture)
    exec(compile(source.replace(anchor,anchor+"        capture(t,a,n,L)\n"),str(parent),"exec"),env)
    env["numeric"](out/"periodic",n,float(L),3.,.008)
    return sorted(snapshots.glob("t*.npz"))
def selftest():
    verify_pi()
    # independent finite algebra and cutoff checks; avoid accepting a zero
    # candidate as evidence about the nonzero initial profile.
    for p in (2,4,6):
        _,den=window(p)
        src=np.array([1,-3,0,2**62,np.int64(0),np.int64(-7)],dtype=object)
        src=np.pad(src,(2,2))
        got=scale_exact(src,den**3)
        req(list(got)==[operator.index(v)*den**3 for v in src],"padded bigint window scaling")
        req(all(type(v) is int for v in got),"bigint element type")
    huge=10**100+17
    req(list(scale_exact(np.array([2,np.int64(-7)],dtype=object),huge))==
        [2*huge,-7*huge],"bigint rational slab scaling")
    try:
        scale_exact(np.array([.5],dtype=object),huge)
    except TypeError:
        pass
    else:
        raise ValueError("noninteger scaling accepted")
    ar=np.zeros((3,3,3,3),dtype=object);ai=ar.copy()
    ar[1,0,1,1]=ar[1,2,1,1]=1
    ur,ui=curl(ar,ai,1);a=norm_data(ur,ui,1,Q(12))
    req(a["s0"]==2 and a["s1"]==2 and a["s2"]==2,"Fourier test")
    c,d=window(2);test=np.array([1,2,3],dtype=object)
    req(np.array_equal(conv_axis(test,c,0),np.convolve(test,[c.get(i,0) for i in range(-6,7)])),"independent convolution")
    req(stationary_prefix()["h_approx"]>0,"stationary test")
    # Exercise the actual reconstruction and residual paths with synthetic
    # nonzero real solenoidal modes and the same large window denominators.
    from tempfile import TemporaryDirectory
    with TemporaryDirectory() as tmp:
        tmp=Path(tmp);v=np.zeros((3,3,3,3),complex)
        v[1,0,1,1]=v[1,2,1,1]=.25
        for i in (1,2):
            np.savez(tmp/("%d.npz"%i),u=v/i,n=24,r=1,L=12,t=i/10,nu=.25,amplitude=8)
        for p in (4,6):
            aa,ca=reconstruct(tmp/"1.npz",1,p)
            bb,cb=reconstruct(tmp/"2.npz",1,p)
            M,R=slab_bounds(aa,bb,Q(1,10),ca,cb)
            req(aa["s0"]>0 and bb["s0"]==aa["s0"]/4 and M>0 and R>0,
                "bigint end-to-end reconstruction and residual regression")
    print("NS_CERT43_BIGINT_SELFTEST",json.dumps(dict(status="PASS",cutoffs=[4,6],
        max_window_scale_bits=109,synthetic_only=True)),flush=True)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--snapshots",type=Path,nargs="+")
    p.add_argument("--trajectory",action="store_true")
    p.add_argument("--n",type=int,default=64);p.add_argument("--L",type=int,default=16)
    p.add_argument("--r",type=int,default=12);p.add_argument("--p",type=int,default=4)
    a=p.parse_args();req(bool(a.snapshots)!=bool(a.trajectory),"choose one source")
    selftest();a.out.mkdir(parents=True,exist_ok=False)
    paths=capture_trajectory(a.out,a.n,a.L,a.r) if a.trajectory else a.snapshots
    attempt(paths,a.out,a.r,a.p)
if __name__=="__main__":main()
