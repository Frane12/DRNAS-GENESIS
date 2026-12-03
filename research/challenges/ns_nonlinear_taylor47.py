#!/usr/bin/env python3
"""TAYLOR47: nonlinear Taylor reference, exact quartic time-residual bounds.
Floating periodic Galerkin derivatives select candidates only. Audit the
defined compact R3 polynomial exactly, and propagate the nonzero HANDOFF46
initial error under the independently reviewable STABILITY45 inequality.
"""
import argparse, gc, json, math
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
import ns_clock_certificate43 as cert
import ns_residual44 as res
import ns_stability45 as stab
import ns_handoff46 as hand
NU=cert.NU
R=12
L=Q(16)
SCOPE="NONLINEAR_TAYLOR47_COMPACT_REFERENCE_CONDITIONAL_STABILITY_ONLY"
def req(ok,msg):
    if not ok: raise ValueError(msg)
def dump(p,d):p.write_text(json.dumps(d,sort_keys=True,indent=2,allow_nan=False)+"\n")
def bern(cs,s):
    d=len(cs)-1
    return sum(Q(math.comb(d,i))*s**i*(1-s)**(d-i)*x for i,x in enumerate(cs))
def weights(d,k):
    return [(i,k-i,math.comb(d,i)*math.comb(d,k-i)) for i in range(d+1) if 0<=k-i<=d]
def deriv_weights(d,k):
    return [(i,math.comb(d-1,i)*math.comb(d+1,k-i)) for i in range(d) if 0<=k-i<=d+1]

def taylor_derivatives(A):
    # Derivatives of the finite periodic Galerkin ODE on the unwindowed
    # potential. Retain the original gauge of A0; add Coulomb increments.
    # No claim that these derivatives are those of the true R3 solution.
    n=64;r=R;q=2*np.pi/float(L);nu=float(NU);ix=np.arange(-r,r+1)%n
    m=np.array(np.meshgrid(*([np.rint(np.fft.fftfreq(n)*n)]*3),indexing="ij"))
    m2=np.sum(m*m,axis=0);mask=np.max(np.abs(m),axis=0)<=r
    inv=np.divide(1.,m2,out=np.zeros_like(m2),where=m2>0)
    def cross(a,b):return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
    def curl(a):return 1j*cross(m,a)
    def fft(a):return np.fft.fftn(a,axes=(1,2,3),norm="forward")
    def ifft(a):return np.fft.ifftn(a,axes=(1,2,3),norm="forward").real
    def project(a):
        a=(a-m*np.sum(m*a,axis=0)*inv)*mask;a[:,0,0,0]=0
        return a
    def rhs(v):return q*project(fft(cross(ifft(v),ifft(curl(v)))))-nu*q*q*m2*v
    full=np.zeros((3,n,n,n),complex)
    full[:,ix[:,None,None],ix[None,:,None],ix[None,None,:]]=A
    v=curl(full);v1=rhs(v)
    v2=q*project(fft(cross(ifft(v1),ifft(curl(v)))+cross(ifft(v),ifft(curl(v1)))))-nu*q*q*m2*v1
    d1=curl(v1)*inv;d2=curl(v2)*inv
    eps=1e-5
    error=np.linalg.norm(((rhs(v+eps*v1)-rhs(v-eps*v1))/(2*eps)-v2).ravel())/max(1e-30,np.linalg.norm(v2.ravel()))
    req(error<1e-8,"candidate derivative sanity")
    req(np.max(np.abs(curl(d1)-v1))<1e-10 and np.max(np.abs(curl(d2)-v2))<1e-10,"potential derivative sanity")
    def crop(a):return a[:,ix[:,None,None],ix[None,:,None],ix[None,None,:]]
    return crop(d1),crop(d2),float(error)
def make_controls(path,h,out):
    with np.load(path,allow_pickle=False) as z:
        req(int(z["r"])==R and int(z["p"])==4 and int(z["q"])==3 and int(z["scale"])==cert.SCALE and float(z["L"])==16 and float(z["t"])==0,"initial metadata")
        ar=z["ar"];ai=z["ai"]
        req(ar.dtype==ai.dtype==np.int64 and ar.shape==ai.shape==(3,2*R+1,2*R+1,2*R+1),"initial shape")
        req(cert.symmetric(ar,ai),"initial reality")
    A=(ar.astype(float)+1j*ai.astype(float))/cert.SCALE
    d1,d2,check=taylor_derivatives(A)
    def quant(a):
        a=(a+np.conj(a[:,::-1,::-1,::-1]))/2
        req(np.all(np.isfinite(a)) and np.max(np.abs(a))*cert.SCALE<2**60,"candidate range")
        x=np.rint(a.real*cert.SCALE).astype(np.int64)
        y=np.rint(a.imag*cert.SCALE).astype(np.int64)
        req(cert.symmetric(x,y),"control reality")
        return x,y
    H=float(h);controls=[(ar,ai),quant(A+H*d1/2),quant(A+H*d1+H*H*d2/2)]
    np.savez_compressed(out/"potential_controls.npz",ar=np.stack([a for a,b in controls]),
        ai=np.stack([b for a,b in controls]),r=R,p=4,q=3,L=16,scale=cert.SCALE,
        interval=str(h),source_sha256=cert.sha(path),basis="BERNSTEIN_DEGREE_2_NOT_SNAPSHOTS")
    return controls,check
def compact(controls):
    c,d=cert.window(4);ans=[]
    for ar,ai in controls:
        ar=ar.astype(object);ai=ai.astype(object)
        for axis in (1,2,3):
            ar=cert.conv_axis(ar,c,axis);ai=cert.conv_axis(ai,c,axis)
        ur,ui=cert.curl(ar,ai,R+max(abs(i) for i in c))
        ans.append((ur,ui))
    den=cert.SCALE*d**3
    return ans,den
def pcombine(items):
    return [(sum(w*v[j][0] for w,v in items),sum(w*v[j][1] for w,v in items)) for j in range(3)]
def acombine(items):
    ans=None
    for w,a in items:
        if w:
            term=cert.scale_exact(a,w)
            ans=term if ans is None else ans+term
    req(ans is not None,"empty linear combination")
    return ans
class PackedProducts:
    def __init__(self,ctrl):
        n=ctrl[0][0].shape[1];r=(n-1)//2
        self.side=2*n-1
        W=[cert.curl(a,b,r) for a,b in ctrl]
        Amax=max(1,*[int(np.max(np.abs(x))) for a in ctrl for x in a])
        Wmax=max(1,*[int(np.max(np.abs(x))) for a in W for x in a])
        self.bound=64*n**3*Amax*Wmax
        self.nb=max(1,((2*self.bound).bit_length()+7)//8)
        req(1<<(8*self.nb-1)>self.bound,"packed coefficient bound")
        self.A=[res.pack_vector(a,b,self.side,self.nb) for a,b in ctrl]
        self.W=[res.pack_vector(a,b,self.side,self.nb) for a,b in W]
        self.diag=[res.packed_cross(a,b) for a,b in zip(self.A,self.W)]
        self.ends=self.mixed(0,2)
    def mixed(self,i,j):
        x=res.packed_cross(res.packed_add(self.A[i],self.A[j]),res.packed_add(self.W[i],self.W[j]))
        return pcombine([(1,x),(-1,self.diag[i]),(-1,self.diag[j])])
    def control(self,ids,k):
        items=[]
        for i,j,w in weights(len(ids)-1,k):
            if i>j:continue
            a,b=ids[i],ids[j]
            if i==j:x=self.diag[a]
            elif (a,b)==(0,2):x=self.ends
            else:x=self.mixed(a,b)
            items.append((w,x))
        return pcombine(items)
def residual_audit(ctrl,den,norms,pack,ids,h,tag):
    degree=len(ids)-1;side=pack.side
    local=[ctrl[i] for i in ids];nn=[norms[i] for i in ids]
    qlo=2*cert.PI_LO/L;qhi=2*cert.PI_HI/L;q=(qlo+qhi)/2
    wtheta=max(cert.sqrt_up(L**3*x["s1"]) for x in nn)
    laptheta=max(cert.sqrt_up(L**3*x["s2"]) for x in nn)
    uncertainty=cert.ceil_q((qhi-qlo)/2*max(x["sup"] for x in nn)*wtheta+
       NU*max(qhi*qhi-q*q,q*q-qlo*qlo)*laptheta,10**18)
    m2=sum(x*x for x in cert.mesh((local[0][0].shape[1]-1)//2))
    rows=[]
    for k in range(2*degree+1):
        c=math.comb(2*degree,k)
        cd=Q(degree)/(h*den*c);cv=NU*q*q/(den*c);cn=q/(den*den*c)
        D=math.lcm(cd.denominator,cv.denominator,cn.denominator)
        idt,iv,inl=[int(x*D) for x in (cd,cv,cn)]
        pr=pack.control(ids,k)
        nr=np.stack([res.unpack(x[0],side,pack.nb) for x in pr])
        ni=np.stack([res.unpack(x[1],side,pack.nb) for x in pr]);del pr
        req(max(int(np.max(np.abs(nr))),int(np.max(np.abs(ni))))<=pack.bound,"weighted convolution bound")
        rem=[]
        for z,nonlin in enumerate((nr,ni)):
            dt=acombine([(w,local[i+1][z]-local[i][z]) for i,w in deriv_weights(degree,k)])
            lin=acombine([(w,local[i][z]) for i,j,w in weights(degree,k)])
            v=cert.scale_exact(dt,idt)+cert.scale_exact(m2*lin,iv)
            rem.append(res.embed(v,side)-cert.scale_exact(nonlin,inl))
        rr,ri=rem;del nr,ni,rem
        req(cert.symmetric(rr,ri),"real residual control")
        raw=res.norm(rr,ri,D,L)
        press=res.compact_pressure(rr,ri,D,L)
        best=min(raw,press)
        row=dict(index=k,raw=str(raw),compact_gradient=str(press),best=str(best))
        rows.append(row)
        print("NS_TAYLOR47_CONTROL",json.dumps(dict(method=tag,**row,raw_approx=float(raw),compact_gradient_approx=float(press))),flush=True)
        del rr,ri;gc.collect()
    direct=max(Q(x["raw"]) for x in rows)+uncertainty
    chosen=max(Q(x["best"]) for x in rows)+uncertainty
    return dict(method=tag,degree=degree,residual_degree=2*degree,direct_R=float(direct),
                R=float(chosen),exact_R=str(chosen),q_uncertainty=str(uncertainty),controls=rows)

def audit(args):
    h=Q(args.h);req(0<h<=Q(1,10) and res.FAST,"time range and GMP")
    receipt=json.loads(args.receipt.read_text())
    req(receipt["scope"]==hand.SCOPE and receipt["selected_gauge"]=="gaussian","HANDOFF scope")
    ip=[x for x in receipt["initial_candidates"] if x["gauge"]=="gaussian"]
    req(len(ip)==1 and ip[0]["source"]==cert.sha(args.initial),"pinned initial candidate")
    init=hand.initial_error(args.initial)
    for k in ("l2_error_squared_upper","curl_error_squared_upper"):
        req(init[k]==ip[0][k],"initial overlap replay")
    controls,derivative_check=make_controls(args.initial,h,args.out)
    ctrl,den=compact(controls)
    norms=[cert.norm_data(a,b,den,L) for a,b in ctrl]
    source,ar,ai,d=res.load_candidate(args.initial,R)
    req(d==den and np.array_equal(ar,ctrl[0][0]) and np.array_equal(ai,ctrl[0][1]),"identical initial field")
    del ar,ai,controls
    fb=[stab.field_bounds(a,b,den,L,args.grid) for a,b in ctrl]
    pack=PackedProducts(ctrl)
    results=[]
    for tag,ids in (("affine_same_endpoints",[0,2]),("nonlinear_taylor2",[0,1,2])):
        ans=residual_audit(ctrl,den,norms,pack,ids,h,tag)
        bounds={k:max(fb[i][k] for i in ids) for k in ("mu","G","H")}
        ans["bounds"]={k:str(v) for k,v in bounds.items()}
        results.append(ans)
    del pack,ctrl;gc.collect()
    # Actual nonzero initial upper bound; fixed norm over the entire first
    # interval. No reset and no joining to the old archived .1 endpoint.
    for ans in results:
        bounds={k:Q(v) for k,v in ans["bounds"].items()};rv=Q(ans["exact_R"])
        req(rv>0,"positive comparison residual")
        attempts=[]
        for k in (1,2,4):
            y=Q(k*k)*Q(init["l2_error_squared_upper"])+Q(init["curl_error_squared_upper"])
            step=hand.try_step(bounds,rv,k,y,h)
            attempts.append(dict(k=k,**step))
        ans["propagation"]=attempts
        ans["full_first_slab_conditional"]=any(x["accepted"] for x in attempts)
        print("NS_TAYLOR47_METHOD",json.dumps(ans),flush=True)
    aff,tay=results
    result=dict(scope=SCOPE,h=str(h),source=cert.sha(args.initial),receipt_sha256=cert.sha(args.receipt),
        initial_error=init,taylor_derivative_numeric_check=derivative_check,
        taylor_to_affine_R_ratio=tay["R"]/aff["R"],methods=results,
        endpoint_reference_ratio=float(norms[2]["gate"]),
        archived_01_endpoint_matching=False,
        any_conditional_first_slab=any(a["full_first_slab_conditional"] for a in results),
        later_handoff="NOT_AUDITED",actual_R3_gate_entry="UNKNOWN",
        universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    dump(args.out/"summary.json",result)
    print("NS_TAYLOR47_SUMMARY",json.dumps({k:v for k,v in result.items() if k!="methods"}),flush=True)

def selftest():
    count=0
    for d in (1,2):
        for a,b in (([Q(i-2,3) for i in range(d+1)],[Q(2*i+1,7) for i in range(d+1)]),
                    ([Q((-1)**i*(i+1),5) for i in range(d+1)],[Q(i*i+1,3) for i in range(d+1)])):
            n=2*d
            p=[sum(w*a[i]*b[j] for i,j,w in weights(d,k))/math.comb(n,k) for k in range(n+1)]
            v=[sum(w*a[i] for i,j,w in weights(d,k))/math.comb(n,k) for k in range(n+1)]
            da=[d*(a[i+1]-a[i]) for i in range(d)]
            dv=[sum(w*da[i] for i,w in deriv_weights(d,k))/math.comb(n,k) for k in range(n+1)]
            for s in map(Q,("0","1/13","1/4","1/2","2/3","11/13","1")):
                req(bern(p,s)==bern(a,s)*bern(b,s),"product weights")
                req(bern(v,s)==bern(a,s),"degree elevation")
                req(bern(dv,s)==bern(da,s),"derivative elevation")
                count+=3
    # Independent direct 3D convolution of a nonzero signed complex
    # vector control, including every quadratic Bernstein coefficient.
    from itertools import product
    rng=np.random.default_rng(47)
    c=[(rng.integers(-3,4,(3,3,3,3)).astype(object),rng.integers(-3,4,(3,3,3,3)).astype(object)) for _ in range(3)]
    p=PackedProducts(c);w=[cert.curl(x,y,1) for x,y in c]
    def direct(a,b):
        rr=np.zeros((3,5,5,5),dtype=object);ri=rr.copy()
        for x,y in product(np.ndindex((3,3,3)),repeat=2):
            z=tuple(i+j for i,j in zip(x,y))
            av=[a[t][(slice(None),)+x] for t in (0,1)]
            bv=[b[t][(slice(None),)+y] for t in (0,1)]
            for i,j,k in ((0,1,2),(1,2,0),(2,0,1)):
                rr[(i,)+z]+=av[0][j]*bv[0][k]-av[1][j]*bv[1][k]-av[0][k]*bv[0][j]+av[1][k]*bv[1][j]
                ri[(i,)+z]+=av[0][j]*bv[1][k]+av[1][j]*bv[0][k]-av[0][k]*bv[1][j]-av[1][k]*bv[0][j]
        return rr,ri
    for k in range(5):
        want=[np.zeros((3,5,5,5),dtype=object) for _ in (0,1)]
        for i,j,v in weights(2,k):
            x=direct(c[i],w[j])
            for t in (0,1):want[t]+=cert.scale_exact(x[t],v)
        pp=p.control([0,1,2],k)
        for t in (0,1):
            got=np.stack([res.unpack(x[t],p.side,p.nb) for x in pp])
            req(np.array_equal(got,want[t]),"signed quadratic product replay")
    print("NS_TAYLOR47_SELFTEST",json.dumps(dict(status="PASS",rational_checks=count,exact_quartic_product_controls=5)),flush=True)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--initial",type=Path,required=True);p.add_argument("--receipt",type=Path,required=True)
    p.add_argument("--h",required=True);p.add_argument("--grid",type=int,default=32)
    a=p.parse_args();cert.verify_pi();selftest();a.out.mkdir(parents=True,exist_ok=False);audit(a)
if __name__=="__main__":main()
