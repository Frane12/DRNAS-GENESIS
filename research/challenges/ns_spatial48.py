#!/usr/bin/env python3
"""SPATIAL48: exact initial spatial decomposition and compact pressure fitting.

Floating-point choices define candidate fields only. Norms, Gram fits,
spectral projections and control comparisons use rational arithmetic.
Periodic projection is a diagnostic, NOT the R3 Leray projection.
"""
import argparse, gc, json, math
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
import ns_clock_certificate43 as cert
import ns_residual44 as res
import ns_stability45 as stab
import ns_handoff46 as hand
import ns_nonlinear_taylor47 as tay
L=Q(16); NU=cert.NU
SCOPE="SPATIAL48_EXACT_CANDIDATE_RESIDUAL_DIAGNOSTICS_ONLY"

def req(ok,msg):
    if not ok:raise ValueError(msg)
def dump(p,d):p.write_text(json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+"\n")
def scale(a,k):return cert.scale_exact(a,k)
def centered(a,r):
    n=(a.shape[-1]-1)//2
    req(0<=r<=n,"centered crop")
    s=slice(n-r,n+r+1)
    return a[...,s,s,s]
def windowed(a,p):
    if p==0:return a,1
    c,d=cert.window(p)
    for axis in range(a.ndim-3,a.ndim):a=cert.conv_axis(a,c,axis)
    return a,d**3
def quant(a):
    a=(a+np.conj(a[...,::-1,::-1,::-1]))/2
    req(np.all(np.isfinite(a)) and np.max(np.abs(a))*cert.SCALE<2**60,"dyadic range")
    return np.rint(a.real*cert.SCALE).astype(np.int64),np.rint(a.imag*cert.SCALE).astype(np.int64)
def inner(a,b):
    # All coefficient arrays are real/imag integer numerators.
    # Crop the larger centered polynomial to the intersection support.
    ar,ai,d=a;br,bi,e=b
    r=min((ar.shape[-1]-1)//2,(br.shape[-1]-1)//2)
    ar,ai,br,bi=[centered(x,r) for x in (ar,ai,br,bi)]
    return L**3*Q(sum(int(np.sum(ar[j]*br[j]+ai[j]*bi[j])) for j in range(3)),d*e)
def gram_fit(raw,g,c):
    # Exact least-squares fit over span of two actual compact gradients.
    S=inner(raw,raw);a,b,z=inner(g,g),inner(g,c),inner(c,c)
    u,v=inner(raw,g),inner(raw,c)
    det=a*z-b*b;req(a>=0 and z>=0 and det>=0,"Gram positivity")
    if det>0:
        x=(z*u-b*v)/det;y=(a*v-b*u)/det
    elif a>0:x=u/a;y=Q(0)
    elif z>0:x=Q(0);y=v/z
    else:x=y=Q(0)
    err=S-2*x*u-2*y*v+x*x*a+2*x*y*b+y*y*z
    req(0<=err<=S,"nonnegative least squares")
    if det>0:req(a*x+b*y==u and b*x+z*y==v,"normal equations")
    return err,x,y
def compact_grad(ar,ai,p):
    ar,d=windowed(ar.astype(object),p);ai,e=windowed(ai.astype(object),p);req(d==e,"window denominator")
    req(np.array_equal(ar,ar[::-1,::-1,::-1]) and np.array_equal(ai,-ai[::-1,::-1,::-1]),"real pressure")
    m=cert.mesh((ar.shape[0]-1)//2)
    return np.stack([-a*ai for a in m]),np.stack([a*ar for a in m]),cert.SCALE*d
def pressure_fit(rr,ri,D,L0,pr,p,save=None):
    req(L0==L and p>=3,"whole-space pressure geometry")
    R=(rr.shape[1]-1)//2;pr=min(pr,R-3*p)
    req(pr>=1,"pressure support")
    x=centered(rr,pr).astype(float)/float(D);y=centered(ri,pr).astype(float)/float(D)
    m=np.array(np.meshgrid(*([np.arange(-pr,pr+1,dtype=float)]*3),indexing="ij"))
    m2=np.sum(m*m,axis=0)
    z=np.divide(-1j*np.sum(m*(x+1j*y),axis=0),m2,out=np.zeros_like(m2,dtype=complex),where=m2>0)
    ar,ai=quant(z)
    g=compact_grad(ar,ai,p)
    one=np.array([[[cert.SCALE]]],dtype=object)
    c=compact_grad(one,np.zeros_like(one),p)
    raw=(rr,ri,D);S=inner(raw,raw)
    # The unscaled correction is an exact replay of the old type of
    # estimate; the constant mode is also allowed to change under cutoff.
    plain=S-2*inner(raw,g)+inner(g,g);req(plain>=0,"plain norm")
    err,x,y=gram_fit(raw,g,c)
    req(err<=plain,"least-squares improvement")
    if save is not None:
        np.savez_compressed(save,ar=ar,ai=ai,pr=pr,p=p,scale=cert.SCALE,
                            fitted_scale=str(x),fitted_constant=str(y))
    return dict(pr=pr,p=p,plain=str(cert.sqrt_up(plain)),fitted=str(cert.sqrt_up(err)),
                fitted_sq=str(err),scale=str(x),constant=str(y))
def exact_periodic_projection(rr,ri,D,cut):
    # Exact periodic Leray energy by integer shell accumulation. The
    # zero mode is unchanged. No pressure projection onto R3 is implied.
    r=(rr.shape[-1]-1)//2;m=cert.mesh(r);m2=sum(x*x for x in m)
    region=(np.maximum.reduce(np.broadcast_arrays(*(np.abs(x) for x in m)))<=cut)
    raw=rr[0]*rr[0]+ri[0]*ri[0]
    for j in (1,2):raw+=rr[j]*rr[j]+ri[j]*ri[j]
    dr=sum(m[j]*rr[j] for j in range(3));di=sum(m[j]*ri[j] for j in range(3))
    shell=[{},{}];s=[0,0]
    for a,b,c,k,low in zip(raw.flat,dr.flat,di.flat,m2.flat,region.flat):
        i=0 if low else 1;s[i]+=int(a);k=int(k)
        if k:shell[i][k]=shell[i].get(k,0)+int(b)**2+int(c)**2
    ans=[]
    for i in range(2):
        # Outward rounding per shell prevents huge least-common denominators.
        f=L**3/D**2;rawsq=f*s[i]
        gl=sum((hand.floorq(f*Q(v,k)) for k,v in shell[i].items()),Q(0))
        gh=min(rawsq,sum((hand.ceilq(f*Q(v,k)) for k,v in shell[i].items()),Q(0)))
        req(0<=gl<=gh<=rawsq,"orthogonal projection")
        sl,sh=rawsq-gh,rawsq-gl
        ans.append(dict(raw_sq=str(rawsq),solenoidal_sq=str(sh),gradient_sq=str(gh),
                        solenoidal_sq_lower=str(sl),gradient_sq_lower=str(gl),
                        solenoidal_upper=float(cert.sqrt_up(sh)),gradient_upper=float(cert.sqrt_up(gh))))
    return ans
def dual_lower(rr,ri,D,unc,pr=16,p=4):
    # A compact curl of a dyadic potential is a legitimate solenoidal
    # test function on R3. Cauchy-Schwarz supplies a true lower bound.
    R=(rr.shape[1]-1)//2;pr=min(pr,R-3*p)
    req(pr>=1,"dual support")
    m=np.array(np.meshgrid(*([np.arange(-pr,pr+1,dtype=float)]*3),indexing="ij"))
    m2=np.sum(m*m,axis=0)
    v=(centered(rr,pr).astype(float)+1j*centered(ri,pr).astype(float))/float(D)
    z=np.divide(1j*np.cross(m,v,axisa=0,axisb=0,axisc=0),m2,
                out=np.zeros_like(v),where=m2>0)
    ar,ai=quant(z);ar,d=windowed(ar.astype(object),p);ai,e=windowed(ai.astype(object),p);req(d==e,"dual denominator")
    ur,ui=cert.curl(ar,ai,(ar.shape[1]-1)//2)
    test=(ur,ui,cert.SCALE*d)
    S=inner(test,test)
    if S==0:return Q(0)
    # Exact divergence check, not a periodic-only projection assertion.
    m=cert.mesh((ur.shape[1]-1)//2)
    for u in (ur,ui):req(not np.any(sum(m[i]*u[i] for i in range(3))),"dual divergence")
    return max(Q(0),abs(inner((rr,ri,D),test))/cert.sqrt_up(S)-unc)
def residual_snapshot(ar,ai,atr,ati,r,p):
    ar,w=windowed(ar.astype(object),p);ai,w2=windowed(ai.astype(object),p)
    atr,w3=windowed(atr.astype(object),p);ati,w4=windowed(ati.astype(object),p)
    req(w==w2==w3==w4,"reference denominators")
    rad=r+3*p;n=2*rad+1;D0=cert.SCALE*w
    ur,ui=cert.curl(ar,ai,rad);tr,ti=cert.curl(atr,ati,rad)
    del ar,ai,atr,ati
    u=cert.norm_data(ur,ui,D0,L)
    wr,wi=cert.curl(ur,ui,rad)
    A=max(1,int(np.max(np.abs(ur))),int(np.max(np.abs(ui))))
    W=max(1,int(np.max(np.abs(wr))),int(np.max(np.abs(wi))))
    bound=8*n**3*A*W;nb=max(1,((2*bound).bit_length()+7)//8)
    req(1<<(8*nb-1)>bound,"balanced digit bound")
    side=2*n-1
    z=res.packed_cross(res.pack_vector(ur,ui,side,nb),res.pack_vector(wr,wi,side,nb))
    del wr,wi
    qlo=2*cert.PI_LO/L;qhi=2*cert.PI_HI/L;q=(qlo+qhi)/2
    unc=cert.ceil_q((qhi-qlo)/2*u["sup"]*cert.sqrt_up(L**3*u["s1"])+
          NU*max(qhi*qhi-q*q,q*q-qlo*qlo)*cert.sqrt_up(L**3*u["s2"]),10**18)
    coeff=[1/Q(D0),NU*q*q/D0,q/(D0*D0)]
    D=math.lcm(*(x.denominator for x in coeff));a,b,c=[int(x*D) for x in coeff]
    m2=sum(x*x for x in cert.mesh(rad))
    rr=[];ri=[]
    for j,(x,y) in enumerate(z):
        nr=res.unpack(x,side,nb);ni=res.unpack(y,side,nb)
        req(max(int(np.max(np.abs(nr))),int(np.max(np.abs(ni))))<=bound,"convolution bound")
        rr.append(res.embed(scale(tr[j],a)+scale(m2*ur[j],b),side)-scale(nr,c))
        ri.append(res.embed(scale(ti[j],a)+scale(m2*ui[j],b),side)-scale(ni,c))
    rr,ri=np.stack(rr),np.stack(ri)
    req(cert.symmetric(rr,ri),"real residual")
    del z,tr,ti;gc.collect()
    return rr,ri,D,unc,(ur,ui,D0),u
def archived(path,receipt):
    rec=json.loads(receipt.read_text())
    with np.load(path,allow_pickle=False) as z:
        req(int(z["r"])==12 and int(z["p"])==4 and int(z["q"])==3 and int(z["scale"])==cert.SCALE and float(z["L"])==16,"archived controls metadata")
        req(str(z["basis"])=="BERNSTEIN_DEGREE_2_NOT_SNAPSHOTS" and str(z["source_sha256"])==rec["source"] and str(z["interval"])==rec["h"],"receipt provenance")
        ar=z["ar"];ai=z["ai"]
        req(ar.dtype==ai.dtype==np.int64 and ar.shape==ai.shape==(3,3,25,25,25),"control shape")
        req(all(cert.symmetric(x,y) for x,y in zip(ar,ai)),"control reality")
        return rec,list(zip(ar,ai))
def make_snapshot(args):
    rec,ctrl=archived(args.controls,args.receipt)
    req(Q(rec["h"])==Q(1,10000),"initial diagnostic uses smallest archived slab")
    r=args.r
    if r==12:
        ar,ai=ctrl[0];br,bi=ctrl[1]
        fac=2/Q(rec["h"]);req(fac.denominator==1,"integer derivative factor")
        tr=scale(br.astype(object)-ar.astype(object),int(fac))
        ti=scale(bi.astype(object)-ai.astype(object),int(fac))
        source="ARCHIVED_TAYLOR47_EXACT_INITIAL_DERIVATIVE"
    else:
        if r<12:ar,ai=[centered(x,r) for x in ctrl[0]]
        else:
            old=hand.R;hand.R=r
            try:
                path=args.out/"regenerated_initial.npz";hand.initial_candidate(path,"gaussian")
                with np.load(path,allow_pickle=False) as z:ar,ai=z["ar"],z["ai"]
            finally:hand.R=old
        old=tay.R;tay.R=r
        try:d1,_,check=tay.taylor_derivatives((ar.astype(float)+1j*ai.astype(float))/cert.SCALE)
        finally:tay.R=old
        tr,ti=quant(d1)
        source="FRESH_GALERKIN_DERIVATIVE_SELECTED_NUMERICALLY_AND_QUANTIZED"
    # First the unwindowed reference on the torus, then the compact
    # reference on R3 with precisely the same potential/derivative.
    rows=[]
    for p in ([0,args.p] if args.p else [0]):
        rr,ri,D,unc,U,norms=residual_snapshot(ar,ai,tr,ti,r,p)
        proj=exact_periodic_projection(rr,ri,D,r)
        row=dict(r=r,p=p,source=source,domain="R3_COMPACT" if p else "PERIODIC_ONLY",
            raw_upper=float(res.norm(rr,ri,D,L)+unc),periodic_projection_at_q_midpoint=proj,
            q_uncertainty=str(unc),pressure=[])
        if p:
            initial=cert.initial_bounds();ip=hand.overlap(*U)
            e0=initial["u"]**2+L**3*norms["s0"]-2*ip[0][0]
            e1=initial["w"]**2+L**3*(2*cert.PI_HI/L)**2*norms["s1"]-2*ip[1][0]
            req(e0>=0 and e1>=0,"initial overlap upper")
            row["initial_error_upper"]=[float(cert.sqrt_up(e0)),float(cert.sqrt_up(e1))]
            trials=[]
            for pr,pp in ((8,4),(16,4),(16,6),(24,8)):
                if pr+3*pp>(rr.shape[-1]-1)//2:continue
                a=pressure_fit(rr,ri,D,L,pr,pp,args.out/("pressure_r%d_p%d.npz"%(pr,pp)))
                a["R3_projected_upper"]=float(Q(a["fitted"])+unc);trials.append(a)
                print("NS_SPATIAL48_PRESSURE",json.dumps(a),flush=True)
            row["pressure"]=trials
            req(bool(trials),"pressure catalog")
            hi=min(Q(a["fitted"])+unc for a in trials)
            lo=dual_lower(rr,ri,D,unc)
            req(lo<=hi,"dual lower vs gradient upper")
            row["R3_projected_upper"]=float(hi);row["R3_projected_lower"]=float(lo)
            row["R3_upper_exact"]=str(hi);row["R3_lower_exact"]=str(lo)
        rows.append(row);print("NS_SPATIAL48_SNAPSHOT",json.dumps(row),flush=True)
        del rr,ri,U;gc.collect()
    dump(args.out/"summary.json",dict(scope=SCOPE,artifact_sha256=cert.sha(args.controls),
        receipt_sha256=cert.sha(args.receipt),rows=rows,actual_R3_gate_entry="UNKNOWN",universal_regularity="UNKNOWN"))
def slab(args):
    rec,ctrl0=archived(args.controls,args.receipt)
    h=Q(rec["h"]);req(h in (Q(1,1000),Q(1,100)),"slab test horizon")
    ctrl,den=tay.compact(ctrl0);norms=[cert.norm_data(a,b,den,L) for a,b in ctrl]
    pack=tay.PackedProducts(ctrl)
    fitting=[];old=res.compact_pressure
    def better(rr,ri,D,L0):
        i=len(fitting)
        p=[pressure_fit(rr,ri,D,L0,pr,pp,args.out/("control%d_r%d_p%d.npz"%(i,pr,pp))) for pr,pp in ((16,4),(24,8))]
        fitting.append(p)
        return min(Q(a["fitted"]) for a in p)
    # Reuse the exact Bernstein residual kernel; only replace its
    # gradient trial by a larger, exactly fitted compact scalar space.
    res.compact_pressure=better
    try:result=tay.residual_audit(ctrl,den,norms,pack,[0,1,2],h,"expanded_compact_pressure")
    finally:res.compact_pressure=old
    del pack;gc.collect()
    fb=[stab.field_bounds(a,b,den,L,args.grid) for a,b in ctrl]
    bounds={k:max(x[k] for x in fb) for k in ("mu","G","H")}
    init=rec["initial_error"]
    # Recompute the same initial overlap, rather than blindly trusting
    # the previous numerical result or resetting the error.
    ip=hand.overlap(ctrl[0][0],ctrl[0][1],den);orig=cert.initial_bounds()
    e0=hand.ceilq(orig["u"]**2+L**3*norms[0]["s0"]-2*ip[0][0])
    e1=hand.ceilq(orig["w"]**2+L**3*(2*cert.PI_HI/L)**2*norms[0]["s1"]-2*ip[1][0])
    req(str(e0)==init["l2_error_squared_upper"] and str(e1)==init["curl_error_squared_upper"],"initial overlap replay")
    rv=Q(result["exact_R"]);req(rv>0,"positive comparison residual")
    attempts=[dict(k=k,**hand.try_step(bounds,rv,k,k*k*e0+e1,h)) for k in (1,2,4)]
    prior=[a for a in rec["methods"] if a["method"]=="nonlinear_taylor2"];req(len(prior)==1,"parent Taylor receipt")
    out=dict(scope="SPATIAL48_CONTINUOUS_SLAB_CONDITIONAL_STABILITY_ONLY",h=str(h),old_R=prior[0]["R"],
      new_R=result["R"],exact_R=result["exact_R"],ratio=result["R"]/prior[0]["R"],bounds={k:str(v) for k,v in bounds.items()},
      pressure_fits=fitting,residual=result,propagation=attempts,full_conditional_slab=any(a["accepted"] for a in attempts),
      later_handoff="NOT_AUDITED",actual_R3_gate_entry="UNKNOWN",universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    dump(args.out/"summary.json",out);print("NS_SPATIAL48_SLAB",json.dumps({k:v for k,v in out.items() if k not in ("pressure_fits","residual")}),flush=True)
def selftest():
    cert.verify_pi()
    # Independent exact Gram example: r=(3,4,5), g=(1,0,0), c=(1,1,0).
    # All fields represented as constant vector polynomials for this
    # arithmetic-only fixture; they are not compact PDE fields.
    def field(v):
        a=np.array(v,dtype=object).reshape(3,1,1,1)
        return a,np.zeros_like(a),1
    err,x,y=gram_fit(field([3,4,5]),field([1,0,0]),field([1,1,0]))
    req((err,x,y)==(25*L**3,Q(-1),Q(4)),"Gram fixture")
    err,x,y=gram_fit(field([3,4,5]),field([1,0,0]),field([2,0,0]))
    req(err==41*L**3,"dependent Gram fixture")
    rr=np.zeros((3,3,3,3),dtype=object);ri=rr.copy()
    rr[0,0,1,1]=rr[0,2,1,1]=3
    rr[1,0,1,1]=rr[1,2,1,1]=4
    rr[2,1,1,1]=5
    p=exact_periodic_projection(rr,ri,1,0)
    req(Q(p[0]["solenoidal_sq"])==25*L**3 and Q(p[1]["solenoidal_sq"])==32*L**3 and Q(p[1]["gradient_sq"])==18*L**3,"periodic projection fixture")
    # Compact gradient is real and the curl of that gradient vanishes.
    a=np.zeros((3,3,3),dtype=object);a[1,1,1]=cert.SCALE;a[0,1,1]=a[2,1,1]=2
    g=compact_grad(a,np.zeros_like(a),4)
    for x in cert.curl(g[0],g[1],(g[0].shape[-1]-1)//2):req(not np.any(x),"gradient curl control")
    print("NS_SPATIAL48_SELFTEST",json.dumps(dict(status="PASS",gram=True,periodic_projection=True,gradient_curl=True)),flush=True)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True);p.add_argument("--controls",type=Path,required=True);p.add_argument("--receipt",type=Path,required=True)
    p.add_argument("--mode",choices=("snapshot","slab"),required=True);p.add_argument("--r",type=int,default=12)
    p.add_argument("--p",type=int,default=4);p.add_argument("--grid",type=int,default=32)
    a=p.parse_args();req(res.FAST and a.r in (8,12,18) and a.p in (0,4,6),"supported configuration")
    selftest();a.out.mkdir(parents=True,exist_ok=False)
    (make_snapshot if a.mode=="snapshot" else slab)(a)
if __name__=="__main__":main()
