#!/usr/bin/env python3
"""STABILITY45: signed weighted H1 error comparison; no global proof promotion."""
import argparse, json, math, operator
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
import ns_clock_certificate43 as cert
import ns_residual44 as residual

NU=cert.NU
CUBIC=Q(27,625)/NU**3
DROOT=2**24
CAP=Q(25,64)
SCOPE="SIGNED_WEIGHTED_H1_CONDITIONAL_STABILITY_ONLY"

def req(ok,msg):
    if not ok: raise ValueError(msg)
def dump(p,d):p.write_text(json.dumps(d,sort_keys=True,indent=2,allow_nan=False)+"\n")
def l1(a,b,w=None):
    v=np.abs(a)+np.abs(b)
    if w is not None:v=v*w
    return int(np.sum(v))
def root_table(g):
    cs=[];ss=[]
    for j in range(g):
        k=j if j<=g//2 else j-g
        x=(cert.PI_LO+cert.PI_HI)*k/g
        co=sum(((-1)**i*x**(2*i)/math.factorial(2*i) for i in range(21)),Q(0))
        si=sum(((-1)**i*x**(2*i+1)/math.factorial(2*i+1) for i in range(21)),Q(0))
        for n in (41,42):
            req(abs(x)**n/math.factorial(n)+(cert.PI_HI-cert.PI_LO)/2+Q(1,2*DROOT)<Q(1,DROOT),"root enclosure")
        cs.append(round(co*DROOT));ss.append(round(si*DROOT))
    return (np.array([[cs[i*j%g] for j in range(g)] for i in range(g)],dtype=object),
            np.array([[ss[i*j%g] for j in range(g)] for i in range(g)],dtype=object))
def fold(a,g):
    for axis in range(3):
        x=np.moveaxis(a,axis,0);r=(x.shape[0]-1)//2
        b=np.zeros((g,)+x.shape[1:],dtype=object)
        for i in range(x.shape[0]):b[(i-r)%g]+=x[i]
        a=np.moveaxis(b,0,axis)
    return a
def eval_grid(ar,ai,g,C,S):
    a,b=fold(ar,g),fold(ai,g)
    for axis in range(3):
        x=np.moveaxis(a,axis,0);y=np.moveaxis(b,axis,0)
        shape=x.shape;X=x.reshape(g,-1);Y=y.reshape(g,-1)
        a=np.moveaxis((C@X-S@Y).reshape(shape),0,axis)
        b=np.moveaxis((S@X+C@Y).reshape(shape),0,axis)
    return a,b

def signed_node_bound(nodes):
    # All node matrices use the same positive integer denominator.
    # Gershgorin gives an initial upper bound; exact Sylvester tests
    # tighten it without trusting floating-point eigenvalues.
    upper=max(0,*[int(np.max(-nodes[i,i]+sum(np.abs(nodes[i,j]) for j in range(3) if j!=i))) for i in range(3)])+1
    lower=0
    def add(a,t):
        return np.frompyfunc(lambda v:operator.index(v)+t,1,1)(a)
    def positive(t):
        a,b,c=[add(nodes[i,i],t) for i in range(3)]
        d,e,f=nodes[0,1],nodes[0,2],nodes[1,2]
        return bool(np.all(a>0) and np.all(a*b-d*d>0)
             and np.all(a*b*c+2*d*e*f-a*f*f-b*e*e-c*d*d>0))
    req(positive(upper),"Gershgorin control")
    for _ in range(12):
        if upper-lower<=1:break
        mid=(upper+lower)//2
        if positive(mid):upper=mid
        else:lower=mid
    req(positive(upper),"exact signed node certificate")
    return upper

def field_bounds(ar,ai,d,L,g):
    r=(ar.shape[1]-1)//2;m=cert.mesh(r);m2=sum(x*x for x in m)
    qhi=2*cert.PI_HI/L
    # Frobenius gradient and Hessian sup: |m|<=sum|m_i| and
    # |m tensor m|_F=|m|^2, |complex vector|<=component l1.
    G=qhi*Q(l1(ar,ai,sum(np.abs(x) for x in m)),d)
    H=qhi*qhi*Q(l1(ar,ai,m2),d)
    C,S=root_table(g);nodes={};coeff={};second={}
    for i in range(3):
        for j in range(i,3):
            sr=-m[j]*ai[i]-m[i]*ai[j]
            si=m[j]*ar[i]+m[i]*ar[j]
            coeff[i,j]=coeff[j,i]=l1(sr,si)
            second[i,j]=second[j,i]=l1(sr,si,m2)
            v,_=eval_grid(sr,si,g,C,S);nodes[i,j]=nodes[j,i]=v
    den=2*d
    row=max(sum(coeff[i,j] for j in range(3)) for i in range(3))
    row2=max(sum(second[i,j] for j in range(3)) for i in range(3))
    # Each root component error <= 1/DROOT; product error in complex
    # modulus <= (1+2/DROOT)^3-1. Bound matrix error by max row sum.
    rooterr=Q(row,den)*((1+Q(2,DROOT))**3-1)
    # Multilinear interpolation error: telescoping 1D bounds
    # h_theta^2/8 * sup |partial_jj S| summed over axes.
    inter=Q(row2,den)*(2*cert.PI_HI/g)**2/8
    node=Q(signed_node_bound(nodes),den*DROOT**3)
    global_mu=min(Q(row,den),cert.sqrt_up(Q(2,3))*G/qhi)
    mu=min(global_mu,node+rooterr+inter)*qhi
    return dict(mu=cert.ceil_q(mu),G=cert.ceil_q(G),H=cert.ceil_q(H),
        global_mu=cert.ceil_q(global_mu*qhi),node_mu=cert.ceil_q(node*qhi),
        grid_error=cert.ceil_q(rooterr*qhi),interpolation_error=cert.ceil_q(inter*qhi),grid=g)

def rates(mu,G,H,R,k,eta,route):
    # y=k^2||e||_2^2+||grad e||_2^2. Keep -nu*k^2||grad e||^2.
    lam=Q(k*k)
    req(min(mu,G,H,R)>=0 and k>=1 and eta>0,"rate input")
    if route=="hessian":
        A=2*max(mu,2*mu-lam*NU)+H/k+eta
        B=R*R*(1/NU+lam/eta)
    else:
        # Integrate the Hessian term by parts. One strain term cancels.
        # (G X0+R)^2 <= (1+kap)G^2 X0^2+(1+1/kap)R^2.
        kap=Q(route)
        req(kap>0,"young split")
        A=2*mu+(1+kap)*G*G/(NU*lam)+eta
        B=R*R*((1+1/kap)/NU+lam/eta)
    return A,B,CUBIC

def duration(A,B,C,cap,y0=Q(0),n=256):
    # For y'<=f(y), any first crossing of cap needs time >= integral
    # dy/f(y). f increasing, so right Riemann sum is a lower bound.
    # Round each term downward to prevent exploding denominators.
    req(A>=0 and B>0 and C>=0 and 0<=y0<cap,"comparison domain")
    h=(cap-y0)/n;den=2**80;acc=0
    for i in range(1,n+1):
        y=y0+i*h;term=h/(A*y+B+C*y**3)*den
        acc+=term.numerator//term.denominator
    return Q(acc,den)

def endpoint_cap(b,k):
    # Largest rational sqrt(y) on 1e-4 lattice with strict gate.
    u,w=b["u"],b["w"];lo,hi=0,1000000
    def ok(i):
        z=Q(i,10000)
        return (u+z/k)**2*(w+z)**2<4*cert.KLO
    if not ok(0):return None
    while lo+1<hi:
        mid=(lo+hi)//2
        if ok(mid):lo=mid
        else:hi=mid
    return Q(lo,10000)**2 if lo else None

def search(bounds,R,b=None):
    mu,G,H=[bounds[x] for x in ("mu","G","H")]
    best={};count=0
    for k in (1,2,4,8,16):
        for eta in map(Q,(1,4,16,64,256,1024)):
            for route in ("hessian","1/4","1","4"):
                A,B,C=rates(mu,G,H,R,k,eta,route)
                for tag,cap in (("fixed_H1",CAP),("strict_endpoint",endpoint_cap(b,k) if b else None)):
                    if cap is None:continue
                    time=duration(A,B,C,cap);count+=1
                    if tag not in best or time>Q(best[tag]["time_lower"]):
                        best[tag]=dict(k=k,lambda_weight=k*k,eta=str(eta),route=route,A=str(A),B=str(B),C=str(C),
                            y_cap=str(cap),H1_error_upper=str(cert.sqrt_up(cap)),L2_error_upper=str(cert.sqrt_up(cap)/k),
                            time_lower=str(time),time_approx=float(time))
    return best,count

def initial(out):
    # U(t)=exp(nu t Delta)u0 on all R3, exactly zero initial error.
    # Heat convolution contracts the sup norms of derivative tensors;
    # all Gaussian Fourier moments below are rigorous upper bounds.
    v=1/cert.SIG**2;U=G=H=Q(0)
    for i,k,a in [(0,(0,1,0),Q(1)),(0,(1,0,-1),Q(1,4)),
                  (1,(1,1,0),Q(1)),(1,(0,1,1),Q(1,5)),
                  (2,(1,0,0),Q(1)),(2,(1,0,1),Q(3,10))]:
        k2=sum(x*x for x in k);m2=k2+3*v
        m4=k2*k2+10*k2*v+15*v*v
        cross2=k2-k[i]*k[i]+2*v
        U+=cert.AMP*a*cert.sqrt_up(cross2)
        G+=cert.AMP*a*cert.sqrt_up(cross2*m2)
        H+=cert.AMP*a*cert.sqrt_up(cross2*m4)
    mu=cert.ceil_q(cert.sqrt_up(Q(2,3))*G)
    init=cert.initial_bounds()
    R=cert.ceil_q(U*init["w"]) # no time derivative or diffusion defect
    bounds=dict(mu=mu,G=cert.ceil_q(G),H=cert.ceil_q(H))
    best,n=search(bounds,R)
    tau=Q(best["fixed_H1"]["time_lower"])/2
    enst=cert.KLO/(4*NU*(init["w"]**2/2)**2)
    result=dict(scope="EXACT_R3_HEAT_REFERENCE_CONDITIONAL_ERROR_ONLY",initial_error="0",
        U_sup=str(U),mu=str(mu),G=str(bounds["G"]),H=str(bounds["H"]),R=str(R),
        R_approx=float(R),initial_heat_error_window=str(tau),initial_heat_error_window_approx=float(tau),
        analytical_smooth_horizon_lower=float(enst),best=best,catalog=n,
        actual_compact_transition="UNKNOWN",actual_R3_gate_entry="UNKNOWN",universal_regularity="UNKNOWN")
    dump(out/"initial.json",result)
    print("NS_STABILITY45_INITIAL",json.dumps(result),flush=True)

def audit_pair(path0,path1,receipt,g,out):
    old=json.loads(receipt.read_text())
    req(old["scope"]==residual.SCOPE and old["r"]==12 and old["sources"]==[cert.sha(path0),cert.sha(path1)],"pinned residual receipt")
    a,ar,ai,d=residual.load_candidate(path0,12)
    b,br,bi,e=residual.load_candidate(path1,12)
    req(a["t"]==Q(old["t0"]) and b["t"]==Q(old["t1"]) and b["t"]-a["t"]==Q(1,10) and a["L"]==b["L"]==16,"slab metadata")
    R=Q(old["exact_chosen_R"]);req(R>0 and d==e,"residual data")
    aa=field_bounds(ar,ai,d,a["L"],g);bb=field_bounds(br,bi,e,b["L"],g)
    # Convexity of -lambda_min(S), gradient and Hessian norm makes
    # the maximum endpoint bound valid for the full affine slab.
    bounds={x:max(aa[x],bb[x]) for x in ("mu","G","H")}
    best,n=search(bounds,R,b);h=b["t"]-a["t"]
    outdata=dict(scope=SCOPE,t0=str(a["t"]),t1=str(b["t"]),grid=g,
        source_hashes=[cert.sha(path0),cert.sha(path1),cert.sha(receipt)],
        R=str(R),mu=float(bounds["mu"]),G=float(bounds["G"]),H=float(bounds["H"]),
        endpoint_bounds=[{k:str(v) for k,v in x.items()} for x in (aa,bb)],
        best=best,catalog=n,old_zero_start_advance=old["hypothetical_zero_start_advance"],
        fixed_cap_full_slab=Q(best["fixed_H1"]["time_lower"])>h,
        hypothetical_strict_endpoint_full_slab=("strict_endpoint" in best and Q(best["strict_endpoint"]["time_lower"])>h),
        actual_start_error="UNKNOWN",actual_continuous_R3_prefix="UNKNOWN",
        actual_R3_gate_entry="UNKNOWN",universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    dump(out/"summary.json",outdata);print("NS_STABILITY45_SUMMARY",json.dumps(outdata),flush=True)

def selftest():
    cert.verify_pi();req(cert.PI_LO>Q(25,8),"Fourier infinity constant")
    for g in (8,16,32):
        C,S=root_table(g)
        ar=np.zeros((3,3,3),dtype=object);ai=ar.copy()
        ar[1,1,1]=3;ar[0,1,1]=ar[2,1,1]=2
        a,b=eval_grid(ar,ai,g,C,S)
        req(all(a[j,0,0]==(3*DROOT+4*C[j,1])*DROOT**2 for j in range(g)),"exact cosine replay")
    # Nonzero real solenoidal shear: |S_theta|min eigen=1, theta
    # derivative of velocity 2 cos(theta) has strain magnitude 1.
    ar=np.zeros((3,3,3,3),dtype=object);ai=ar.copy()
    ar[1,0,1,1]=ar[1,2,1,1]=1
    b=field_bounds(ar,ai,1,Q(16),16)
    req(b["mu"]>=2*cert.PI_LO/16 and b["mu"]<=b["global_mu"],"shear signed strain control")
    for A,B in ((Q(5),Q(1)),(Q(0),Q(1)),(Q(100),Q(1,100))):
        x=duration(A,B,CUBIC,CAP,n=256)
        req(0<x<=CAP/B and duration(A,B,CUBIC,CAP,n=512)+Q(512,2**80)>=x,"comparison refinement")
    print("NS_STABILITY45_SELFTEST",json.dumps(dict(status="PASS",grids=[8,16,32],shear=True,comparison=True)),flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--pair",type=Path,nargs=2);p.add_argument("--receipt",type=Path);p.add_argument("--grid",type=int,default=32)
    a=p.parse_args();req(bool(a.pair)==bool(a.receipt),"pair and receipt")
    selftest();a.out.mkdir(parents=True,exist_ok=False);initial(a.out)
    if a.pair:audit_pair(*a.pair,a.receipt,a.grid,a.out)
if __name__=="__main__":main()
