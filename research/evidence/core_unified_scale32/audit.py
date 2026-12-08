"""Unified geometry, scale, directional dissipation and energy-clock audit.
R3 analytical criterion is conditional; periodic samples use a lower-order correction.
Finite scalar arithmetic checks do not certify NS continuum regularity."""
import csv, io, json, zipfile, hashlib, itertools, subprocess, sys, math
from pathlib import Path
from fractions import Fraction as F
out=Path("unified-scale-output");out.mkdir(exist_ok=True)
sources=[
 ("reference256","reference.zip","bd8924ae6dd12a0047c49136c551e137847aae770699b962aa1ff6824cdd236f","mechanism256-output/trace.csv",.08,256),
 ("six96-nu001","six001.zip","a9d29a3ae10d5a03555386e0ef6a2865f60be1f44960ab394976094b9111114f","result/losses.csv",.01,96),
 ("six96-nu004","six004.zip","8c207bc48ac248887806a788c7f90fc83fc4d6beb4f0919117829aa17d50c62d","result/losses.csv",.04,96),
 ("six128-nu001","fine001.zip","8613886af83702315bf3c0e6ad07fb761bc4a1c1feab55efa8910a43d99298f4","result/losses.csv",.01,128)]
def read(path,digest,name):
    with open(path,"rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==digest
    with zipfile.ZipFile(path) as a:
        matches=[n for n in a.namelist() if n==name or n.endswith("/"+name)]
        assert len(matches)==1,matches
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(io.StringIO(a.read(matches[0]).decode()))]
def write(name,data):
    if data:
        with (out/name).open("w") as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def enrich(r,nu,geometry):
    r=dict(r);Z=r["Z"];E=r["E"];P=r["P"];Q=r.get("Q",r.get("nuQ",0)/nu)
    assert min(Z,E,Q)>0
    R=P/(nu*Q);ell=math.sqrt(2*Z/Q);sigma=P/(2*Z);d=nu*Q/(2*Z)
    H=max(r["F"],0)/Z**2
    eta=max(r["P"]/r["capacity"],0) if geometry else 1.
    m=r["Dmag"]/(nu*Q) if geometry else 1.
    assert -1e-10<=m<=1+1e-10 and eta<=1+1e-10
    eta=min(1.,eta);m=max(0.,min(1.,m))
    mu=min(1.,m+2*Z/Q) if geometry else 1.
    shape=E*Q/(2*Z**2)
    assert shape>=1-1e-9,(shape,r)
    base=Z**2*(R-1)/R**4 if R>1 else 0.
    r.update(Q=Q,R=R,ell=ell,sigma=sigma,d=d,H=H,shape=shape,
        signed_log_rate=2*(sigma-d),energy_clock_log_rate=2*nu/E*shape*(R-1),
        eta_positive_or_upper_bound=eta,magnitude_fraction_or_upper_bound=m,
        periodic_safe_magnitude_fraction=mu,base_integrand=base,
        R3_form_integrand=base*eta**4*m**3,periodic_corrected_integrand=base*eta**4*mu**3,
        active_scale_R3=eta**2*m**1.5*Z*ell/nu**2,
        active_scale_periodic=eta**2*mu**1.5*Z*ell/nu**2,
        identity_error=abs((P-nu*Q)/Z-2*(sigma-d)))
    if geometry:
        r.update(d_ax=r["Dax"]/(2*Z),d_trans=r["Dtrans"]/(2*Z),
            d_dir=r["Ddir"]/(2*Z),d_curve=r["Dcurvature"]/(2*Z),d_dir_other=r["Ddir_other"]/(2*Z))
    return r
def integral(rows,key):
    return sum((b["t"]-a["t"])*(a[key]+b[key])/2 for a,b in zip(rows,rows[1:]))
def interp(a,b,t):
    x=(t-a["t"])/(b["t"]-a["t"])
    return {k:(1-x)*a[k]+x*b[k] for k in a}
def at(rows,t):
    if t<=rows[0]["t"]:return rows[0]
    if t>=rows[-1]["t"]:return rows[-1]
    for a,b in zip(rows,rows[1:]):
        if a["t"]<=t<=b["t"]:return interp(a,b,t)
    raise RuntimeError(t)
def peak(rows,key):
    r=max(rows,key=lambda r:r[key]);return {"value":r[key],"t":r["t"]}
def brief(r,geometry):
    keys=["t","E","Z","Q","P","F","R","ell","sigma","d","H","shape","eta_positive_or_upper_bound","magnitude_fraction_or_upper_bound","periodic_safe_magnitude_fraction"]
    if geometry:keys+=["d_ax","d_trans","d_dir","d_curve","d_dir_other"]
    return {k:r[k] for k in keys}
results=[]
for label,path,digest,name,nu,N in sources:
    data=read(path,digest,name)
    geometry="region" in data[0]
    g=[enrich(r,nu,geometry) for r in data if r.get("region",0)==0]
    assert len(g)==(851 if N==256 else 41 if nu==.04 else 76)
    assert all(b["t"]>a["t"] for a,b in zip(g,g[1:]))
    crossing=[]
    for a,b in zip(g,g[1:]):
        if a["F"]>0>=b["F"]:
            t=a["t"]+(b["t"]-a["t"])*a["F"]/(a["F"]-b["F"])
            center=enrich(interp(a,b,t),nu,geometry)
            before=enrich(at(g,t-.1),nu,geometry);after=enrich(at(g,t+.1),nu,geometry)
            delta={k:after[k]-before[k] for k in ("sigma","d","ell","shape")}
            if geometry:
                delta.update({k:after[k]-before[k] for k in ("d_ax","d_trans","d_dir","d_curve","d_dir_other")})
                delta["directional_magnitude_closure"]=delta["d"]-delta["d_ax"]-delta["d_trans"]-delta["d_dir"]
            crossing.append(dict(t=t,at=brief(center,geometry),before=brief(before,geometry),after=brief(after,geometry),delta=delta))
    assert crossing
    for r in g:
        r["HZ"]=r["H"]*r["Z"]
        r["log_energy_rate"]=2*nu*r["Z"]/r["E"]
        r["signed_log_energy_integrand"]=r["shape"]*(r["R"]-1)*r["log_energy_rate"]
    i0=integral(g,"base_integrand");i1=integral(g,"R3_form_integrand");i2=integral(g,"periodic_corrected_integrand")
    info=dict(label=label,N=N,nu=nu,source_digest=digest,samples=len(g),geometry_measured=geometry,
        crossings=crossing,max_tail=max(r.get("tailQ",r.get("tail_fraction",0)) for r in g),
        integral_base=i0,integral_R3_form_diagnostic=i1,integral_periodic_corrected=i2,
        correction_fraction=i2/i0 if i0 else None,
        max_H=peak(g,"H"),max_shape=peak(g,"shape"),
        min_active_scale_periodic=min(r["active_scale_periodic"] for r in g if r["R"]>1),
        clock=integral(g,"Z"),clock_from_energy=(g[0]["E"]-g[-1]["E"])/(2*nu),
        log_energy_clock=math.log(g[0]["E"]/g[-1]["E"]),
        signed_log_growth_integral=integral(g,"signed_log_energy_integrand"),
        actual_log_growth=math.log(g[-1]["Z"]/g[0]["Z"]),
        positive_log_growth_integral=integral(g,"HZ"),max_identity_error=max(r["identity_error"] for r in g))
    if geometry:
        region=[r for r in data if r["region"]==6]
        t0=crossing[0]["t"];end=g[-1]["t"]
        seq=[at(region,t0)]+[r for r in region if t0<r["t"]<end]+[at(region,end)]
        episodes=[];active=None
        def close():
            global active
            if active is not None:
                active["quadrature_defect"]=active["endpoint_gain"]-active["integrated_F"]
                active["decomposition_defect"]=active["integrated_F"]-active["physical"]-active["transport"]-active["projection_residual"]
                episodes.append(active);active=None
        for a,b in zip(seq,seq[1:]):
            cuts=[a["t"],b["t"]]
            if a["F"]*b["F"]<0:cuts.append(a["t"]+(b["t"]-a["t"])*a["F"]/(a["F"]-b["F"]))
            cuts=sorted(cuts)
            for x,y in zip(cuts,cuts[1:]):
                c,d=interp(a,b,x),interp(a,b,y)
                if c["F"]+d["F"]<=0:
                    close();continue
                if active is None:
                    active=dict(t0=x,t1=y,endpoint_gain=0.,integrated_F=0.,physical=0.,transport=0.,
                        advection=0.,diffusion=0.,mask_motion=0.,projection_residual=0.)
                active["t1"]=y;active["endpoint_gain"]+=d["Z"]-c["Z"]
                for key in ("F","P","nuQ","advection","diffusion","mask_motion","balance_defect"):
                    v=(y-x)*(c[key]+d[key])/2
                    if key=="F":active["integrated_F"]+=v
                    elif key=="P":active["physical"]+=v
                    elif key=="nuQ":active["physical"]-=v
                    elif key=="balance_defect":active["projection_residual"]+=v
                    else:active[key]+=v
                active["transport"]=sum(active[k] for k in ("advection","diffusion","mask_motion"))
        close();info["region6_after_global_turnover_positive_episodes"]=episodes
    results.append(info);write(label+".csv",g);print("UNIFIED_SCALE",json.dumps(info),flush=True)

# Exact R3 algebra conditioned on C<=K Z^(3/4) Qmag^(3/4) with K=nu=1.
# For smooth decaying div-free fields: ||S||2^2=Z and scalar GN on |omega|.
# R4 Q<=eta4 m3 Z3. In a periodic box the scalar GN needs a lower-order term.
domain=list(itertools.product(range(4),repeat=5))
def vals(a,b,c,d,e):
    eta=F(a+1,4);m=F(b+1,4);R=[F(5,4),F(4,3),F(3,2),F(2)][c]
    Z=F(4**d);Q=F(16**e);H=Q*(R-1)/Z**2
    bound=eta**4*m**3*Z*(R-1)/R**4
    premise=R**4*Q<=eta**4*m**3*Z**3
    return eta,m,R,Z,Q,H,bound,premise
def q(fn):return lambda *x:fn(*vals(*x))
queries=[
 ("refined_bound_failure",q(lambda eta,m,R,Z,Q,H,bound,p: p and H>bound),"UNSAT"),
 ("sharp_ratio_factor_failure",q(lambda eta,m,R,Z,Q,H,bound,p:(R-1)/R**4>F(27,256)),"UNSAT"),
 ("geometry_bound_exceeds_unweighted",q(lambda eta,m,R,Z,Q,H,bound,p:bound>Z*(R-1)/R**4),"UNSAT"),
 ("strict_geometry_improvement",q(lambda eta,m,R,Z,Q,H,bound,p:p and bound<Z*(R-1)/R**4),"SAT"),
 ("active_length_condition_failure",q(lambda eta,m,R,Z,Q,H,bound,p:p and eta**4*m**3*2*Z**3/Q<2*R**4),"UNSAT"),
 ("interpolation_premise_not_automatic",q(lambda eta,m,R,Z,Q,H,bound,p:not p),"SAT"),
 ("omitted_interpolation_can_break_refined_bound",q(lambda eta,m,R,Z,Q,H,bound,p:not p and H>bound),"SAT"),
 ("bounded_geometric_weight_alone_allows_large_growth",lambda a,b,c,d,e:2*(1+a+4*b+16*c)-1>16,"SAT")]
# Fixed-energy R3 compression of an initial field: lambda=m^2, Z~m^4,
# Q~m^8, P,C~m^9, eta and magnitude fraction invariant, R~m.
for k in range(1,129):
    assert F(2*k**9-k**8,k**8)==2*k-1
    assert F(2*k**9,6*k**9)==F(1,3)
native=[]
for name,pred,expected in queries:
    allowed=[i for i,x in enumerate(domain) if pred(*x)]
    assert ("SAT" if allowed else "UNSAT")==expected,(name,len(allowed))
    clauses=[" ".join(str(-(j+1) if i>>j&1 else j+1) for j in range(10))+" 0" for i in range(1024) if i not in allowed]
    cnf=out/(name+".cnf");cert=out/(name+".cert")
    cnf.write_text(f"p cnf 10 {len(clauses)}\n"+"\n".join(clauses)+"\n")
    raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(cnf),str(cert),"--seconds","20","--audit-seconds","20"],text=True)
    (out/(name+".json")).write_text(raw);result=json.loads(raw)
    assert result["status"]==expected and cert.is_file()
    native.append(dict(name=name,status=expected,witness=domain[allowed[0]] if allowed else None,
      allowed=len(allowed),cnf_sha256=hashlib.sha256(cnf.read_bytes()).hexdigest(),
      cert_sha256=hashlib.sha256(cert.read_bytes()).hexdigest()))
    print("NATIVE",json.dumps(native[-1]),flush=True)
(out/"summary.json").write_text(json.dumps(dict(scope="conditional R3 analytic criterion; periodic lower-order correction; sampled diagnostics and finite arithmetic only; global UNKNOWN",runs=results,native=native),indent=2))
print("UNIFIED_SCALE32_VERIFIED",len(native),flush=True)
