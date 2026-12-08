"""Geometry-capacity audit on pinned periodic loss archives; finite controls, not a continuum proof."""
import csv, io, json, zipfile, hashlib, itertools, subprocess, sys
from pathlib import Path
from fractions import Fraction as F
out=Path("geometry-capacity-output");out.mkdir(exist_ok=True)
sources=[
 ("six96-nu001","six001.zip","a9d29a3ae10d5a03555386e0ef6a2865f60be1f44960ab394976094b9111114f",.01,96),
 ("six96-nu004","six004.zip","8c207bc48ac248887806a788c7f90fc83fc4d6beb4f0919117829aa17d50c62d",.04,96),
 ("six128-nu001","fine001.zip","8613886af83702315bf3c0e6ad07fb761bc4a1c1feab55efa8910a43d99298f4",.01,128)]
def read(path,digest):
    with open(path,"rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==digest
    with zipfile.ZipFile(path) as a:
        matches=[n for n in a.namelist() if n=="result/losses.csv" or n.endswith("/result/losses.csv")]
        assert len(matches)==1,matches
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(io.StringIO(a.read(matches[0]).decode()))]
def write(name,data):
    if data:
        with (out/name).open("w") as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def enrich(r):
    r=dict(r); C=r["capacity"];D=r["nuQ"];assert C>0 and D>0
    r.update(eta=r["P"]/C,critical=D/C,margin=(r["P"]-D)/C,
      directional_fraction=r["Ddir"]/D,magnitude_fraction=r["Dmag"]/D,
      transport=r["advection"]+r["diffusion"]+r["mask_motion"])
    assert r["eta"]<=1+1e-10
    return r
def interp(a,b,t):
    x=(t-a["t"])/(b["t"]-a["t"])
    return enrich({k:(1-x)*a[k]+x*b[k] for k in a})
def at(rows,t):
    if t<=rows[0]["t"]:return rows[0]
    if t>=rows[-1]["t"]:return rows[-1]
    for a,b in zip(rows,rows[1:]):
        if a["t"]<=t<=b["t"]:return interp(a,b,t)
    raise RuntimeError(t)
def delta(a,b):
    # Exact two-endpoint product rule: delta P=mean(C)*delta eta + mean(eta)*delta C.
    de=b["eta"]-a["eta"];dc=b["critical"]-a["critical"]
    cap=.5*(a["capacity"]+b["capacity"])*de
    amp=.5*(a["eta"]+b["eta"])*(b["capacity"]-a["capacity"])
    diss=b["nuQ"]-a["nuQ"]
    delta_f=(b["P"]-b["nuQ"])-(a["P"]-a["nuQ"])
    return dict(t0=a["t"],t1=b["t"],delta_eta=de,delta_threshold=dc,
        delta_margin=b["margin"]-a["margin"],efficiency_contribution=cap,
        capacity_contribution=amp,minus_delta_dissipation=-diss,delta_intrinsic_F=delta_f,
        closure=delta_f-cap-amp+diss)
def brief(r):
    return {k:r[k] for k in ("t","F","Z","P","nuQ","capacity","eta","critical","margin","directional_fraction","magnitude_fraction","tailQ")}
results=[]
for label,path,digest,nu,N in sources:
    data=[enrich(r) for r in read(path,digest)]
    g=[r for r in data if r["region"]==0];assert len(g)>2
    reg=[[r for r in data if r["region"]==i] for i in range(1,8)]
    assert all(len(rr)==len(g) for rr in reg)
    crossing=[]
    for a,b in zip(g,g[1:]):
        if a["F"]>0>=b["F"]:
            t=a["t"]+(b["t"]-a["t"])*a["F"]/(a["F"]-b["F"])
            center=at(g,t);before=at(g,t-.1);after=at(g,t+.1)
            crossing.append(dict(t=t,at=brief(center),bracket=delta(a,b),
                before=brief(before),after=brief(after),window=delta(before,after),
                prior_window=delta(before,center),following_window=delta(center,after)))
    assert crossing
    partition={k:max(abs(sum(rr[j][k] for rr in reg)-g[j][k]) for j in range(len(g))) for k in ("P","nuQ","capacity","geometry_deficit")}
    max_identity=max(abs(r["capacity"]-r["geometry_deficit"]-r["P"]) for r in data)
    margin_defect=max(abs(r["F"]-r["capacity"]*r["margin"]-r["transport"]-r["balance_defect"]) for r in data)
    # Samples, not rigorous interval sign certification.
    rising_eta_during_decay=sum(a["F"]<0 and b["F"]<0 and b["eta"]>a["eta"] for a,b in zip(g,g[1:]))
    local_transport_only=sum(r["F"]>0 and r["margin"]<=0 for r in data if r["region"]>0)
    info=dict(label=label,N=N,nu=nu,samples=len(g),max_tailQ=max(r["tailQ"] for r in g),
        max_eta=brief(max(g,key=lambda r:r["eta"])),crossings=crossing,
        initial=brief(g[0]),final=brief(g[-1]),rising_eta_during_decay_intervals=rising_eta_during_decay,
        local_positive_F_nonpositive_intrinsic_samples=local_transport_only,partition_max_errors=partition,
        max_capacity_identity_error=max_identity,max_margin_balance_error=margin_defect)
    results.append(info);write(label+"-global.csv",g);write(label+"-regions.csv",data)
    print("GEOMETRY_CAPACITY",json.dumps(info),flush=True)

# Exact finite arithmetic. General efficiency and threshold pairs in [1/5,4/5].
domain=list(itertools.product(range(1,5),repeat=4))
def vals(a,b,c,d):return F(a,5),F(b,5),F(c,5),F(d,5)
def q(fn):return lambda *x:fn(*vals(*x))
queries=[
 ("positive_growth_below_critical_efficiency",q(lambda e0,e1,k0,k1:e0-k0>0 and e0<=k0),"UNSAT"),
 ("turnover_despite_improving_efficiency",q(lambda e0,e1,k0,k1:e0>k0 and e1<k1 and e1>e0),"SAT"),
 ("turnover_with_falling_efficiency",q(lambda e0,e1,k0,k1:e0>k0 and e1<k1 and e1<e0),"SAT"),
 ("turnover_with_unchanged_efficiency",q(lambda e0,e1,k0,k1:e0>k0 and e1<k1 and e1==e0),"SAT"),
 ("turnover_with_margin_nondecreasing",q(lambda e0,e1,k0,k1:e0>k0 and e1<k1 and e1-e0>=k1-k0),"UNSAT"),
 ("improving_efficiency_guarantees_margin_growth",q(lambda e0,e1,k0,k1:e1>e0 and e1-k1<e0-k0),"SAT"),
 ("fixed_energy_compression_changes_efficiency",lambda a,b,c,d:F(2*(a+4*(b-1))**9,6*(a+4*(b-1))**9)!=F(1,3),"UNSAT"),
 ("fixed_efficiency_with_unbounded_tested_normalized_growth",lambda a,b,c,d:2*(a+4*(b-1))-1>16,"SAT")]
# Analytic scaling countercontrol: take any smooth divergence-free R3 datum with P>0
# (e.g. Gaussian polynomial in FIXED-ENERGY-COMPRESSION01), rescale amplitude so P=2D,
# then u_lambda=lambda^(3/2)u(lambda x), lambda=m^2.
# E invariant; Z=m^4 Z0; D=m^8 D0; P and C=m^9 times initial.
# eta invariant; critical decreases as 1/m; F/Z^2=(D0/Z0^2)(2m-1).
# This rejects fixed-efficiency-only initial bounds, not a dynamic NS regularity criterion.
for m in range(1,129):
    assert F(2*m**9,m**8)==2*m
    assert F(2*m**9-m**8,m**8)==2*m-1
    assert F(2*m**9,6*m**9)==F(1,3)
native=[]
for name,pred,expected in queries:
    allowed=[i for i,x in enumerate(domain) if pred(*x)]
    assert ("SAT" if allowed else "UNSAT")==expected
    clauses=[" ".join(str(-(j+1) if i>>j&1 else j+1) for j in range(8))+" 0" for i in range(256) if i not in allowed]
    cnf=out/(name+".cnf");cert=out/(name+".cert")
    cnf.write_text(f"p cnf 8 {len(clauses)}\n"+"\n".join(clauses)+"\n")
    raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(cnf),str(cert),"--seconds","20","--audit-seconds","20"],text=True)
    (out/(name+".json")).write_text(raw);result=json.loads(raw)
    assert result["status"]==expected and cert.is_file()
    native.append(dict(name=name,status=expected,witness=domain[allowed[0]] if allowed else None,
      allowed=len(allowed),cnf_sha256=hashlib.sha256(cnf.read_bytes()).hexdigest(),
      cert_sha256=hashlib.sha256(cert.read_bytes()).hexdigest()))
    print("NATIVE",json.dumps(native[-1]),flush=True)
(out/"summary.json").write_text(json.dumps(dict(scope="sampled periodic Galerkin data; moving masks; finite scalar controls, not continuum proof; global UNKNOWN",runs=results,native=native),indent=2))
print("GEOMETRY_CAPACITY31_VERIFIED",len(native),flush=True)
