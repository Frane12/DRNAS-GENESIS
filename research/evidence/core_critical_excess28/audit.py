"""Critical excess/time-gate audit. Scalar controls are NOT NS trajectories."""
import csv, io, itertools, json, math, hashlib, subprocess, sys, zipfile
from pathlib import Path
from fractions import Fraction as F
out=Path("critical-excess-output");out.mkdir(exist_ok=True)
archive=Path(sys.argv[1])
expected_hash="bd8924ae6dd12a0047c49136c551e137847aae770699b962aa1ff6824cdd236f"
with archive.open("rb") as f:
    digest=hashlib.file_digest(f,"sha256").hexdigest()
assert digest==expected_hash, (digest, expected_hash)
with zipfile.ZipFile(archive) as z:
    names=z.namelist()
    def read(name):
        matches=[n for n in names if n.endswith("/mechanism256-output/"+name) or n=="mechanism256-output/"+name]
        assert len(matches)==1,matches
        return z.read(matches[0]).decode()
    rows=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(io.StringIO(read("trace.csv")))]
    src=json.loads(read("summary.json"))
assert src["N"]==256 and src["nu"]==.08 and len(rows)==851
nu=src["nu"]
assert all(b["t"]>a["t"] for a,b in zip(rows,rows[1:]))
assert all(r["Z"]>0 and r["Q"]>0 for r in rows)
for r in rows:
    R=r["P"]/(nu*r["Q"])
    r.update(R=R,H=max(r["F"],0)/r["Z"]**2,
             J=r["Z"]*(R-1)/R**4 if R>1 else 0,
             near_excess=r["Z"]*max(R-1,0) if 1<R<=2 else 0)
def integrate(key):
    return sum((b["t"]-a["t"])*(a[key]+b[key])/2 for a,b in zip(rows,rows[1:]))
for r in rows:r.update(HZ=r["H"]*r["Z"],JZ=r["J"]*r["Z"])
def peak(key):
    r=max(rows,key=lambda x:x[key]);return {"value":r[key],"t":r["t"]}
windows=[]
start=None
for i,r in enumerate(rows):
    if r["F"]>0 and start is None:start=i
    if start is not None and (r["F"]<=0 or i==len(rows)-1):
        block=rows[start:i+1]
        windows.append(dict(t0=block[0]["t"],t1=block[-1]["t"],max_H=max(v["H"] for v in block),
            clock=sum((b["t"]-a["t"])*(a["Z"]+b["Z"])/2 for a,b in zip(block,block[1:]))))
        start=None
summary=dict(scope="archived periodic reference, finite sampled/quadrature diagnostics; scalar controls not NS solutions; global UNKNOWN",
    source_run=47890474837,source_artifact=16103629912,source_sha256=digest,
    N=src["N"],nu=nu,samples=len(rows),first_peak=src["first_peak"],
    max_H=peak("H"),max_R=peak("R"),max_J=peak("J"),max_near_excess=peak("near_excess"),
    positive_windows=windows,clock_integral=integrate("Z"),clock_from_energy=(rows[0]["E"]-rows[-1]["E"])/(2*nu),
    positive_log_growth_quadrature=integrate("HZ"),candidate_integral_quadrature=integrate("JZ"),
    max_balance_defect=max(abs(r["F"]-r["P"]+nu*r["Q"]) for r in rows),
    crossing_diagnostic=src.get("diagnostics"))
with (out/"trace-derived.csv").open("w") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print("REFERENCE",json.dumps(summary),flush=True)

# Exact scalar controls for alpha=1-1/k, nu=1, t=1-m^{-(k+1)}.
# Z=(1-t)^(-k/(k+1)), Q=Z^3, F=Z', P=Q+F.
# R-1=p*m^{-(k-1)}, H=p*m, int_0^1 Z dt=k+1.
# P<=2 Z^(3/4) Q^(3/4); choose E0=2(k+1)+2 so E>=2,
# and Q>=2 Z^2/E. Thus energy, interpolation and ratio convergence
# alone allow finite-time scalar blow-up; NOT an actual fluid trajectory.
def vals(m,k):
    p=F(k,k+1);Z=F(m**k);Q=Z**3;growth=p*m**(2*k+1)
    R=1+growth/Q;H=growth/Z**2
    return Z,Q,growth,R,H,p
domain=list(itertools.product(range(1,17),repeat=2))
for m,k in domain:
    Z,Q,g,R,H,p=vals(m,k)
    assert H==p*m and 1<R<2 and Z*(R-1)==H
    assert (Q+g)<=2*Z**3
    E=F(2)+2*F(k+1,m)
    assert Q>=2*Z**2/E
    assert F(k+1)*(1-F(1,m))<k+1
def g(m,k):return vals(m,k)
queries=[
 ("scalar_identity_failure",lambda m,k:g(m,k)[4]!=g(m,k)[5]*m,"UNSAT"),
 ("bounded_ratio_outside_range",lambda m,k:not 1<g(m,k)[3]<2,"UNSAT"),
 ("near_one_yet_large_excess",lambda m,k:k>=2 and g(m,k)[3]-1<F(1,8) and g(m,k)[4]>4,"SAT"),
 ("late_scalar_excess_below_four",lambda m,k:m==16 and g(m,k)[4]<=4,"UNSAT"),
 ("ratio_falls_but_excess_rises",lambda m,k:m>1 and k>=2 and g(m,k)[3]<g(m-1,k)[3] and g(m,k)[4]>g(m-1,k)[4],"SAT"),
 ("near_branch_bound_fails",lambda m,k:g(m,k)[0]*(g(m,k)[3]-1)<=1 and g(m,k)[0]*(g(m,k)[3]-1)/g(m,k)[3]**4>1,"UNSAT"),
 ("large_ratio_branch_bound_fails",lambda m,k:k**3>=m**3 and F(m**3*(k-1),k**4)>1,"UNSAT"),
 ("scalar_interpolation_bound_fails",lambda m,k:g(m,k)[4]>16*g(m,k)[0]*(g(m,k)[3]-1)/g(m,k)[3]**4,"UNSAT"),
]
native=[]
for name,pred,expected in queries:
    allowed=[i for i,(m,k) in enumerate(domain) if pred(m,k)]
    assert ("SAT" if allowed else "UNSAT")==expected
    clauses=[" ".join(str(-(j+1) if i>>j&1 else j+1) for j in range(8))+" 0" for i in range(256) if i not in allowed]
    cnf=out/(name+".cnf");cert=out/(name+".cert")
    cnf.write_text(f"p cnf 8 {len(clauses)}\n"+"\n".join(clauses)+"\n")
    raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(cnf),str(cert),"--seconds","20","--audit-seconds","20"],text=True)
    (out/(name+".json")).write_text(raw);result=json.loads(raw)
    assert result["status"]==expected and cert.is_file(),result
    native.append(dict(name=name,status=expected,witness=domain[allowed[0]] if allowed else None,
      allowed=len(allowed),cnf_sha256=hashlib.sha256(cnf.read_bytes()).hexdigest(),
      cert_sha256=hashlib.sha256(cert.read_bytes()).hexdigest()))
    print("NATIVE",json.dumps(native[-1]),flush=True)
summary["native"]=native
(out/"summary.json").write_text(json.dumps(summary,indent=2))
print("CRITICAL_EXCESS28_VERIFIED",len(native),flush=True)
