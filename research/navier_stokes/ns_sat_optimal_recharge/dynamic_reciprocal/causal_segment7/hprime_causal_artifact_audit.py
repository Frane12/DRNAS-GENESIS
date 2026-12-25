"""Read-only numerical audit of existing native trajectory trace artifacts, with sampled signed quadrature.
No new fluid integration. Missing Hprime is unavailable, not inferred from secants.
"""
from pathlib import Path
import math,json,sys
def finite(v): return isinstance(v,(int,float)) and math.isfinite(v)
def edges(rows,key):
    s=[(r["t"],r[key]) for r in rows if finite(r.get(key)) and r[key]!=0]
    return [[t,u,v,w] for (t,v),(u,w) in zip(s,s[1:]) if v*w<0]
def trap(rows,fn):
    terms=[]
    for a,b in zip(rows,rows[1:]):
        x,y=fn(a),fn(b)
        if not (finite(x) and finite(y)): return None
        terms.append((b["t"]-a["t"])*(x+y)/2)
    return math.fsum(terms)
def add(a,b):
    if finite(a) and finite(b): return a+b
def neg(a):
    if finite(a): return -a
def report(rows,path):
    out={"lane":path.parent.name,"samples":len(rows),"start":rows[0]["t"],"end":rows[-1]["t"],
      "end_N":rows[-1].get("n"),"terminal":{k:rows[-1].get(k) for k in ("axisNet","crit_rate","Hprime","H","Scrit","rho","b","tail")}}
    summ=path.parent/"summary.json"
    if summ.exists():
        out["stop"]=json.loads(summ.read_text()).get("reason")
    out["sign_crossings"]={k:edges(rows,k) for k in ("axisNet","crit_rate","Hprime","H","crit_pressure","grad_rate")}
    out["available_counts"]={k:sum(finite(r.get(k)) for r in rows) for k in ("axisNet","crit_rate","Hprime","H")}
    out["Hprime_endpoints"]=[[r["t"],r["Hprime"]] for r in rows if finite(r.get("Hprime"))]
    def source(r):return r.get("axisWeightedNet")
    def visc(r):return r.get("axisWeightedVisc")
    def excess(r):
        if all(finite(r.get(k)) for k in ("crit_rate","axisWeightedNet","axisWeightedVisc")):
            return r["crit_rate"]-r["axisWeightedNet"]-r["axisWeightedVisc"]
    def radial(r):return 3*r["b"]*r["Scrit"]
    def weight(r):return r["rho"]**-3
    # Delayed intervals are maximal sample runs jointly satisfying Xi<0,Sprime>0.
    # No interpolation across sign brackets, no missing intervals assumed negative.
    blocks=[]; begin=None
    for i,r in enumerate(rows):
        good=finite(r.get("axisNet")) and r["axisNet"]<0 and finite(r.get("crit_rate")) and r["crit_rate"]>0
        if good and begin is None:begin=i
        if (not good or i==len(rows)-1) and begin is not None:
            end=i if good else i-1
            q=rows[begin:end+1];begin=None
            blocks.append({"t0":q[0]["t"],"t1":q[-1]["t"],"sample_span":q[-1]["t"]-q[0]["t"],
                "right_censored":end==len(rows)-1,"n":len(q),"deltaS":q[-1]["Scrit"]-q[0]["Scrit"],
                "int_Sprime":trap(q,lambda r:r.get("crit_rate")),
                "int_weighted_Xi":trap(q,source),"int_weighted_visc":trap(q,visc),
                "int_weight_and_radial_joint":trap(q,excess),"int_radial":trap(q,radial),
                "int_pressure":trap(q,lambda r:r.get("crit_pressure")),
                "int_critical_viscosity":trap(q,lambda r:r.get("crit_visc")),
                "int_angular":trap(q,lambda r:r.get("crit_ang")),
                "weight_ratio":weight(q[-1])/weight(q[0]),"rho_ratio":q[-1]["rho"]/q[0]["rho"]})
    out["delayed_blocks"]=blocks
    # Full horizon signed physical terms. The radial, angular, pressure and viscosity
    # sums are a distinct equivalent decomposition; never added to weighted Xi ledger.
    out["whole_horizon"]={"deltaS":rows[-1]["Scrit"]-rows[0]["Scrit"],
      "int_Sprime":trap(rows,lambda r:r.get("crit_rate")),"int_radial":trap(rows,radial),
      "int_pressure":trap(rows,lambda r:r.get("crit_pressure")),
      "int_visc":trap(rows,lambda r:r.get("crit_visc")),"int_angular":trap(rows,lambda r:r.get("crit_ang")),
      "int_weighted_Xi":trap(rows,source),"int_weighted_visc":trap(rows,visc),
      "int_weight_and_radial_joint":trap(rows,excess),"weight_ratio":weight(rows[-1])/weight(rows[0])}
    return out
root=Path(sys.argv[1]);out=[]
for p in sorted(root.rglob("trace.jsonl")):
    rows=[json.loads(line) for line in p.read_text().splitlines() if line.strip()]
    if not rows:continue
    assert all(a["t"]<b["t"]+1e-12 for a,b in zip(rows,rows[1:])),p
    row=report(rows,p);out.append(row)
    print("AUDIT",json.dumps(row,allow_nan=False),flush=True)
Path("hprime_artifact_audit.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print("AUDIT_COUNT",len(out),flush=True)
assert out,"No trace artifacts found"
