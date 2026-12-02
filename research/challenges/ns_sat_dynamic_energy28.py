#!/usr/bin/env python3
"""Exact scalar energy-clock controls, not NS trajectory certificates."""
import argparse
import hashlib
import json
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def dump(path, obj):
    path.write_text(json.dumps(obj, indent=2, sort_keys=True) + "\n")

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def build(n, kind):
    require(n >= 1 and kind in ("summable", "nonsummable", "scalar"), "invalid panel")
    rows = []
    for j in range(n):
        k = Q(2)**j
        if kind == "summable":
            de = Q(2)**(-2*j)
        elif kind == "nonsummable":
            de = Q(2)**(-j)
        else:
            # r=sqrt(1-t), Z=1/r, E=4r, nu=1, Z*=1.
            # K=1/(4r(1+r)); use left-endpoint lower bound.
            r = Q(2)**(-j)
            k = 1/(4*r*(1+r))
            de = 2*r
        rows.append({"j":j,"K":str(k),"delta_E":str(de),"weighted":str(k*de)})
    return {"kind":kind,"n":n,"rows":rows,"energy":str(sum(Q(x["delta_E"]) for x in rows)),
            "weighted":str(sum(Q(x["weighted"]) for x in rows))}

def replay(record):
    kind, n = record["kind"], record["n"]
    require(type(n) is int and n >= 1 and len(record["rows"]) == n,"wrong count")
    e = w = Q(0)
    for j,row in enumerate(record["rows"]):
        p = 2**j
        if kind == "summable": k,de=Q(p),Q(1,p*p)
        elif kind == "nonsummable": k,de=Q(p),Q(1,p)
        elif kind == "scalar": k,de=Q(p*p,4*(p+1)),Q(2,p)
        else: raise ValueError("foreign scope")
        require(row=={"j":j,"K":str(k),"delta_E":str(de),"weighted":str(k*de)},"row drift")
        e+=de; w+=k*de
    require(Q(record["energy"])==e and Q(record["weighted"])==w,"sum drift")
    if kind == "summable":
        require(e==Q(4,3)*(1-Q(1,4)**n) and w==2*(1-Q(1,2)**n),"series identity")
    elif kind == "nonsummable":
        require(e==2*(1-Q(1,2)**n) and w==n,"series identity")
    else:
        require(e==4*(1-Q(1,2)**n) and w>=Q(n,4),"scalar lower bound")
    return e,w

def cnf(n,pool):
    clauses=[list(range(1,n+1))]
    clauses += [[-i,-j] for i in range(1,n+1) for j in range(i+1,n+1)]
    clauses += [[-i] for i in range(1,n+1) if i not in pool]
    return "p cnf %d %d\n"%(n,len(clauses))+"".join(" ".join(map(str,c))+" 0\n" for c in clauses)

def native(out, name, rows, predicate, expected):
    pool={i+1 for i,row in enumerate(rows) if predicate(row)}
    require(("SAT" if pool else "UNSAT")==expected,"unexpected arithmetic catalog")
    src=out/(name+".cnf"); cert=out/(name+".cert")
    src.write_text(cnf(len(rows),pool))
    def call(args):
        p=subprocess.run([sys.executable,*map(str,args)],capture_output=True,text=True,timeout=60)
        require(p.returncode==0,"native failure: "+p.stdout[-500:]+" "+p.stderr[-500:])
        return json.loads(p.stdout)
    run=call([ROOT/"runtime/core/run.py",src,cert,"--seconds","15","--audit-seconds","15"])
    require(run["status"]==expected,"solver result drift")
    audit=call([ROOT/"runtime/core/verify.py",src,cert,"10" if pool else "20","--seconds","15"])
    require(audit["status"]==expected,"independent certificate replay failed")
    require(src.read_text()==cnf(len(rows),pool),"CNF drift")
    if pool:
        selected=[int(v) for v in cert.read_text().split()[1:] if int(v)>0]
        require(len(selected)==1 and selected[0] in pool,"wrong finite witness")
    dump(out/(name+".audit.json"),audit)
    return {"query":name,"status":expected,"pool_size":len(pool),
            "cnf_sha256":sha(src),"certificate_sha256":sha(cert),"audit_sha256":sha(out/(name+".audit.json"))}

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True)
    p.add_argument("--arithmetic-only",action="store_true");a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=False)
    rows=[build(n,k) for k in ("summable","nonsummable","scalar") for n in (1,4,8,16,32,64)]
    path=a.out/"catalog.json";dump(path,rows);rows=json.loads(path.read_text())
    for row in rows: replay(row)
    rejected=0
    import copy
    for change in ("K","delta_E","weighted","energy","n","kind"):
        bad=copy.deepcopy(rows[2])
        if change in ("K","delta_E","weighted"): bad["rows"][0][change]="999"
        elif change=="energy": bad["energy"]="999"
        elif change=="n": bad["n"]+=1
        else: bad["kind"]="foreign"
        try: replay(bad)
        except (ValueError,KeyError,TypeError): rejected+=1
        else: raise ValueError("tamper accepted")
    tests=[]
    if not a.arithmetic_only:
        for name,predicate,want in (
            ("summable_exceeds_2",lambda r:r["kind"]=="summable" and Q(r["weighted"])>=2,"UNSAT"),
            ("nonsummable_exceeds_8",lambda r:r["kind"]=="nonsummable" and Q(r["weighted"])>8,"SAT"),
            ("scalar_lower_exceeds_8",lambda r:r["kind"]=="scalar" and Q(r["weighted"])>8,"SAT"),
            ("finite_energy_violation",lambda r:Q(r["energy"])>=4,"UNSAT"),
            ("scalar_lower_bound_violation",lambda r:r["kind"]=="scalar" and Q(r["weighted"])<Q(r["n"],4),"UNSAT"),
        ): tests.append(native(a.out,name,rows,predicate,want))
    result={"scope":"SCALAR_ENERGY_MEASURE_MODELS_ONLY","catalog":len(rows),"tamper_rejected":rejected,
            "native_queries":tests,"catalog_sha256":sha(path),"trajectory_bound":"UNKNOWN",
            "registered_nhc_certificate":False,"universal_regularity":"UNKNOWN",
            "open_obligation":"Bound the dynamic strain-tail coefficient in the actual NS energy measure"}
    dump(a.out/"summary.json",result);print("NS_DYNAMIC_ENERGY28_SUMMARY",json.dumps(result),flush=True)

if __name__=="__main__": main()
