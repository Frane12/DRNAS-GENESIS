"""Run DRNAS Core's native ns_lemma solver and independently verify each exact certificate."""
import argparse
import json
import subprocess
import sys
from fractions import Fraction as F
from pathlib import Path

def row(a,sense="<="):
    return {"a":a,"sense":sense,"b":0}

def audit(rows, goal, certificate):
    full=rows+[{"a":{k:str(-F(v)) for k,v in goal["a"].items()},"sense":"<=","b":-1}]
    if certificate["status"]=="AFFINE_INCONSISTENT":
        weights=list(map(F,certificate["weights"]))
        assert len(weights)==len(full)
        assert all(w>=0 for r,w in zip(full,weights) if r["sense"]=="<=")
        names=set().union(*(r["a"] for r in full))
        assert all(sum(w*F(r["a"].get(k,0)) for r,w in zip(full,weights))==0 for k in names)
        assert sum(w*r["b"] for r,w in zip(full,weights))<0
    elif certificate["status"]=="AFFINE_FEASIBLE_MODEL":
        pt=certificate["point"]
        for r in full:
            lhs=sum(F(v)*F(pt[k]) for k,v in r["a"].items())
            assert (lhs==r["b"]) if r["sense"]=="=" else (lhs<=r["b"])
    else:
        raise ValueError(certificate["status"])

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("core",type=Path)
p.add_argument("output",type=Path)
a=p.parse_args()
a.output.mkdir(exist_ok=True,parents=True)
blocks=[]
for i in range(2):
    # All rows are dimensionless after scaling D by lambda and J by its reciprocal.
    blocks.extend([row({f"phi{i+1}":1,f"phi{i}":-1,f"low{i}":-1,f"I{i}":-1}),
        row({f"I{i}":2,f"D{i}":-1,f"J{i}":-1}),
        row({f"D{i}":1,f"b{i}":-2,f"b{i+1}":2})])
    blocks.extend(row({f"{name}{i}":-1}) for name in ("low","D","J","I"))
blocks.extend(row({f"b{i}":-1}) for i in range(3))
budget=dict(phi2=2,phi0=-2,low0=-2,low1=-2,b0=-2,b2=2)
# In the continuous Cauchy identity I vanishes for D=0. The independent
# scalar example in README tests the actual continuous obstruction as well.
modal=[row({"W":1,"V":-432},"="),
       row({"vis":1,"V":"-49329/625"},"="),
       row({"low":1},"="),row({"R":1,"W":-1,"vis":1,"low":1},"="),
       row({"V":-1})]
cases=[("two_blocks",blocks,row(dict(budget,J0=-1,J1=-1)),"IMPLICATION_PROVED"),
       ("omit_tail_cost",blocks,row(budget),"IMPLICATION_REFUTED"),
       ("positive_modal_surplus",modal,row({"V":350,"R":-1}),"IMPLICATION_PROVED"),
       ("universal_modal_absorption",modal,row({"R":1}),"IMPLICATION_REFUTED")]
summary={}
for name,rows,goal,expected in cases:
    folder=a.output/name
    folder.mkdir(exist_ok=True)
    spec={"schema_version":"1.0","action":"execute","user_message":"Provjeri geometrijsku ogradu rasta enstrofije.",
          "summary":name,"assumptions":["Homogene bilance; analitičke premise, normalizacija i opseg dani su u bilješci."],
          "task":{"kind":"ns_lemma","premises":rows,"conclusion":goal}}
    inputfile=folder/"proposal.json"
    inputfile.write_text(json.dumps(spec,indent=2))
    result=subprocess.run([sys.executable,str(a.core/"drnas.py"),"--file",str(inputfile),
                   "--out",str(folder/"state"),"--seconds","110"],capture_output=True,text=True,check=True,timeout=140)
    (folder/"result.json").write_text(result.stdout)
    node=json.loads(result.stdout)["ns_lemma"]
    assert node["outcome"]==expected,node
    audit(rows,goal,node["checked_claim"]["certificate"])
    summary[name]={"outcome":node["outcome"],"iterations":node["iterations"],"rational_certificate":"pass"}
    print(name,summary[name],flush=True)
(a.output/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
