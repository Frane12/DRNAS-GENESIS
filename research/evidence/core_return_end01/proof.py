"""Reproduce the upper lattice sum and check the native rational bookkeeping."""
from collections import Counter
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import subprocess
import sys

def row(coefs,sense="<="):
    return {"a":coefs,"sense":sense,"b":0}

def audit(rows,goal,certificate):
    denial=row({k:str(-F(a)) for k,a in goal['a'].items()})
    denial['b']=-1
    full=rows+[denial]
    if certificate["status"]=="AFFINE_INCONSISTENT":
        weights=list(map(F,certificate["weights"]))
        assert len(full)==len(weights)
        assert all(w>=0 for r,w in zip(full,weights) if r["sense"]=="<=")
        variables=set().union(*(r["a"] for r in full))
        assert all(sum(w*F(r["a"].get(k,0)) for r,w in zip(full,weights))==0 for k in variables)
        assert sum(w*r["b"] for r,w in zip(full,weights))<0
    else:
        assert certificate["status"]=="AFFINE_FEASIBLE_MODEL"
        pt=certificate["point"]
        for r in full:
            lhs=sum(F(a)*F(pt[k]) for k,a in r["a"].items())
            assert (lhs==r["b"]) if r["sense"]=="=" else (lhs<=r["b"])

def lattice():
    n=32
    den=10**9
    counts=Counter(x*x+y*y+z*z for x in range(-n,n+1) for y in range(-n,n+1) for z in range(-n,n+1))
    del counts[0]
    upper=F(sum((den*m+r*r-1)//(r*r) for r,m in counts.items()),den)
    tail=F(24,n)+F(2,3*n**3)
    assert upper+tail<17
    return {"cube_upper":str(upper),"tail_upper":str(tail),"sum_upper":str(upper+tail)}

def scalar():
    # Rational points on the phase circle; the continuous smooth example
    # and its infinitely many recurrent phase intervals are proved in the note.
    for j in range(-48,49):
        t=F(j,16)
        sine=2*t/(1+t*t); cosine=(1-t*t)/(1+t*t)
        coef=(1+sine/2-2*cosine)/2
        assert sine**2+cosine**2==1 and F(-3,4)<=coef<=F(7,4)
        if cosine<=F(-1,2):
            assert coef>=F(3,4)
    return "97 exact rational phase checks; infinite-time-index conclusion derived analytically"

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("core",type=Path);parser.add_argument("out",type=Path)
    args=parser.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    # All constants with units have already been absorbed into normalized variables.
    absrows=[row({"W":1,"d":-1}),row({"M":-1})]
    drop=[row({"E1":1,"E0":-1,"b":1},"="),row({"E1":-1}),row({"duration":1,"b":-1})]
    finite=[row({"J":1,"ZQ":-1}),row({"ZQ":1,"paid":-1}),row({"paid":1,"reserve":-1})]
    phase=[row({"amp":2,"unit":-1,"sin":"-1/2","cos":2},"="),
           row({"cos":1,"unit":"1/2"}),row({"sin":-1,"unit":-1}),row({"unit":-1})]
    cases=[("return_phase_lower_bound",phase,row({"unit":"3/4","amp":-1}),True),("no_return_if_absorbed",absrows,row({"W":1,"d":-1,"M":-1}),True),
           ("duration_paid_by_energy",drop,row({"duration":1,"E0":-1}),True),
           ("drop_occupation_hypothesis",drop[:2],row({"duration":1,"E0":-1}),False),
           ("fixed_cutoff_total_cost",finite,row({"J":1,"reserve":-1}),True),
           ("remove_cutoff_bound",finite[:1]+finite[2:],row({"J":1,"reserve":-1}),False)]
    summary={"lattice":lattice(),"scalar":scalar(),"core":{}}
    for name,premises,goal,valid in cases:
        out=args.out/name
        out.mkdir(exist_ok=True)
        proposal={"schema_version":"1.0","action":"execute","user_message":"Provjeri bilancu kraja ponovnih pobuda.",
                  "summary":name,"assumptions":["Prostorne procjene i invarijantnost izvode se zasebno."],
                  "task":{"kind":"ns_lemma","premises":premises,"conclusion":goal}}
        spec=out/"input.json";spec.write_text(json.dumps(proposal,indent=2))
        r=subprocess.run([sys.executable,str(args.core/"drnas.py"),"--file",str(spec),
                          "--out",str(out/"state"),"--seconds","90"],text=True,capture_output=True,check=True,timeout=140)
        node=json.loads(r.stdout)["ns_lemma"]
        expected="IMPLICATION_PROVED" if valid else "IMPLICATION_REFUTED"
        assert node["outcome"]==expected
        cert=node["checked_claim"]["certificate"]
        audit(premises,goal,cert)
        (out/"certificate.json").write_text(json.dumps(cert,indent=2)+"\n")
        summary["core"][name]={"outcome":expected,"iterations":node["iterations"]}
        print(name,summary["core"][name],flush=True)
    (args.out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
if __name__=="__main__":
    main()
