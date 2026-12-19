"""Native Core conditional implications for NEAR17; not a PDE certificate."""
from pathlib import Path
import json
from fractions import Fraction as Q
from integration.controller import Controller
from integration.runtime import Budget

def row(a,sense="<="):
    return {"a":a,"sense":sense,"b":0}

# Rates are homogeneous; m is a nonnegative boundary margin.
balance=row({"v":1,"a":-1,"b":-1,"d":1},"=")
margin=row({"m":-1})
strict=row({"a":1,"b":1,"m":1,"d":-1})
target=row({"v":1,"m":1})
# Time-integrated quantities in the next panel are dimensionless.
memory=row({"q1":1,"q0":-1,"A":-1,"B":-1,"D":1},"=")
budget=row({"A":1,"B":1,"D":-1,"h":-1})
headroom=row({"q0":1,"h":1,"r":-1})
# E is donor supremum, f is finer tail. At q<=1/16, f<=E/16.
# M2=2K*f/nu², Mhalf=K*E/(2nu²), hence M2<=Mhalf/4.
tests=[
 ("signed_boundary_margin",[balance,margin,strict],target,"IMPLICATION_PROVED"),
 ("remote_omission_control",[balance,margin,row({"b":1,"m":1,"d":-1})],target,"IMPLICATION_REFUTED"),
 ("unsigned_capacity_margin",[balance,row({"a":1,"ca":-1}),row({"b":1,"cb":-1}),row({"ca":1,"cb":1,"m":1,"d":-1}),margin],target,"IMPLICATION_PROVED"),
 ("integrated_headroom",[memory,budget,headroom],row({"q1":1,"r":-1}),"IMPLICATION_PROVED"),
 ("missing_memory_cap_control",[memory,headroom,row({"D":-1})],row({"q1":1,"r":-1}),"IMPLICATION_REFUTED"),
 ("young_consequence",[balance,row({"b":1,"d":-1,"y":-1})],row({"v":1,"a":-1,"y":-1}),"IMPLICATION_PROVED"),
 ("two_octave_quarter",[row({"E":-1}),row({"f":-1}),row({"f":1,"F":-1}),row({"F":16,"E":-1})],row({"f":16,"E":-1}),"IMPLICATION_PROVED")
]
# Exact arithmetic audit of the Young slack: for x=sqrt(Var), p=||TN_b||/sqrt(B), h=nu*K²>0,
# p²/(12h) - (sqrt(2)*p*x - 6h*x²) = (p/sqrt(12h)-sqrt(6h)*x)².
# Avoid irrational arithmetic by choosing y=sqrt(2)*x, then p²/(12h)-p*y+3h*y²=(p-6h*y)²/(12h).
for h in (Q(1,100),Q(1,8),Q(3,2)):
    for p in (Q(0),Q(1,3),Q(5)):
        for y in (Q(0),Q(1,7),Q(2)):
            assert p*p/(12*h)-p*y+3*h*y*y==(p-6*h*y)**2/(12*h)
results={}
root=Path("dynamic_near18_state")
for name,premises,conclusion,expected in tests:
    task={"kind":"ns_lemma","premises":premises,"conclusion":conclusion}
    receipt=Controller(root/name).run(task,Budget(600))
    result=receipt.get("ns_lemma",{})
    results[name]={"expected":expected,"actual":result.get("outcome"),"receipt":receipt}
    Path("dynamic_near18_native.json").write_text(json.dumps(results,indent=2))
    print(name,result.get("outcome"),flush=True)
    assert result.get("outcome")==expected, receipt
    assert not receipt.get("verified_claims") and not receipt.get("physical_validation"),receipt
