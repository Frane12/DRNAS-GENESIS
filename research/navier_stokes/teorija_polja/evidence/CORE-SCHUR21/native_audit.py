"""Native affine audit of the conditional mode-dependent cross-work relaxation.
No physical validation or universal regularity claim.
"""
from pathlib import Path
from fractions import Fraction as F
import json
from integration.controller import Controller
from integration.runtime import Budget

def row(a,sense="<="):
    return {"a":a,"sense":sense,"b":0}

# a_i=||h_i||², g_i=||g_i||², m_i=2|<h_i,g_i>|,
# weights 2 and 5, b=ν R_z, w=remaining upper bound.
# Cauchy/Young premises follow independently by square completion.
pos=[row({k:-1}) for k in ("a1","a2","g1","g2","m1","m2","b")]
cross1=row({"m1":2,"a1":-4,"g1":-1})
cross2=row({"m2":5,"a2":-25,"g2":-1})
reserve=row({"g1":5,"g2":2,"b":-10})
net=row({"w":1,"m1":-1,"m2":-1,"a1":2,"a2":5,"b":1})
bound=row({"w":1})
diag=row({"e":10,"g1":-5,"g2":-2},"=")
scalar=row({"s":2,"g1":-1,"g2":-1},"=")
tests=[
 ("mode_weighted_absorption",pos+[cross1,cross2,reserve,net],bound,"IMPLICATION_PROVED"),
 ("missing_second_cross_control",pos+[cross1,reserve,net],bound,"IMPLICATION_REFUTED"),
 ("missing_reservoir_credit_control",pos+[cross1,cross2,net],bound,"IMPLICATION_REFUTED"),
 ("diagonal_no_worse_than_minimum_weight",pos+[diag,scalar],row({"e":1,"s":-1}),"IMPLICATION_PROVED"),
 ("negative_diagonal_not_absorbed",[row({"a":-1}),row({"b":1},"="),row({"w":1,"a":-1,"b":1})],bound,"IMPLICATION_REFUTED"),
]
# Exact arithmetic regressions of the elementary scalar completion.
count=0
for A in (F(2),F(5),F(7,3)):
    for h in range(-10,11):
        for g in range(-10,11):
            assert -A*h*h-2*h*g == g*g/A-A*(h+g/A)**2
            assert -A*h*h-2*h*g <= g*g/A
            count+=1
print("SCHUR21_RATIONAL_CHECKS",count,flush=True)
results={}
for name,premises,conclusion,expected in tests:
    receipt=Controller(Path("schur21_state")/name).run({"kind":"ns_lemma","premises":premises,"conclusion":conclusion},Budget(600))
    result=receipt.get("ns_lemma",{})
    results[name]={"expected":expected,"actual":result.get("outcome"),"receipt":receipt}
    Path("schur21_native_results.json").write_text(json.dumps(results,indent=2))
    print("SCHUR21_NATIVE",name,result.get("outcome"),flush=True)
    assert result.get("outcome")==expected,receipt
    assert not receipt.get("physical_validation"),receipt
