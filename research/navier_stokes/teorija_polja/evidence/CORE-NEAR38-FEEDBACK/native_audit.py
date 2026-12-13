"""Native affine audit of NEAR38 signed feedback, not PDE admission."""
from pathlib import Path
from fractions import Fraction as F
import json
from integration.controller import Controller
from integration.runtime import Budget

def row(a,sense="<=" ,b=0):
    return {"a":a,"sense":sense,"b":b}
# All symbols stand for spatially integrated rates. G=Galerkin defect
# contribution, not the energy tensor. It vanishes for exact PDE.
split=row({"w":1,"A":-1,"P":-1,"R":-1,"V":-1,"G":-1},"=")
positive_A=row({"A":-1})
full_feedback=row({"A":1,"P":1,"R":1})
nonpositive_V=row({"V":1})
nonpositive_G=row({"G":1})
exact_PDE=row({"G":1},"=")
bound=row({"w":1})
partial_feedback=row({"A":9,"P":10,"R":10})
reserve=row({"A":1,"V":10,"G":10})
# Independent scalar time integration supplied as a premise, not
# inferred from sampled data. B is a certified cumulative upper budget.
window=[row({"m1":1,"m0":-1,"B":-1}),row({"m0":1,"s":1}),row({"B":1,"s":-1}),row({"s":-1})]
tests=[
 ("full_feedback_exact_PDE",[split,positive_A,full_feedback,nonpositive_V,exact_PDE],bound,"IMPLICATION_PROVED"),
 ("full_feedback_with_signed_defect",[split,positive_A,full_feedback,nonpositive_V,nonpositive_G],bound,"IMPLICATION_PROVED"),
 ("missing_viscous_derivative_sign",[split,positive_A,full_feedback,exact_PDE],bound,"IMPLICATION_REFUTED"),
 ("missing_Galerkin_defect_control",[split,positive_A,full_feedback,nonpositive_V],bound,"IMPLICATION_REFUTED"),
 ("partial_feedback_with_reserve",[split,positive_A,partial_feedback,reserve],bound,"IMPLICATION_PROVED"),
 ("partial_feedback_without_reserve",[split,positive_A,partial_feedback,exact_PDE,nonpositive_V],bound,"IMPLICATION_REFUTED"),
 ("window_barrier",window,row({"m1":1}),"IMPLICATION_PROVED"),
 ("window_missing_budget",window[:2]+window[3:],row({"m1":1}),"IMPLICATION_REFUTED"),
]
# Exact arithmetic consistency of the rounded NEAR38 display values.
# These are NOT interval enclosures of DNS or true PDE.
A,P,R,V,G=map(F,("7.755873","-1.655347","-2.498816","-.023819","-.002408"))
beta=-(P+R)/A
w=A+P+R+V+G
assert F(53,100)<beta<F(54,100) and w>0
print("NEAR38_DISPLAY_REPLAY",str(beta),str(w),flush=True)
results={"display_replay":{"beta":str(beta),"w":str(w),"scope":"rounded reported values only"},"tests":{},"scope":"conditional affine implications; no PDE or global regularity admission"}
for name,premises,conclusion,expected in tests:
    receipt=Controller(Path("near38_native_state")/name).run({"kind":"ns_lemma","premises":premises,"conclusion":conclusion},Budget(600))
    result=receipt.get("ns_lemma",{})
    results["tests"][name]={"expected":expected,"actual":result.get("outcome"),"receipt":receipt}
    Path("near38_native_results.json").write_text(json.dumps(results,indent=2))
    print("NEAR38_NATIVE",name,result.get("outcome"),flush=True)
    assert result.get("outcome")==expected,receipt
    assert not receipt.get("physical_validation"),receipt
