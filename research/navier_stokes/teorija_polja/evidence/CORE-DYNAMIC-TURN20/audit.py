"""Native Core finite homogeneous consequences of dynamic turn bounds."""
from pathlib import Path
import json
from integration.controller import Controller
from integration.runtime import Budget

def row(a,sense="<="):
    return {"a":a,"sense":sense,"b":0}

# m0,m1 are signed net rates; l,u are integrated slope bounds in rate units.
# p is a positive reserve (strictness is a separate premise).
lower=row({"m0":1,"m1":-1,"u":-1})
upper=row({"m1":1,"m0":-1,"l":1})
tests=[
 ("turn_by_upper_time",[upper,row({"m0":1,"l":-1})],row({"m1":1}),"IMPLICATION_PROVED"),
 ("no_turn_before_lower_time",[lower,row({"u":1,"p":1,"m0":-1}),row({"p":-1})],row({"p":1,"m1":-1}),"IMPLICATION_PROVED"),
 ("missing_decline_control",[row({"m0":-1}),row({"m0":1,"l":-1})],row({"m1":1}),"IMPLICATION_REFUTED"),
 # s= contribution of changing gamma, c= contribution of changing capacity,
 # d= change of dissipation, w= total change of net rate.
 ("dynamic_coefficient_contribution",[row({"w":1,"s":-1,"c":-1,"d":1},"="),
  row({"s":1,"p":1}),row({"c":1,"d":-1}),row({"p":-1})],row({"w":1,"p":1}),"IMPLICATION_PROVED"),
 ("frozen_coefficient_control",[row({"w":1,"s":-1,"c":-1,"d":1},"="),
  row({"c":1,"d":-1})],row({"w":1}),"IMPLICATION_REFUTED"),
 # m=H-D, h=H, d=D, p=positive rate margin. No division in native check.
 ("dissipation_dominance",[row({"m":1,"h":-1,"d":1},"="),
  row({"h":1,"p":1,"d":-1}),row({"p":-1})],row({"m":1,"p":1}),"IMPLICATION_PROVED"),
]
results={}
for name,premises,conclusion,expected in tests:
    task={"kind":"ns_lemma","premises":premises,"conclusion":conclusion}
    receipt=Controller(Path("turn20_state")/name).run(task,Budget(600))
    actual=receipt.get("ns_lemma",{}).get("outcome")
    results[name]={"expected":expected,"actual":actual,"receipt":receipt}
    Path("turn20_native.json").write_text(json.dumps(results,indent=2))
    print("TURN20_NATIVE",name,actual,flush=True)
    assert actual==expected,receipt
    assert not receipt.get("verified_claims") and not receipt.get("physical_validation"),receipt
