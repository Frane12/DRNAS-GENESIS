"""Native exact finite-shell implications. No continuum/PDE certification."""
from pathlib import Path
import json
from integration.controller import Controller
from integration.runtime import Budget

def row(a,sense="<="):
    return {"a":a,"sense":sense,"b":0}

# e_j=nu * integral of shell energy; D=available dissipated energy.
# Shell j begins at 2**j / 2. Units after frequency weighting are energy.
names=["e0","e1","e2","e3"]
base=[row({e:-1}) for e in names]+[row(dict(zip(names,[1,4,16,64]))|{"D":-2})]
weighted=dict(zip(names,[1,5,21,85]))
tests=[
 ("dyadic_occupation_budget",base,row({k:3*v for k,v in weighted.items()}|{"D":-8}),"IMPLICATION_PROVED"),
 ("too_small_overlap_constant",base,row(weighted|{"D":-2}),"IMPLICATION_REFUTED"),
 ("active_reservoir_lifetime",[row({"w":31,"D":-32}),row({"h":1,"w":-1}),row({"h":-1})],row({"h":31,"D":-32}),"IMPLICATION_PROVED"),
 ("missing_reservoir_floor",[row({"w":31,"D":-32}),row({"w":-1}),row({"h":-1})],row({"h":31,"D":-32}),"IMPLICATION_REFUTED"),
 ("positive_variation_with_returns",[row({"q1":1,"q0":-1,"p":-1,"n":1},"="),row({"q1":1,"one":-1}),row({"q0":-1})],row({"p":1,"n":-1,"one":-1}),"IMPLICATION_PROVED"),
 ("no_return_budget_control",[row({"q1":1,"q0":-1,"p":-1,"n":1},"="),row({"q1":1,"one":-1}),row({"q0":-1}),row({"n":-1})],row({"p":1,"one":-1}),"IMPLICATION_REFUTED"),
]
results={}
for name,premises,conclusion,expected in tests:
    task={"kind":"ns_lemma","premises":premises,"conclusion":conclusion}
    receipt=Controller(Path("lifetime19_state")/name).run(task,Budget(600))
    actual=receipt.get("ns_lemma",{}).get("outcome")
    results[name]={"expected":expected,"actual":actual,"receipt":receipt}
    Path("lifetime19_native.json").write_text(json.dumps(results,indent=2))
    print("LIFETIME19_NATIVE",name,actual,flush=True)
    assert actual==expected,receipt
    assert not receipt.get("verified_claims") and not receipt.get("physical_validation"),receipt
