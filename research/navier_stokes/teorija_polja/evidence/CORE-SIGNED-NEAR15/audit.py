"""Exact scalar conditional window checks, not a PDE regularity certificate."""
from pathlib import Path
import json
from integration.controller import Controller
from integration.runtime import Budget

def row(a,sense="<="):
    return {"a":a,"sense":sense,"b":0}

# B = fixed upper reservoir energy. r,n = signed weighted remote/near work;
# d = nonnegative remaining viscous correction. z0,z1 are positive excess
# at endpoints of a full positive excursion window. All variables are energies.
base=[row({"B":-1}),row({"z0":-1}),row({"z1":-1}),row({"d":-1}),
      row({"z1":5,"z0":-2,"r":-5,"n":-5,"d":5}),
      row({"r":100,"B":-1}),row({"z0":6,"B":-1})]
near=row({"n":100,"B":-9})
bound=row({"z1":6,"B":-1})
partial=[row({"B":-1}),row({"z1":-1}),row({"d":-1}),
         row({"z1":1,"r":-1,"n":-1,"d":1}),row({"r":100,"B":-1}),near]
tests=[
    ("full_window_invariant",base+[near],bound,"IMPLICATION_PROVED"),
    ("missing_near_cap_control",base,bound,"IMPLICATION_REFUTED"),
    ("partial_window_from_zero",partial,bound,"IMPLICATION_PROVED"),
    ("two_octave_energy_ratio",[row({"B":-1}),row({"z1":-1}),bound,
      row({"f":16,"B":-1,"z1":-16})],row({"f":48,"B":-11}),"IMPLICATION_PROVED")
]
root=Path("signed_near15_state")
results={}
for name,premises,conclusion,expected in tests:
    task={"kind":"ns_lemma","premises":premises,"conclusion":conclusion}
    receipt=Controller(root/name).run(task,Budget(600))
    result=receipt.get("ns_lemma",{})
    results[name]={"expected":expected,"actual":result.get("outcome"),"receipt":receipt}
    print(name,result.get("outcome"),flush=True)
    Path("signed_near15_results.json").write_text(json.dumps(results,indent=2))
    assert result.get("outcome")==expected, receipt
    assert not receipt.get("verified_claims") and not receipt.get("physical_validation"),receipt
