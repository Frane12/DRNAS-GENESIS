"""Scoped exact implications. Taylor remainder and derivative bounds are premises."""
from pathlib import Path
import json
from integration.controller import Controller
from integration.runtime import Budget

def row(a,sense="<="):
    return {"a":a,"sense":sense,"b":0}

# m=A_b+A_a-D; C_b>=0. All rate variables in reciprocal time.
balance=row({"m":1,"b":-1,"a":-1,"d":1},"=")
cap=row({"b":1,"c":-1})
margin=row({"p":-1})
tests=[
 ("threshold_above_capacity",[balance,cap,row({"c":-1}),row({"a":1,"c":1,"p":1,"d":-1}),margin],row({"m":1,"p":1}),"IMPLICATION_PROVED"),
 ("missing_remote_threshold_control",[balance,cap,row({"c":-1}),row({"c":1,"p":1,"d":-1}),margin],row({"m":1,"p":1}),"IMPLICATION_REFUTED"),
 # s=C_b delta gamma_b, v=C_b delta gamma_star at a crossing, z=q''.
 ("moving_threshold_turn",[row({"z":1,"s":-1,"v":1},"="),row({"s":1,"p":1,"v":-1}),margin],row({"z":1,"p":1}),"IMPLICATION_PROVED"),
 ("rising_gamma_can_still_turn",[row({"z":1,"s":-1,"v":1},"="),row({"s":-1}),row({"v":-1})],row({"z":-1}),"IMPLICATION_REFUTED"),
 # delta q=P+e; P=h*q'+h²*q''/2; R>=|e| supplied independently.
 ("taylor_positive_sign",[row({"x":1,"P":-1,"e":-1},"="),row({"e":-1,"R":-1}),row({"R":1,"p":1,"P":-1}),margin],row({"x":-1,"p":1}),"IMPLICATION_PROVED"),
 ("taylor_negative_sign",[row({"x":1,"P":-1,"e":-1},"="),row({"e":1,"R":-1}),row({"P":1,"R":1,"p":1}),margin],row({"x":1,"p":1}),"IMPLICATION_PROVED"),
 ("missing_remainder_control",[row({"x":1,"P":-1,"e":-1},"="),row({"P":-1})],row({"x":-1}),"IMPLICATION_REFUTED"),
]
results={}
for name,premises,conclusion,expected in tests:
    task={"kind":"ns_lemma","premises":premises,"conclusion":conclusion}
    receipt=Controller(Path("gamma21_state")/name).run(task,Budget(600))
    actual=receipt.get("ns_lemma",{}).get("outcome")
    results[name]={"expected":expected,"actual":actual,"receipt":receipt}
    Path("gamma21_native.json").write_text(json.dumps(results,indent=2))
    print("GAMMA21_NATIVE",name,actual,flush=True)
    assert actual==expected,receipt
    assert not receipt.get("verified_claims") and not receipt.get("physical_validation"),receipt
