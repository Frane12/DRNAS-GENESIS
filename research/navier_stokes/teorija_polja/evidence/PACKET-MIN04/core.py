"""Native conditional affine ledger; not a PDE theorem."""
import argparse,json
from pathlib import Path
from integration.controller import Controller
from integration.runtime import Budget,digest
def r(a,sense="<="):return dict(a=a,sense=sense,b=0)
# Normalized material rates: k=K'/K, g=G'/G, h=g-k.
# p,v = pressure and viscous internal kinetic work / K.
# s,d = stretching and signed viscous vorticity work / G.
# h = log(q)' and a = log(lambda)' (squared principal length).
# c = log(chi)' with chi=q*lambda. p is polar coherence derivative.
B=[r({"h":1,"g":-1,"k":1},"="),r({"c":1,"h":-1,"a":-1},"=")]
cases=[
("geometry_normalized_barrier",[r({"h":1,"a":1})],{"c":1},True),
("q_barrier_from_chi_and_nonshrink",[r({"c":1}),r({"a":-1})],{"h":1},True),
("q_growth_with_chi_nonincrease_requires_shrink",[r({"h":-1}),r({"c":1})],{"a":1},True),
("chi_nonincrease_alone_not_q_barrier",[r({"c":1})],{"h":1},False),
("axis_elongation_alone_not_q_barrier",[r({"a":-1})],{"h":1},False),
("polar_loss_alone_not_q_barrier",[r({"p":1})],{"h":1},False),
("q_growth_not_polar_loss",[r({"h":-1})],{"p":1},False),
("both_decay_not_q_barrier",[r({"k":1}),r({"g":1})],{"h":1},False)]
def main(out):
 out.mkdir(parents=True,exist_ok=True);ctrl=Controller(out/"state"); reports=[]
 for name,p,c,ok in cases:
  task=dict(kind="ns_lemma",premises=B+p,conclusion=r(c))
  receipt=ctrl.run(task,Budget(60)); result=receipt.get("ns_lemma",{})
  expected="IMPLICATION_PROVED" if ok else "IMPLICATION_REFUTED"
  reports.append(dict(name=name,expected=expected,outcome=result.get("outcome"),checked_claim=result.get("checked_claim"),task_sha256=digest(task),continuum_R3=result.get("continuum_R3")))
  (out/"native.json").write_text(json.dumps(reports,indent=2))
  print(reports[-1],flush=True)
  assert result.get("outcome")==expected and result.get("checked_claim"),receipt
  assert not receipt.get("verified_claims") and result.get("continuum_R3")=="UNKNOWN"
if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);main(p.parse_args().out)
