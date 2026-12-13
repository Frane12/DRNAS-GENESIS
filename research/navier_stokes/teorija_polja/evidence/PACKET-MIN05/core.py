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
# All scalar terms are in enstrophy-rate units: i signed stretching,
# a,d,z nonnegative amplitude/direction/unclassified gradient losses times viscosity.
# g is half enstrophy derivative; p signed polar coherence rate.
B=[r({"g":1,"i":-1,"a":1,"d":1,"z":1},"="),r({"a":-1}),r({"d":-1}),r({"z":-1})]
cases=[
("direction_dominates_stretch",[r({"i":1,"d":-1})],{"g":1},True),
("all_viscosity_dominates_stretch",[r({"i":1,"a":-1,"d":-1,"z":-1})],{"g":1},True),
("nonpositive_stretch",[r({"i":1})],{"g":1},True),
("growth_requires_positive_stretch",[r({"g":-1})],{"i":-1},True),
("polar_loss_alone_not_enstrophy_barrier",[r({"p":1})],{"g":1},False),
("positive_direction_loss_not_barrier",[r({"d":-1})],{"g":1},False),
("nonpositive_enstrophy_not_polar_loss",[r({"g":1})],{"p":1},False)]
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
