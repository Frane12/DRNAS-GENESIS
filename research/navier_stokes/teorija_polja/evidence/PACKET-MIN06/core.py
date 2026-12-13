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
# At R=1, normalized derivative r = i-p; i=I' and p=nu P'.
# Other rows concern signed additive I' and P' decompositions.
B=[r({"r":1,"i":-1,"p":1},"="),r({"i":1,"deform":-1,"pressure":-1,"visc":-1},"="),r({"p":1,"stretch":-1,"transport":-1,"diffusion":-1},"="),r({"deform":-1}),r({"diffusion":1})]
cases=[
("turn_margin_nonpositive",[r({"i":1,"p":-1})],{"r":1},True),
("pressure_compensates_all",[r({"deform":1,"pressure":1,"visc":1,"p":-1})],{"r":1},True),
("negative_ratio_rate_requires_Iprime_below_Dprime",[r({"r":1})],{"i":1,"p":-1},True),
("negative_pressure_alone_insufficient",[r({"pressure":1})],{"r":1},False),
("Iprime_nonpositive_alone_insufficient",[r({"i":1})],{"r":1},False),
("Dprime_positive_alone_insufficient",[r({"p":-1})],{"r":1},False),
("viscous_Iprime_nonpositive_alone_insufficient",[r({"visc":1})],{"r":1},False)]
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
