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
# d = dc/ds where s=1-E/E0, source terms normalized by E0²/(nu² G³).
# n=4c² supplied nonnegative; not an independent PDE dissipation channel.
# a=deform >=0, t=pressure trace, p=pressure deviatoric, v=viscous I', j=-nu P'.
B=[r({"d":1,"a":-1,"t":-1,"p":-1,"v":-1,"j":-1,"n":1},"="),r({"a":-1}),r({"n":-1})]
cases=[
("source_below_normalization",[r({"a":1,"t":1,"p":1,"v":1,"j":1,"n":-1})],{"d":1},True),
("pressure_compensates_other_sources",[r({"t":1,"p":1,"a":1,"v":1,"j":1,"n":-1})],{"d":1},True),
("positive_derivative_requires_source_excess",[r({"d":-1})],{"n":1,"a":-1,"t":-1,"p":-1,"v":-1,"j":-1},True),
("negative_total_pressure_alone_insufficient",[r({"t":1,"p":1})],{"d":1},False),
("negative_deviatoric_pressure_alone_insufficient",[r({"p":1})],{"d":1},False),
("dissipation_renewal_alone_insufficient",[r({"j":1})],{"d":1},False),
("normalization_alone_insufficient",[],{"d":1},False)]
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
