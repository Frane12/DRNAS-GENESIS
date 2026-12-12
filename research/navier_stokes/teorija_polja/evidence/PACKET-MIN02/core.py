"""Conditional normalized local NS ledgers; no PDE premise admission."""
import argparse,json
from pathlib import Path
from integration.controller import Controller
from integration.runtime import Budget,digest
def r(a,sense="<="): return dict(a=a,sense=sense,b=0)
# All rates normalized by their respective local positive E or G.
# fe,fg signed outward fluxes; de,dg nonnegative losses; s signed stretching.
B=[r({"e":1,"fe":1,"de":1},"="),r({"g":1,"s":-1,"fg":1,"dg":1},"="),r({"h":1,"g":-1,"e":1},"="),r({"de":-1}),r({"dg":-1})]
cases=[
("relative_decay_implies_no_concentration",[r({"g":1,"e":-1})],{"h":1},True),
("flux_and_loss_barrier",[r({"s":1,"fg":-1,"dg":-1,"fe":1,"de":1})],{"h":1},True),
("growth_requires_net_normalized_source",[r({"h":-1})],{"s":-1,"fg":1,"dg":1,"fe":-1,"de":-1},True),
("energy_export_alone_insufficient",[r({"fe":-1}),r({"e":1})],{"h":1},False),
("both_decay_alone_insufficient",[r({"e":1}),r({"g":1})],{"h":1},False),
("outward_enstrophy_flux_alone_insufficient",[r({"fg":-1})],{"h":1},False),
("no_stretch_alone_insufficient",[r({"s":1})],{"h":1},False)]
def main(out):
 out.mkdir(parents=True,exist_ok=True)
 ctrl=Controller(out/"state"); reports=[]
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
