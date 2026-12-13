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
# A=a+v+z, z=positive diffusion-of-dissipation renewal, n=4c².
# All terms normalized, independent affine countermodels only.
# Integrated P ledger, all variables same P units.
# p0,p1>=0; jplus,jminus>=0 are gross signed NET band work, D>=0.
# up,down>=0 are positive and negative variation integrals, up<=jplus.
# Scaled shell ledger: e0,e1>=0; pin,pout,d>=0 (energy units).
# Lower and upper moments gscaled=G/(2K²), e<=gscaled<=4e.
B=[r({"e1":1,"e0":-1,"pin":-1,"pout":1,"d":1},"="),r({"e1":1,"g":-1}),r({"g":1,"e1":-4}),*[r({x:-1}) for x in ("e0","e1","pin","pout","d","g")]]
cases=[
("energy_cost_with_viscous_loss",[],{"g":1,"e0":-4,"pin":-4,"d":4},True),
("empty_shell_requires_recharge",[r({"e0":1})],{"g":1,"pin":-4},True),
("no_recharge_and_empty_shell",[r({"e0":1}),r({"pin":1})],{"g":1},True),
("total_initial_storage_does_not_cap_gross_input",[],{"pin":1,"e0":-1},False),
("shell_enstrophy_not_equal_energy",[],{"g":1,"e1":-1},False),
("small_shell_energy_not_zero_enstrophy",[],{"g":1},False)]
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
