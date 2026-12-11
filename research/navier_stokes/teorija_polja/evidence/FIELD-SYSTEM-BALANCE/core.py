"""System-level energy bookkeeping, conditional on the supplied NS identities."""
import argparse,json
from pathlib import Path
from fractions import Fraction as Q

def row(a,sense="<="):return dict(a=a,sense=sense,b=0)
def task(p,c):return dict(kind="ns_lemma",premises=p,conclusion=row(c))
def cases():
    # e1,e2,c,k are energy rates; j is signed interpacket transfer,
    # d1,d2,d are nonnegative dissipation powers. pK,pC are signed
    # pressure work in the internal and center-of-mass channels.
    bal=[row({"e1":1,"j":1,"d1":1},"="),
         row({"e2":1,"j":-1,"d2":1},"="),
         row({"e":1,"e1":-1,"e2":-1},"="),
         row({"d":1,"d1":-1,"d2":-1},"="),
         row({"e":1,"c":-1,"k":-1},"="),
         row({"d1":-1}),row({"d2":-1})]
    press=[row({"pK":1,"pC":1},"=")]
    # Integrated ledger: jp,jm >= 0 are gross outward/inward transport;
    # h0,hT and loss are nonnegative energies.
    ledger=[row({"hT":1,"h0":-1,"jp":1,"jm":-1,"loss":1},"="),
            *[row({a:-1}) for a in ("h0","hT","jp","jm","loss")]]
    return [
        ("total_energy_nonincrease",task(bal,{"e":1}),"IMPLICATION_PROVED"),
        ("internal_decay_if_center_conversion_bounded",task(bal+[row({"c":-1,"d":-1})],{"k":1}),"IMPLICATION_PROVED"),
        ("internal_growth_requires_center_energy_release",task(bal,{"k":1,"c":1}),"IMPLICATION_PROVED"),
        ("pressure_internal_gain_balanced_by_center_loss",task(press,{"pK":1,"pC":1}),"IMPLICATION_PROVED"),
        ("signed_cumulative_export_bound",task(ledger,{"jp":1,"jm":-1,"h0":-1}),"IMPLICATION_PROVED"),
        ("reject_local_decay_from_total_decay",task(bal,{"e2":1}),"IMPLICATION_REFUTED"),
        ("reject_internal_decay_from_total_decay",task(bal,{"k":1}),"IMPLICATION_REFUTED"),
        ("reject_zero_internal_pressure_work",task(press,{"pK":1}),"IMPLICATION_REFUTED"),
        ("reject_gross_export_bound",task(ledger,{"jp":1,"h0":-1}),"IMPLICATION_REFUTED")
    ]
def exact():
    cs=cases()
    models=[
        dict(e1=-3,e2=1,e=-2,j=2,d1=1,d2=1,d=2,c=0,k=-2),
        dict(e1=-1,e2=-1,e=-2,j=0,d1=1,d2=1,d=2,c=-3,k=1),
        dict(pK=1,pC=-1),
        dict(h0=1,hT=0,jp=3,jm=3,loss=1)]
    def val(r,x):return sum(Q(a)*Q(x.get(k,0)) for k,a in r["a"].items())
    for (_,t,_),x in zip(cs[5:],models):
        assert all(val(r,x)==0 if r["sense"]=="=" else val(r,x)<=0 for r in t["premises"])
        assert val(t["conclusion"],x)>0
    return {"negative_controls":len(models),"scope":"affine countermodels, not actual NS solutions"}
def native(out):
    from integration.controller import Controller
    from integration.runtime import Budget,digest
    ctrl=Controller(out/"state"); reports=[]
    for name,t,expected in cases():
        receipt=ctrl.run(t,Budget(60))
        result=receipt.get("ns_lemma",{})
        reports.append(dict(name=name,expected=expected,outcome=result.get("outcome"),
            checked_claim=result.get("checked_claim"),task_sha256=digest(t),continuum_R3=result.get("continuum_R3")))
        (out/"native.json").write_text(json.dumps(reports,indent=2))
        assert result.get("outcome")==expected and result.get("checked_claim"),reports
        assert not receipt.get("verified_claims") and result.get("continuum_R3")=="UNKNOWN"
    return reports
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);p.add_argument("--native",action="store_true");a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/"scalar.json").write_text(json.dumps(exact(),indent=2))
    if a.native:print(native(a.out),flush=True)
