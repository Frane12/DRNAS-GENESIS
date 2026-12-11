"""Native affine audit of material-energy feedback. Not a PDE proof."""
import argparse,json
from pathlib import Path
from fractions import Fraction as Q

def row(a,sense="<="): return dict(a=a,sense=sense,b=0)
def task(p,c):return dict(kind="ns_lemma",premises=p,conclusion=row(c))
def cases():
    # k = K', p = internal pressure work, v = internal viscous force work,
    # g = Galerkin residual work, w = total physical boundary work, d = dissipation.
    bal=[row({"k":1,"p":-1,"v":-1,"g":-1},"="),
         row({"w":1,"p":-1,"v":-1,"d":-1},"="),
         row({"p":1,"a":-1,"r":-1},"="),row({"d":-1})]
    # q and s are nonnegative upper envelopes on |p| and |g|; v<=-l.
    safe=bal+[row({"p":1,"q":-1}),row({"p":-1,"q":-1}),
              row({"g":1,"s":-1}),row({"g":-1,"s":-1}),
              row({"q":-1}),row({"s":-1}),row({"v":1,"l":1}),
              row({"q":1,"s":1,"l":-1})]
    return [
        ("cancelled_pressure_and_viscous_margin",task(safe,{"k":1}),"IMPLICATION_PROVED"),
        ("boundary_work_budget",task(bal,{"k":1,"w":-1,"d":1,"g":-1}),"IMPLICATION_PROVED"),
        ("positive_inflow_can_coexist_with_decay",task(bal+[row({"w":-1}),row({"w":1,"d":-1,"g":1})],{"k":1}),"IMPLICATION_PROVED"),
        ("reject_pressure_cancellation_alone",task(bal+[row({"p":1},"="),row({"g":1},"=")],{"k":1}),"IMPLICATION_REFUTED"),
        ("reject_elongation_alone",task(bal+[row({"shape_growth":-1}),row({"g":1},"=")],{"k":1}),"IMPLICATION_REFUTED"),
        ("reject_dropping_galerkin_work",task(bal+[row({"w":1,"d":-1})],{"k":1}),"IMPLICATION_REFUTED")]
def exact():
    cs=cases()
    models=[
        dict(k=1,p=0,v=1,g=0,w=2,d=1,a=0,r=0),
        dict(k=1,p=1,v=0,g=0,w=2,d=1,a=2,r=-1,shape_growth=1),
        dict(k=1,p=0,v=0,g=1,w=1,d=1,a=0,r=0)]
    def val(r,x):return sum(Q(a)*Q(x.get(k,0)) for k,a in r["a"].items())
    for (_,t,_),x in zip(cs[3:],models):
        assert all(val(r,x)==0 if r["sense"]=="=" else val(r,x)<=0 for r in t["premises"])
        assert val(t["conclusion"],x)>0
    return {"negative_controls":len(models),"scope":"affine countermodels, not NS solutions"}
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
