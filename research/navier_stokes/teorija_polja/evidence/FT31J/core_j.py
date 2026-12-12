#!/usr/bin/env python3
"""Independent exact scalar checks and native DRNAS implication tests.
The supplied PDE premises require analytic proof, not an affine solver.
"""
from fractions import Fraction as Q
import json,argparse,random
from pathlib import Path

def row(a,sense="<="): return dict(a=a,sense=sense,b=0)
def task(p,c): return dict(kind="ns_lemma",premises=p,conclusion=row(c))
def cases():
    bal=row({"g":1,"i":-2,"c":-2,"pv":2,"pw":2},"=")
    # g=G', i=I(w), c=I(u)-I(w); pv=nu P_v,pw=nu P_w.
    # l upper-bounds c; r upper-bounds 2i-2pw.
    old=[bal,row({"c":1,"l":-1}),row({"i":2,"pw":-2,"r":-1})]
    # a=4||v||inf^2 G/(delta nu), dv=delta pv, dw=delta pw.
    # y upper-bounds 2i-2(pw-dw), not the old r.
    new=[bal,row({"c":1,"a":-1,"dv":-1,"dw":-1}),
         row({"i":2,"pw":-2,"dw":2,"y":-1}),row({"dv":-1}),row({"dv":1,"pv":-1})]
    return [
        ("retain_low_dissipation",task(old,{"g":1,"l":-2,"r":-1,"pv":2}),"IMPLICATION_PROVED"),
        ("velocity_cross_absorption",task(new,{"g":1,"a":-2,"y":-1,"pv":2,"dv":-2}),"IMPLICATION_PROVED"),
        ("reject_missing_high_remainder",task(old,{"g":1,"l":-2,"pv":2}),"IMPLICATION_REFUTED"),
        ("reject_full_low_dissipation_after_absorption",task(new,{"g":1,"a":-2,"y":-1,"pv":2}),"IMPLICATION_REFUTED")
    ]
def envelope(beta):
    if beta<=1: return Q(0)
    if beta<Q(4,3): return (beta-1)/beta**4
    return Q(27,256)
def exact():
    # z=nu' P_w^(1/4)/a; min(beta*z^4,z^3)-z^4
    # maximizes at z=1/beta for 1<beta<4/3, at z=3/4 above.
    rng=random.Random(31011); n=0
    for _ in range(12000):
        beta=Q(rng.randrange(0,401),100);z=Q(rng.randrange(0,501),100)
        assert min(beta*z**4,z**3)-z**4<=envelope(beta)
        n+=1
    for beta in (Q(0),Q(1),Q(101,100),Q(7,6),Q(4,3),Q(2),Q(100)):
        z=Q(0) if beta<=1 else 1/beta if beta<Q(4,3) else Q(3,4)
        assert min(beta*z**4,z**3)-z**4==envelope(beta)
        n+=1
    assert envelope(Q(4,3))==Q(27,256)
    # Explicit countermodels to dropping r or restoring the absorbed pv.
    def valid(t,point):
        def val(r): return sum(Q(a)*Q(point.get(k,0)) for k,a in r["a"].items())
        return all(val(r)==0 if r["sense"]=="=" else val(r)<=0 for r in t["premises"]) and val(t["conclusion"])>0
    cs=cases()
    assert valid(cs[2][1],dict(g=2,i=1,r=2))
    assert valid(cs[3][1],dict(g=0,c=1,pv=1,dv=1))
    return dict(rational_checks=n,negative_controls=2,scope="finite scalar identities; not PDE closure")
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
    r=exact();(a.out/"scalar.json").write_text(json.dumps(r,indent=2));print(r,flush=True)
    if a.native: print(native(a.out),flush=True)
