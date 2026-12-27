#!/usr/bin/env python3
"""Artifact-only exact outward-rounded signed I_b integral on original P4 first100.
No propagation or new error assumption. Every interval including undecided retained.
"""
import json,sys,hashlib
from fractions import Fraction as F
sys.set_int_max_str_digits(0)
NU=F(1,1000);DEN=10**14
def dec(x):
    if isinstance(x,dict):
        if set(x)=={"exact","preview"}:return F(x["exact"])
        return {k:dec(v) for k,v in x.items()}
    if isinstance(x,list):return [dec(v) for v in x]
    return x
def enc(x):
    if isinstance(x,F):return {"exact":str(x),"preview":float(x)}
    if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)):return [enc(v) for v in x]
    return x
def iv(x):return [F(x),F(x)]
def add(a,b):return [a[0]+b[0],a[1]+b[1]]
def neg(a):return [-a[1],-a[0]]
def mul(a,b):
    v=[x*y for x in a for y in b];return [min(v),max(v)]
def sc(a,c):return mul(a,iv(c))
def sign(a):return "positive" if a[0]>0 else "negative" if a[1]<0 else "zero" if a[0]==a[1]==0 else "undecided"
def roundout(a):
    return [F((a[0]*DEN).numerator//(a[0]*DEN).denominator,DEN),F(-(-(a[1]*DEN).numerator//(a[1]*DEN).denominator),DEN)]
def part(a,sg):
    return [max(x,0) for x in a] if sg=="positive" else [min(x,0) for x in a]
def main(path,out):
    content=open(path,'rb').read();src=dec(json.loads(content));rows=src["rows"]
    assert len(rows)==100 and rows[0]["start"]==0 and rows[-1]["end"]==F(1,100)
    assert all(r["index"]==i and r["start"]==F(i,10000) and r["end"]==F(i+1,10000) and r["dependency"] for i,r in enumerate(rows))
    sums={};data=[];counts={}
    for r in rows:
        a=r["activation"]["b=1"];clock=sc(r["c"],2*NU);assert clock[0]>0
        dt=r["end"]-r["start"];d0xi=mul(r["d0"],a["xi"])
        sr={"I_b_s":a["I_b_s"],"variance":a["variance"],"alpha_scalar":a["alpha_scalar"],
            "pressure_plus_viscosity_Csum":mul(d0xi,r["Csum"]),"Qstar_negative":neg(mul(d0xi,r["Qstar"])),"minus_nu_At":sc(mul(d0xi,r["At"]),-NU)}
        # The prior joint I_b enclosure is authoritative. Both derived decompositions retain interval dependence conservatively;
        # do not sum overlapping formulations or count Csum and alpha_scalar independently.
        for keys in [("variance","alpha_scalar"),("variance","pressure_plus_viscosity_Csum","Qstar_negative","minus_nu_At")]:
            x=iv(0)
            for k in keys:x=add(x,sr[k])
            assert max(x[0],sr["I_b_s"][0])<=min(x[1],sr["I_b_s"][1])
        rec={}
        for key,x in sr.items():
            for kind in ("signed","positive","negative"):
                p=x if kind=="signed" else part(x,kind)
                v=roundout(sc(mul(clock,p),dt));name=key+"_"+kind
                sums[name]=add(sums.get(name,iv(0)),v);rec[name]=v
        counts[sign(a["I_b_s"])]=counts.get(sign(a["I_b_s"]),0)+1
        data.append(dict(index=r["index"],start=r["start"],end=r["end"],dependency=r["dependency"],activation=a["status"],signed_I_b_s=a["I_b_s"],clock_dsdt=clock,integrated=rec))
    report=dict(scope="Exact artifact-only interval integral, all first100 original periodic P4 affine/H3 slabs; no new PDE propagation, no higher-order assumptions. Clock ds/dt=2νc, conservative interval products, directed rational rounding 10^-14 per interval, positive and negative signed parts independent. Joint I_b enclosure authoritative, decompositions not additive budgets. Csum is pressure+visc combined; no later separate pressure isotropic/aniso certificate. Unweighted triadic spectra not direct I_b channels. No R3/global conclusion.",source_sha256=hashlib.sha256(content).hexdigest(),source_chain_terminal=src["chain_terminal"],source_checkpoint_payload=src["checkpoint_payload"],source_scope=src["scope"],sign_counts=counts,integrals=sums,rows=data)
    json.dump(enc(report),open(out,'w'),sort_keys=True)
    print("P4_FIRST100_IB_SIGNED_INTEGRAL",json.dumps(enc({"sign_counts":counts,"integrals":sums}),sort_keys=True),flush=True)
if __name__=="__main__":main(sys.argv[1],sys.argv[2])
