#!/usr/bin/env python3
"""Numerical same-history R2/B2 ledger on matched genuine full snapshots.
Inputs must be full-negative-C R2 audit JSON, not synthetic samples. No
rigorous time integral, no exact continuum-time or R3 claim.
"""
import argparse,json,math
from pathlib import Path
LANES=("N384-primary","N384-half","N448-spatial")
TIMES=(.08795,.08815,.08825,.08835)
NU=1e-8
def trap(a,b,key):return (b["t"]-a["t"])*(a[key]+b[key])/2
def calc(x):
    r2=x["r_product"]**2; eta=x["eta"]; y=x["y"]; c=x["c"]
    dsdt=2*NU*c
    d=dict(x)
    d.update(B2=r2*(eta+y*y),dsdt=dsdt,source_s=r2*x["normalized_full_RHS"],reaction_s=r2*x["R2"],
             paired_F_s=r2*x["normalized_F_source"],strain_s=r2*x["normalized_HSH"],
             mean_s=r2*x["normalized_mean_commutator"])
    d["net_s"]=math.fsum([d["source_s"],-d["reaction_s"]])
    d["deficit_s"]=-d["net_s"]
    for k in ("source","reaction","net","deficit","paired_F","strain","mean"):d[k+"_t"]=dsdt*d[k+"_s"]
    return d
def interval(a,b):
    keys=("source_t","reaction_t","net_t","deficit_t","paired_F_t","strain_t","mean_t","dsdt")
    d={k:trap(a,b,k) for k in keys}
    ds=math.log1p((a["U"]-b["U"])/b["U"])
    assert ds>0
    d["delta_s"]=ds
    for k in ("source","reaction","net","deficit","paired_F","strain","mean"):d[k+"_clock"]=ds*(a[k+"_s"]+b[k+"_s"])/2
    d.update(t0=a["t"],t1=b["t"],delta_B2=b["B2"]-a["B2"],
             balance_residual=(b["B2"]-a["B2"])-d["net_clock"],
             x_sign_change_bracket=(a["x"]*b["x"]<0),both_negative_C=(a["x"]<0 and b["x"]<0),
             both_nonnegative_C=(a["x"]>=0 and b["x"]>=0))
    return d
def ledger(rows):
    a=sorted(map(calc,rows),key=lambda d:d["t"])
    assert len(a)==len(TIMES) and all(abs(x["t"]-t)<1e-13 for x,t in zip(a,TIMES))
    xs=[interval(x,y) for x,y in zip(a,a[1:])]
    total={k:math.fsum(x[k] for x in xs) for k in ("source_t","reaction_t","net_t","deficit_t","paired_F_t","strain_t","mean_t","dsdt","source_clock","reaction_clock","net_clock","deficit_clock","paired_F_clock","strain_clock","mean_clock","delta_s","delta_B2","balance_residual")}
    fine2=math.fsum(i["net_clock"] for i in xs[1:]);coarse=interval(a[1],a[-1])
    total.update(B2_start=a[0]["B2"],B2_end=a[-1]["B2"],
                 sampled_all_C_nonnegative=all(x["x"]>=0 for x in a),
                 sampled_all_C_negative=all(x["x"]<0 for x in a),
                 local_deficit_over_start_B2=total["deficit_clock"]/a[0]["B2"] if a[0]["B2"] else None,
                 narrow_window_quadrature_difference_net=fine2-coarse["net_clock"],
                 narrow_window_coarse_net=coarse["net_clock"],narrow_window_fine_net=fine2)
    return dict(rows=a,intervals=xs,total=total)
def main():
    p=argparse.ArgumentParser();p.add_argument("--root",required=True);p.add_argument("--out",required=True);args=p.parse_args()
    roots=Path(args.root);by={}
    for lane in LANES:
        xs=[]
        for t in TIMES:
            stem=f"{t:.5f}"[2:];f=roots/f"negative-C-R2-{stem}-{lane}"/"negative_C_R2.json"
            x=json.loads(f.read_text());assert abs(x["t"]-t)<1e-13
            assert x["n"]==(448 if lane=="N448-spatial" else 384)
            xs.append(x)
        by[lane]=ledger(xs)
    base=by["N384-primary"];controls={}
    for lane in LANES[1:]:
        c=by[lane]; controls[lane]={}
        for key in ("B2","x","y","eta","zeta","normalized_F_source","normalized_HSH","normalized_mean_commutator","source_s","reaction_s","net_s"):
            controls[lane][key]=max(abs(a[key]-b[key])/max(1.,abs(a[key]),abs(b[key])) for a,b in zip(base["rows"],c["rows"]))
        for key in ("source_t","reaction_t","net_t","deficit_t","source_clock","reaction_clock","net_clock","deficit_clock","delta_s","delta_B2","balance_residual"):
            a,b=base["total"][key],c["total"][key];controls[lane]["cumulative_"+key]=dict(difference=b-a,relative=abs(a-b)/max(1.,abs(a),abs(b)))
    out=dict(scope="Sampled full periodic native fields on three matched own-history lanes. Sparse trapezoids in Δs=log(U_i/U_j), from numerical endpoint energies, and cross-check in dt with clock Jacobian at endpoints. Last .0002 window has 1 versus 2 trapezoid comparison, not validated quadrature. Full spatial contractions, not necessarily native Galerkin derivative; time-balance residual may include projection and integration errors. No extrapolation, no global/product-record L-I_rem, no R3 claim. Deficit here means signed R2 reaction minus source in the sampled window only.",lanes=by,controls=controls)
    Path(args.out).write_text(json.dumps(out,indent=2));print(json.dumps({lane:v["total"] for lane,v in by.items()}))
if __name__=="__main__":main()
