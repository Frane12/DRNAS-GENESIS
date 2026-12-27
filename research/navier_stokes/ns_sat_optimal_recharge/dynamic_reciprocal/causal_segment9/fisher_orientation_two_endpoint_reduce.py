#!/usr/bin/env python3
"""Two actual primary Fisher endpoints: signed sampled temporal ledger.
No derivative of orientation split inferred from two snapshots.
"""
import argparse,json,math
from pathlib import Path
KEYS=("centered_T","minus4kC","g_squared","strain","hessian_reaction","source","net","positive_net","negative_net")
def trap_signed(a,b,h):
    return dict(signed=h*(a+b)/2,positive_sampled_trapezoid=h*(max(a,0.)+max(b,0.))/2,negative_sampled_trapezoid=h*(min(a,0.)+min(b,0.))/2,sign_change_between_endpoints=a*b<0)
def main():
    p=argparse.ArgumentParser();p.add_argument("--root",required=True);p.add_argument("--out",required=True);args=p.parse_args()
    root=Path(args.root);a,b=[json.loads((root/f"fisher-orientation-{s}-N384-primary"/"fisher_orientation.json").read_text()) for s in ("08835","08855")]
    assert a["n"]==b["n"]==384 and abs(a["t"]-.08835)<1e-13 and abs(b["t"]-.08855)<1e-13
    h=b["t"]-a["t"];summary={}
    for ga,gb in zip(a["grids"],b["grids"]):
        N=ga["N"];assert N==gb["N"] and N in (512,640)
        x=ga["partition"]["all"];y=gb["partition"]["all"]
        oa=ga["orientation"]["all"];ob=gb["orientation"]["all"]
        I={k:trap_signed(x[k],y[k],h) for k in KEYS}
        Ic={k:trap_signed(ga["cov_T_components"][k],gb["cov_T_components"][k],h) for k in ga["cov_T_components"]}
        Io={k:trap_signed(oa[k],ob[k],h) for k in ("centered_hess_long","centered_hess_trans","centered_hess_low_unresolved")}
        delta={k:ob[k]-oa[k] for k in ("grad_total","grad_long","grad_trans","grad_low_unresolved","hess_total","hess_long","hess_trans","hess_low_unresolved")}
        Jdelta=y["J"]-x["J"];residual=Jdelta-I["net"]["signed"]
        summary[str(N)]=dict(Fisher_Jprime_integrals=I,centered_T_component_integrals=Ic,centered_hessian_split_integrals=Io,physical_orientation_change=delta,J_endpoint_delta=Jdelta,J_coarse_balance_residual=residual,
             endpoint_orientation=[oa,ob],endpoint_Fisher=[x,y],endpoint_overlap=[{k:v for k,v in ga["partition"].items() if "positive_stretch" in k},{k:v for k,v in gb["partition"].items() if "positive_stretch" in k}])
    out=dict(scope="Primary N384 history only. Two same-field endpoint snapshots, two independent spatial quadratures, single coarse trapezoid between them. Endpoint-sign split is not a bound on actual temporal positive variation; positive_net and negative_net are spatial split separately integrated only approximately. Pure curvature split endpoint change is not material component production; centered Hessian source is part of Fisher T, not its derivative. No causality inference, no continuum regularity claim.",summary=summary)
    Path(args.out).write_text(json.dumps(out,indent=2));print("FISHER_ORIENTATION_TWO_ENDPOINTS",json.dumps(summary),flush=True)
if __name__=="__main__":main()
