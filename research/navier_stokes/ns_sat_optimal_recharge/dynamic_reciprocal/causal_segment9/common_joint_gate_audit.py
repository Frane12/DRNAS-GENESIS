"""Read-only common gate ledger for actual compact accepted rows; sampled historical M lower bound."""
import argparse,json,math
from pathlib import Path
import energy_centered_compact_audit as E
E0=50.005008
Z0=1348.250064
C0=Z0/(2*E0)
NU=1e-8
KAPPA=.5

def gate(x):
    y=E.centered(x);c=y["c"];delta=y["Delta"];m=x["m"]
    M=x.get("M_history_sampled_lower")
    assert M is not None, "historical sampled lower record must be explicit"
    X=M/Z0
    Qrec=2*E0*x["A"]/(M*x["Z"]);QJ=2*E0**2*x["A"]/(M*x["E"]*Z0)
    assert abs(QJ-Qrec*c/C0)<1e-12*max(1.,QJ)
    phi=max(math.log(QJ/KAPPA),0.);omega=QJ>KAPPA
    source=x["C_N"]+x["P"]/x["Z"]
    physical=x["B"]/x["A"]-c;JE=y["J_E"]/x["A"];slack=delta-delta**2/m
    assert abs(physical-(x["V"]+delta))<1e-8*max(1.,abs(physical))
    assert abs(JE-(x["V"]+delta**2/m))<1e-8*max(1.,abs(JE))
    assert abs(physical-JE-slack)<1e-8*max(1.,abs(physical))
    assert abs(slack-c*delta/m)<1e-8*max(1.,abs(slack))
    assert delta>=-1e-10*max(1.,m)
    signed=(source-NU*physical)/X
    return dict(y,M_sampled_lower=M,X_sampled=X,Qrec_sampled=Qrec,QJ_sampled=QJ,PhiJ_sampled=phi,OmegaJ_sampled=omega,GA_over_A=source,B_over_A_minus_c=physical,JE_over_A=JE,inequality_gap=slack,
                gated_signed_net_per_X=signed*omega,gated_abs_source_per_X=abs(source)/X*omega,gated_nu_JE_per_AX=NU*JE/X*omega,gated_nu_slack_per_X=NU*slack/X*omega,gated_signed_source_per_X=source/X*omega)
def main(a):
    f=next(Path(a.root).rglob("terminal.json"));z=json.loads(f.read_text());raw=z["rows"]
    if not raw:
        out=dict(status="no accepted diagnostics",reason=z["reason"])
    else:
        r=[gate(x) for x in raw]
        assert [x["step"] for x in r]==list(range(len(r))),"requires every accepted compact step"
        assert all(b["X_sampled"]>=a["X_sampled"] for a,b in zip(r,r[1:]))
        keys=["gated_signed_net_per_X","gated_abs_source_per_X","gated_nu_JE_per_AX","gated_nu_slack_per_X","gated_signed_source_per_X"]
        I={k:sum((b["t"]-a["t"])*(a[k]+b[k])/2 for a,b in zip(r,r[1:])) for k in keys}
        st=sum(((float(a["OmegaJ_sampled"])+a["PhiJ_sampled"]+float(b["OmegaJ_sampled"])+b["PhiJ_sampled"])/2)*(1/a["X_sampled"]-1/b["X_sampled"]) for a,b in zip(r,r[1:]))
        rec_steps=[(a,b) for a,b in zip(r,r[1:]) if b['X_sampled']>a['X_sampled']]
        record_gate_failures=sum(not b['OmegaJ_sampled'] or b['QJ_sampled']<1-1e-10 for a,b in rec_steps)
        initial=r[0]["PhiJ_sampled"]/r[0]["X_sampled"];end=r[-1]["PhiJ_sampled"]/r[-1]["X_sampled"]
        residual=end+st-initial-2*I["gated_signed_net_per_X"]
        out=dict(status="success",reason=z["reason"],n=z["n"],dt=z["dt"],steps=z["accepted_steps"],E0=E0,Z0=Z0,kappa=KAPPA,first=r[0],last=r[-1],integrals=I,stieltjes_trapezoid=st,endpoint_initial=initial,endpoint_final=end,telescope_residual=residual,gate_transition_count=sum(a["OmegaJ_sampled"]!=b["OmegaJ_sampled"] for a,b in zip(r,r[1:])),record_increment_steps=len(rec_steps),record_gate_failures=record_gate_failures,rows=r,
                 scope="historical record M is sampled lower estimate; complete segment accepted discrete record only, no continuum certification")
    Path("common_joint_gate.json").write_text(json.dumps(out,indent=2));print("COMMON_JOINT_GATE",json.dumps({k:v for k,v in out.items() if k!="rows"}),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--root",required=True);main(p.parse_args())
