"""Read-only energy/enstrophy orthogonal quadratic spectral remainder on actual compact fields."""
import argparse,json,math
from pathlib import Path
import numpy as np
import compact_evolve as C
E0=50.005008;Z0=1348.250064;NU=1e-8;KAP=.5
def ortho(x):
    E=x["E"];Z=x["Z"];A=x["A"];B=x["B"];P=x["P"];m=x["m"];V=x["V"];c=Z/(2*E);d=m-c
    if d<=1e-12*max(1.,m):return dict(t=x["t"],step=x["step"],status="degenerate Delta",Delta=d)
    ell=m*(1+V/d);pi=c*m*V/d
    GA=A*x["C_N"]+m*P;assert abs(GA-x["P2"])<1e-8*max(1.,abs(GA))
    inner=GA-ell*P
    # rLr is a direct logged nonnegative fourth-order shifted moment, so C4 is
    # an exact algebraic reconstruction from complete logged moments, not missing data.
    C4=x["rLr"]+2*m*B-m*m*A
    rn=C4-ell*B+pi*A
    orth0=A-ell*Z+pi*2*E;orth1=B-ell*A+pi*Z
    assert rn>=-1e-8*max(1.,abs(C4))
    assert abs(orth0)<1e-8*max(1.,A) and abs(orth1)<1e-8*max(1.,B)
    M=x["M_history_sampled_lower"];X=M/Z0;QJ=2*E0**2*A/(M*E*Z0);omega=QJ>KAP
    scale=A*X
    return dict(t=x["t"],step=x["step"],status="regular Delta",Delta=d,c=c,m=m,V=V,ell=ell,pi=pi,GA=GA,ellP=ell*P,inner=inner,C4_algebraic=C4,Rnorm2_algebraic=rn,orth_u=orth0,orth_Lu=orth1,OmegaJ_sampled=omega,QJ_sampled=QJ,X_sampled=X,raw_residual=inner,
        gated_weighted_residual=inner/scale*omega,gated_weighted_positive_residual=max(inner,0.)/scale*omega,gated_weighted_ellP=ell*P/scale*omega,gated_weighted_GA=GA/scale*omega)
def direct(file,row,work):
    p=Path(file);meta=json.loads(p.with_suffix(".json").read_text());assert C.sha(p)==meta["checkpoint_sha256"]
    with np.load(p) as z:n=int(z["n"]);t=float(z["t"])
    g=C.Compact(n,work,1);budget=g.budget()
    if not budget["allowed"]:return dict(t=t,status="resource guard",preflight=budget)
    u=g.vector("u");du=g.vector("du");g.load(p,u)
    # First direct C4/R² and orthogonality from actual coefficients, no RHS needed.
    C4=R2=U_R=Lu_R=0.;ell=row["ell"];pi=row["pi"]
    for sl in g.chunks():
        k=g.q[sl];w=g.weight[sl];a=np.sum(abs(u[:,sl])**2,axis=0)*w;pol=k*k-ell*k+pi
        C4+=float(np.sum(k**4*a));R2+=float(np.sum(pol*pol*a));U_R+=float(np.sum(pol*a));Lu_R+=float(np.sum(k*pol*a))
    assert abs(C4-row["C4_algebraic"])<1e-8*max(1.,C4)
    assert abs(R2-row["Rnorm2_algebraic"])<1e-8*max(1.,R2)
    result=dict(t=t,n=n,archive_sha=meta["checkpoint_sha256"],status="direct spectral norms verified",C4_direct=C4,Rnorm2_direct=R2,orth_u_direct=U_R,orth_Lu_direct=Lu_R)
    try:g.rhs_into(u,du)
    except (C.ResourceStop,MemoryError,OSError) as exc:
        result.update(status="native tangent resource guard",detail=str(exc));return result
    inner=N2=energy_transfer=0.
    for sl in g.chunks():
        k=g.q[sl];w=g.weight[sl];a=u[:,sl];N=du[:,sl]+NU*k*a;pol=k*k-ell*k+pi
        ip=np.sum((a.conj()*N).real,axis=0)*w
        inner+=float(np.sum(pol*ip));N2+=float(np.sum(abs(N)**2*w));energy_transfer+=float(np.sum(ip))
    assert abs(inner-row["inner"])<1e-8*max(1.,abs(inner),abs(row["GA"]),abs(row["ellP"]))
    result.update(status="success",inner_direct=inner,native_N_norm2=N2,phase_native=inner/math.sqrt(N2*R2) if N2>0 and R2>0 else None,energy_nonlinear_transfer=energy_transfer,inner_error=inner-row["inner"])
    C.drop(g.phys,flush=True);C.drop(u,flush=True);C.drop(du,flush=True);g.phys=None;del u,du
    for p in Path(work).glob("*.bin"):p.unlink()
    return result
def main(a):
    root=Path(a.root);terminal=json.loads(next(root.rglob("terminal.json")).read_text());raw=terminal["rows"]
    if not raw:out=dict(status="no accepted diagnostics",reason=terminal["reason"])
    else:
        rows=[ortho(x) for x in raw];assert [x["step"] for x in rows]==list(range(len(rows)))
        reg=[x for x in rows if x["status"]=="regular Delta"];out=dict(status="success",reason=terminal["reason"],n=terminal["n"],dt=terminal["dt"],steps=terminal["accepted_steps"],rows=rows,degenerate_count=len(rows)-len(reg),direct_checks=[])
        if reg:
            out.update(first=reg[0],last=reg[-1],negative_inner=sum(x["inner"]<0 for x in reg),positive_inner=sum(x["inner"]>0 for x in reg),min_inner=min(x["inner"] for x in reg),max_inner=max(x["inner"] for x in reg))
        if len(reg)==len(rows):
            keys=["raw_residual","gated_weighted_residual","gated_weighted_positive_residual","gated_weighted_ellP","gated_weighted_GA"]
            I={k:sum((b["t"]-a["t"])*(a[k]+b[k])/2 for a,b in zip(rows,rows[1:])) for k in keys}
            out.update(integrals=I,weighted_identity_residual=I["gated_weighted_GA"]-I["gated_weighted_ellP"]-I["gated_weighted_residual"])
        if a.direct:
            for file in sorted(root.rglob("state_*.npz")):
                with np.load(file) as z:t=float(z["t"])
                row=next(x for x in rows if abs(x["t"]-t)<1e-12)
                if row["status"]=="regular Delta":out["direct_checks"].append(direct(file,row,a.work))
    Path("ortho_spectral_remainder.json").write_text(json.dumps(out,indent=2));print("ORTHO_SPECTRAL_REMAINDER",json.dumps({k:v for k,v in out.items() if k!="rows"}),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--root",required=True);p.add_argument("--work",default="mapped");p.add_argument("--direct",action="store_true");main(p.parse_args())
