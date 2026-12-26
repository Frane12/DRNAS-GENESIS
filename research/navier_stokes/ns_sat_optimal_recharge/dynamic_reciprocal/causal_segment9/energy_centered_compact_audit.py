"""Read-only energy-centered channels on accepted compact trajectory and independent direct moment check."""
import argparse,csv,json,math,shutil
from pathlib import Path
import numpy as np
import compact_evolve as C
NU=C.NU

def centered(x):
    E=x["E"];Z=x["Z"];A=x["A"];B=x["B"];P=x["P"];m=x["m"];V=x["V"];net=x["net"]
    cp=2*(Z/(2*E))*(P/Z-NU*(m-Z/(2*E)));c=Z/(2*E);d=m-c;dp=2*m*net-cp
    av=A*V;gap=Z*d*d;avp=x["A_prime"]*V+A*x["Vprime"];gp=x["Z_prime"]*d*d+2*Z*d*dp
    # Algebraic direct moment check from stored shifted moments (not independent P3).
    P3=A*x["shifted_U"]+2*m*x["P2"]-m*m*P;D4=x["rLr"]+2*m*B-m*m*A
    Bp=2*(P3-NU*D4);direct=Bp-2*c*x["A_prime"]+c*c*x["Z_prime"]-2*cp*(A-c*Z)
    assert abs(direct-avp-gp)<1e-8*max(1.,abs(direct),abs(avp),abs(gp))
    return dict(t=x["t"],step=x.get("step"),c=c,Delta=d,c_prime=cp,Delta_prime=dp,AV=av,ZDelta2=gap,J_E=av+gap,AV_prime=avp,ZDelta2_prime=gp,J_E_prime=avp+gp,direct_algebraic=direct,direct_algebraic_error=direct-avp-gp,
                nuJ_E=NU*(av+gap),nuJ_E_prime=NU*(avp+gp),net=net,C_N=x["C_N"],nuV=x["nuV"],V=V,Vprime=x["Vprime"],chi_native=x.get("chi_native"),m_r=x["m_r"],skew=x["skew"],shifted_U=x["shifted_U"])

def direct_file(file,row,args):
    meta=json.loads(file.with_suffix(".json").read_text());assert C.sha(file)==meta["checkpoint_sha256"]
    with np.load(file) as z:n=int(z["n"]);t=float(z["t"])
    g=C.Compact(n,args.work,1);budget=g.budget()
    if not budget["allowed"]:return dict(t=t,status="resource guard",budget=budget)
    u=g.vector("u");du=g.vector("du");g.load(file,u)
    try:g.rhs_into(u,du)
    except (C.ResourceStop,MemoryError,OSError) as exc:return dict(t=t,status="resource guard",detail=str(exc))
    E=Z=A=B=Zp=Ap=Bp=0.
    for sl in g.chunks():
        ss=np.sum(abs(u[:,sl])**2,axis=0)*g.weight[sl];ip=np.sum((u[:,sl].conj()*du[:,sl]).real,axis=0)*g.weight[sl];q=g.q[sl]
        E+=.5*float(ss.sum());Z+=float(np.sum(q*ss));A+=float(np.sum(q*q*ss));B+=float(np.sum(q*q*q*ss))
        Zp+=2*float(np.sum(q*ip));Ap+=2*float(np.sum(q*q*ip));Bp+=2*float(np.sum(q*q*q*ip))
    c=Z/(2*E);cp=c*(Zp/Z+NU*Z/E)
    direct=Bp-2*c*Ap+c*c*Zp-2*cp*(A-c*Z)
    JE=0.
    for sl in g.chunks():
        ss=np.sum(abs(u[:,sl])**2,axis=0)*g.weight[sl];q=g.q[sl];JE+=float(np.sum(q*(q-c)**2*ss))
    out=dict(t=t,n=n,status="success",archive_sha=meta["checkpoint_sha256"],Bprime_direct=Bp,A_prime_direct=Ap,Z_prime_direct=Zp,c_prime_direct=cp,J_E_direct=JE,J_E_prime_direct=direct,stored_J_E=row["J_E"],stored_J_E_prime=row["J_E_prime"],difference=direct-row["J_E_prime"])
    assert abs(JE-row["J_E"])<1e-8*max(1.,JE) and abs(out["difference"])<1e-8*max(1.,abs(direct))
    C.drop(g.phys,flush=True);C.drop(u,flush=True);C.drop(du,flush=True);g.phys=None;del u,du
    for p in Path(args.work).glob("*.bin"):p.unlink()
    return out

def main(a):
    root=Path(a.root);terminal=json.loads(next(root.rglob("terminal.json")).read_text());raw=terminal["rows"]
    if not raw:
        out=dict(status="no accepted diagnostics",reason=terminal["reason"]);Path("energy_centered_channels.json").write_text(json.dumps(out,indent=2));print("ENERGY_CENTERED_CHANNELS",json.dumps(out));return
    rows=[centered(x) for x in raw];assert [x["step"] for x in rows]==list(range(len(rows))),"requires every accepted compact step"
    keys=["AV_prime","ZDelta2_prime","J_E_prime","C_N","nuV","net"]
    I={k:sum((b["t"]-a["t"])*(a[k]+b[k])/2 for a,b in zip(rows,rows[1:])) for k in keys}
    deltas={k:rows[-1][k]-rows[0][k] for k in ["AV","ZDelta2","J_E"]}
    signs={k:dict(pos=sum(x[k]>0 for x in rows),neg=sum(x[k]<0 for x in rows),zero=sum(x[k]==0 for x in rows),min=min(x[k] for x in rows),max=max(x[k] for x in rows)) for k in keys}
    out=dict(status="success",reason=terminal["reason"],steps=terminal["accepted_steps"],n=terminal["n"],dt=terminal["dt"],first=rows[0],last=rows[-1],integrals=I,deltas=deltas,signs=signs,rows=rows,direct_checks=[])
    if a.direct:
        files=sorted(root.rglob("state_*.npz"))
        for file in list(dict.fromkeys([files[0],files[-1]])):
            with np.load(file) as z:t=float(z["t"])
            row=next(x for x in rows if abs(x["t"]-t)<1e-12)
            out["direct_checks"].append(direct_file(file,row,a))
    Path("energy_centered_channels.json").write_text(json.dumps(out,indent=2));print("ENERGY_CENTERED_CHANNELS",json.dumps({k:v for k,v in out.items() if k!="rows"}),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--root",required=True);p.add_argument("--work",default="mapped");p.add_argument("--direct",action="store_true");main(p.parse_args())
