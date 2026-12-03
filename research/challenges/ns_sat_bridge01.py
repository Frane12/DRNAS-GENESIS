#!/usr/bin/env python3
"""Exact finite-domain NS/SAT bridge; CORE decides the compiled CNF, not the PDE."""
import argparse, itertools, json, subprocess, sys, hashlib
from pathlib import Path
from fractions import Fraction as F

ROOT=Path(__file__).resolve().parents[2]
VALUES=(-1,0,1,2)
def physics(v):
    a,b,c,d,e,f=v
    # u=(a sin z+d sin y,b sin x+e sin z,c sin y+f sin x), nu=1.
    A=((0,d,a),(b,0,e),(f,c,0))
    w=(c-e,a-f,b-d)
    H=(-(d*b+a*f),-(d*b+e*c),-(a*f+e*c))
    z=sum(x*x for x in w)
    stretch=sum(w[i]*A[i][j]*w[j] for i in range(3) for j in range(3))
    energy=F(sum(x*x for x in v),4)
    diss=2*energy
    # Initial energy advection integrates to zero on the torus.
    return dict(E=energy,D=diss,Edot=-diss,div=sum(A[i][i] for i in range(3)),
        omega2=z,Wdot=2*(stretch-z),pressure=-sum(H[i]*w[i]**2 for i in range(3)),
        pressure_trace=sum(H),poisson=-sum(A[i][j]*A[j][i] for i in range(3) for j in range(3)),
        H=H,nonlinear_work=0)
def independent(v):
    # Independent scalar expansion; pressure Hessian follows from solving
    # Delta p = -2(db cos x cos y + af cos x cos z + ec cos y cos z).
    a,b,c,d,e,f=v
    x,y,z=c-e,a-f,b-d
    sq=x*x+y*y+z*z
    return dict(E=F(a*a+b*b+c*c+d*d+e*e+f*f,4),
      Wdot=2*((d+b)*x*y+(a+f)*x*z+(c+e)*y*z-sq),
      pressure=d*b*(x*x+y*y)+a*f*(x*x+z*z)+e*c*(y*y+z*z),
      poisson=-2*(d*b+a*f+e*c),omega2=sq)
def audit(v):
    p=physics(v);q=independent(v)
    assert all(p[k]==val for k,val in q.items())
    assert p["div"]==0 and p["pressure_trace"]==p["poisson"]
    assert p["Edot"]==-2*p["E"] and p["nonlinear_work"]==0
    return p
QUERIES={
 "local_growth_global_energy_loss":lambda p:p["Wdot"]>0 and p["Edot"]<0,
 "pressure_positive_and_local_growth":lambda p:p["pressure"]>0 and p["Wdot"]>0,
 "pressure_negative_and_local_growth":lambda p:p["pressure"]<0 and p["Wdot"]>0,
 "pressure_zero_and_local_growth":lambda p:p["pressure"]==0 and p["Wdot"]>0,
 "pressure_positive_and_local_decay":lambda p:p["pressure"]>0 and p["Wdot"]<0,
 "kinetic_energy_creation":lambda p:p["Edot"]>0,
 "poisson_violation":lambda p:p["pressure_trace"]!=p["poisson"],
 "nonlinear_energy_creation":lambda p:p["nonlinear_work"]>0,
 "growth_without_vorticity":lambda p:p["omega2"]==0 and p["Wdot"]>0,
}
def bits(v):
    return [int(b) for x in v for b in format(VALUES.index(x),"02b")]
def block(v):
    return " ".join(str(-i if b else i) for i,b in enumerate(bits(v),1))+" 0"
def decode(cert):
    t=cert.read_text().split();assert t[0]=="v"
    a={abs(int(x)):int(x)>0 for x in t[1:] if int(x)!=0}
    assert set(a)==set(range(1,13))
    return tuple(VALUES[2*a[i]+a[i+1]] for i in range(1,13,2))
def serial(p):
    return {k:str(x) if isinstance(x,F) else x for k,x in p.items()}
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--seconds",type=float,default=10)
    parser.add_argument("--core",type=Path,default=ROOT/"runtime/core/run.py")
    parser.add_argument("--compile-only",action="store_true")
    args=parser.parse_args();out=args.out.resolve();out.mkdir(parents=True,exist_ok=False)
    states=[(v,audit(v)) for v in itertools.product(VALUES,repeat=6)]
    assert len(states)==4096 and len(set(tuple(bits(v)) for v,p in states))==4096
    cyclic=audit((2,2,2,0,0,0))
    assert cyclic["Edot"]==-6 and cyclic["Wdot"]==24 and cyclic["pressure"]==0
    rows=[]
    for name,pred in QUERIES.items():
        valid=[v for v,p in states if pred(p)]
        clauses=[block(v) for v,p in states if not pred(p)]
        source=out/(name+".cnf");cert=out/(name+".cert")
        source.write_text("p cnf 12 "+str(len(clauses))+"\n"+"\n".join(clauses)+"\n")
        # Independent check: every assignment maps bijectively to one physical
        # input; every clause forbids exactly the assignment that generated it.
        blocked={tuple(int(k)<0 for k in line.split()[:-1]) for line in clauses}
        assert len(blocked)==len(clauses)
        assert all((tuple(map(bool,bits(v))) not in blocked)==pred(p) for v,p in states)
        row=dict(query=name,scope="finite initial-field family, 4096 exact assignments",
           valid_count=len(valid),cnf_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
           clauses=len(clauses),status="UNKNOWN")
        if not args.compile_only:
            result=subprocess.run([sys.executable,str(args.core.resolve()),str(source),str(cert),
               "--seconds",str(args.seconds),"--audit-seconds","15"],capture_output=True,text=True,timeout=args.seconds+25)
            row["core_output"]=result.stdout;row["core_exit"]=result.returncode
            try: answer=json.loads(result.stdout)
            except ValueError: answer={}
            verdict=answer.get("status","UNKNOWN")
            if result.returncode==0 and verdict=="SAT":
                v=decode(cert);p=audit(v);assert pred(p) and len(valid)>0
                row.update(status="SAT",witness=list(v),physics=serial(p))
            elif result.returncode==0 and verdict=="UNSAT":
                assert not valid
                row.update(status="UNSAT")
            elif verdict not in ("UNKNOWN","TIMEOUT","AUDIT_LIMIT",""):
                raise RuntimeError((name,verdict,result.stderr))
            if cert.exists():row["certificate_sha256"]=hashlib.sha256(cert.read_bytes()).hexdigest()
        rows.append(row);print("NS_SAT_ROW",json.dumps(row),flush=True)
    # This analytic identity is independent of the finite CNF; it is not a
    # solver result, and assumes smooth periodic unforced incompressible flow.
    analytic=dict(statement="dE/dt=-nu*mean(|grad u|^2)<=0",scope="smooth unforced periodic incompressible NS, nu>=0",
       proof="integrate u dot NS; advection and pressure are divergences, periodic boundary terms vanish, viscosity integrates by parts")
    summary=dict(rows=rows,cyclic_witness=serial(cyclic),analytic_energy_identity=analytic,
       universal_blowup=dict(status="UNKNOWN",reason="finite initial-state logic cannot decide a continuum trajectory"),
       scope="No external SAT solver; no SMT or continuum proof; pressure is Hessian contraction weighted by omega squared.",
       registered_nhc_certificate=False)
    (out/"summary.json").write_text(json.dumps(summary,indent=2))
    print("NS_SAT_SUMMARY",json.dumps({s:sum(r["status"]==s for r in rows) for s in ("SAT","UNSAT","UNKNOWN")}),flush=True)
if __name__=="__main__":main()
