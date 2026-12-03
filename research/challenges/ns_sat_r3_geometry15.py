#!/usr/bin/env python3
"""Exact compact R3 witnesses and conditional strain-geometric continuation.
No numerical grid or periodic-to-R3 inference. All finite catalog tests
are research-only. The analytic smoothing/scaling proof is documented.
"""
import argparse,json,subprocess,sys
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb
from pathlib import Path
import ns_sat_relation_gate05 as g
import ns_sat_live_graph12 as lg
import ns_sat_proof_chain11 as pc
ROOT=Path(__file__).resolve().parents[2]
R=g.row
BUMP=5
SPEC=((2,(0,1,0),1),(1,(1,0,1),1),(1,(0,1,0),1))
AMP=10000
QGRID=(1,16,256,4096,65536,1048576,16777216)
SCOPE="R3_COMPACT_C3_SOLENOIDAL_INITIAL_FIELDS_FIXED_ENERGY"
def require(t,s):
    if not t:raise ValueError(s)
@lru_cache(None)
def poly(m,d):
    p=[0]*(2*BUMP+m+1)
    for i in range(BUMP+1):p[2*i+m]=(-1)**i*comb(BUMP,i)
    for _ in range(d):p=[i*p[i] for i in range(1,len(p))]
    return tuple(p)
def mul(a,b):
    p=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):p[i+j]+=x*y
    return tuple(p)
@lru_cache(None)
def moment(keys):
    p=(1,)
    for m,d in keys:p=mul(p,poly(m,d))
    return sum((Q(2*c,i+1) for i,c in enumerate(p) if i%2==0 and c),Q(0))
def add(*ps):
    a={}
    for p,s in ps:
        for k,v in p.items():a[k]=a.get(k,0)+s*v
    return {k:v for k,v in a.items() if v}
def deriv(p,i):
    return {k[:i]+((k[i][0],k[i][1]+1),)+k[i+1:]:v for k,v in p.items()}
def curl(u):
    return tuple(add((deriv(u[(i+2)%3],(i+1)%3),1),
                     (deriv(u[(i+1)%3],(i+2)%3),-1)) for i in range(3))
def integ(*ps):
    total=Q(0)
    for terms in product(*(p.items() for p in ps)):
        val=Q(1)
        for _,c in terms:val*=c
        for i in range(3):
            val*=moment(tuple(sorted(k[i] for k,c in terms)))
            if not val:break
        total+=val
    return total
def field(spec):
    A=[{}, {}, {}]
    for i,m,c in spec:
        key=tuple((j,0) for j in m)
        A[i][key]=A[i].get(key,0)+c
    return curl(A)
def stats(spec):
    u=field(spec);w=curl(u)
    grad=[[deriv(u[i],j) for j in range(3)] for i in range(3)]
    S=[[add((grad[i][j],Q(1,2)),(grad[j][i],Q(1,2))) for j in range(3)] for i in range(3)]
    require(not add(*[(grad[i][i],1) for i in range(3)]),"divergence")
    E=sum(integ(p,p) for p in u)/2;Z=sum(integ(p,p) for p in w)/2
    D=sum(integ(deriv(p,j),deriv(p,j)) for p in w for j in range(3))
    P=sum(integ(w[i],w[j],grad[i][j]) for i in range(3) for j in range(3))
    det=(integ(S[0][0],S[1][1],S[2][2])+2*integ(S[0][1],S[0][2],S[1][2])
         -integ(S[0][0],S[1][2],S[1][2])-integ(S[1][1],S[0][2],S[0][2])
         -integ(S[2][2],S[0][1],S[0][1]))
    strain=sum(integ(s,s) for row in S for s in row)
    require(P==-4*det and strain==Z and E>0 and Z>0 and D>0,"Betchov/Parseval check")
    return E,Z,P,D,det
def row(base,q,amplitude=AMP):
    E,Z,P,D,det=base
    # v_q(x)=q^3 amplitude*u(q^2*x); fixed kinetic energy.
    E=amplitude**2*E;Z=amplitude**2*q**4*Z
    P=amplitude**3*q**9*P;D=amplitude**2*q**8*D
    det=amplitude**3*q**9*det
    require(P==-4*det,"scaled determinant drift")
    return dict(q=q,amplitude=amplitude,scope=SCOPE,E=str(E),Z=str(Z),P=str(P),D=str(D),
                det_integral=str(det),Z_dot=str(P-D),
                kappa_required=str(max(Q(0),P-D)/(Z*(1+Z))))
def verify_catalog(rows,base):
    E,Z,P,D,det=base
    require(P>0 and AMP*P>D,"positive base production unavailable")
    require(len(rows)==len(QGRID),"catalog length")
    for r,q in zip(rows,QGRID):
        require(r==row(base,q),"catalog arithmetic drift")
        # Independent normalization check via inverse powers; geometry and
        # orientation retained under positive isotropic scaling.
        require(Q(r["E"])/AMP**2==E and Q(r["Z"])/(AMP**2*q**4)==Z and
                Q(r["P"])/(AMP**3*q**9)==P and Q(r["D"])/(AMP**2*q**8)==D,
                "inverse scaling drift")
        require(Q(r["Z_dot"])==Q(r["P"])-Q(r["D"]),"enstrophy balance")
def native_query(out,label,rows,kappa,seconds):
    pool={i+1 for i,r in enumerate(rows) if Q(r["kappa_required"])>kappa}
    src=out/(label+".cnf");cert=out/(label+".cert")
    src.write_text(lg.encode(len(rows),pool))
    status="SAT" if pool else "UNSAT"
    p=subprocess.run([sys.executable,str(ROOT/"runtime/core/run.py"),str(src),str(cert),
                      "--seconds",str(seconds),"--audit-seconds","15"],text=True,capture_output=True,timeout=seconds+25)
    require(p.returncode==0 and json.loads(p.stdout)["status"]==status,"native selection incomplete")
    v=subprocess.run([sys.executable,str(ROOT/"runtime/core/verify.py"),str(src),str(cert),
                      "10" if pool else "20","--seconds","15"],text=True,capture_output=True,timeout=25)
    require(v.returncode==0 and json.loads(v.stdout)["status"]==status and
            src.read_text()==lg.encode(len(rows),pool),"native replay failed")
    witness=None
    if pool:
        selected=[int(x) for x in cert.read_text().split()[1:] if int(x)>0]
        require(len(selected)==1 and selected[0] in pool,"wrong witness")
        witness=rows[selected[0]-1]
    return dict(kappa=str(kappa),native=status,violations=len(pool),witness=witness,
                verdict="STRICT_COMPACT_INITIAL_VIOLATION" if pool else "NO_VIOLATION_IN_FINITE_CATALOG",
                cnf_sha256=lg.sha(src),certificate_sha256=lg.sha(cert))
def geometry_graph(out,seconds):
    out.mkdir()
    # s=Z, h=upper cap on 2 M Z (M=||lambda2+||infty), z=P,
    # e=D >=0, I=Z', V=G'(1+Z)=(Z')_+.
    # Split the sign of Z' into two exact affine branches. The nonlinear
    # condition h<=kappa Z(1+Z) is represented by an explicit scalar budget
    # P (slot), not inferred from energy. The graph only tests its linear
    # consequences, and is not a continuum compiler.
    sem={"s":"enstrophy Z","h":"geometric production cap 2 M Z",
         "z":"signed production","e":"viscous dissipation","I":"enstrophy derivative",
         "V":"positive surplus","P":"hypothetical feedback budget kappa Z(1+Z)"}
    base=[R(s=1),R(h=1),R(e=1),R(h=1,z=-1),R(P=1)]
    base+=g.eq(I=1,z=-1,e=1)
    # h>=0, P<=h (slot z), Z'=P-D. No bound on h by energy has been assumed.
    scenarios=[
      ("dissipation_dominates", [R(e=1,h=-1)],R(I=-1),"ENTAILED_SCOPED"),
      ("energy_only_no_sign", [],R(I=-1),"UNKNOWN_NOT_ENTAILED"),
      ("positive_branch_budget", [R(I=1),R(P=1,h=-1)]+g.eq(V=1,I=-1),
         R(P=1,V=-1),"ENTAILED_SCOPED"),
      ("nonpositive_branch_budget", [R(I=-1)]+g.eq(V=1),R(P=1,V=-1),"ENTAILED_SCOPED"),
      ("positive_branch_without_geometry_budget", [R(I=1)]+g.eq(V=1,I=-1),
         R(P=1,V=-1),"UNKNOWN_NOT_ENTAILED"),
    ]
    results=[]
    for name,conds,claim,want in scenarios:
        rows=base+conds
        msg={"schema":"DRNAS_NS_GEOMETRY15_AFFINE","scope":"R3_SMOOTH_INTERVAL_CONDITIONAL_STRAIN_CAP",
             "semantics":sem,"node":name,"conditions":pc.canonical_rows(conds),
             "rows":pc.canonical_rows(rows),"claim":pc.canonical_rows([claim])[0],
             "analytic_premise":"P<=2||lambda2+||infty Z; Z'=P-D; conditional only",
             "source_revision":lg.git_head(ROOT),"source_sha256":lg.sha(Path(__file__))}
        c=lg.emit(out,name,msg,rows,claim,want,seconds)
        results.append(dict(query=name,verdict=want,export=c is not None))
    return results
def main():
    a=argparse.ArgumentParser(description=__doc__);a.add_argument("--out",type=Path,required=True)
    a.add_argument("--seconds",type=float,default=10);a=a.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    base=stats(SPEC)
    # Reverse all velocities: E, Z, D even; stretching and det odd.
    rev=stats(tuple((i,m,-c) for i,m,c in SPEC))
    require(rev==(base[0],base[1],-base[2],base[3],-base[4]),"sign reversal")
    rows=[row(base,q) for q in QGRID]
    p=out/"catalog.json"
    g.dump(p,{"potential_spec":SPEC,"bump_power":BUMP,"rows":rows})
    rows=json.loads(p.read_text())["rows"];verify_catalog(rows,base)
    # The analytic lower bound applies to all integer q>=1, not only the
    # catalog: (q AMP P-D)/(AMP^2 Z^2+Z/q^4) after cancelling AMP.
    # For q large enough, q AMP P-D >= q AMP P/2. Then
    # kappa(q)>=q*AMP*P/(2*Z*(1+AMP^2*Z)).
    E,Z,P,D,det=base
    lower_slope=AMP*P/(2*Z*(1+AMP**2*Z))
    require(lower_slope>0,"scaling lower bound")
    for r in rows:
        q=r["q"]
        if q*AMP*P>=2*D:
            require(Q(r["kappa_required"])>=q*lower_slope,"scaling lower bound failure")
    queries=[native_query(out,"violation_%02d"%i,rows,k,a.seconds)
             for i,k in enumerate((Q(0),Q(1,100),Q(1,32),Q(1,8),Q(1),Q(10),Q(100)))]
    relations=geometry_graph(out/"geometry",a.seconds)
    summary=dict(scope=SCOPE,base=dict(zip(("E","Z","P","D","det_integral"),map(str,base))),
        fixed_energy=rows[0]["E"],catalog=len(rows),catalog_sha256=lg.sha(p),
        max_kappa_required=str(max(Q(r["kappa_required"]) for r in rows)),
        positive_asymptotic_lower_slope=str(lower_slope),queries=queries,relations=relations,
        analytic_status="COMPACT_WITNESS_ARITHMETIC_CHECKED_SMOOTHING_AND_SCALING_ARGUMENT_REQUIRES_REVIEW",
        open_obligation="Bound geometry-dependent stretching over all existing smooth intervals for each datum",
        registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    g.dump(out/"summary.json",summary)
    print("NS_ORCH15_SUMMARY",json.dumps(summary),flush=True)
if __name__=="__main__":main()
