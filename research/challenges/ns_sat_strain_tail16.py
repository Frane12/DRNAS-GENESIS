#!/usr/bin/env python3
"""ORCH16: exact R3 strain-tail bounds and a conditional energy-clock criterion.

The compact test fields are reconstructed from ORCH15. Cell intervals enclose
all spatial points of the initial fields; they are not time trajectories.
"""
import argparse,json,subprocess,sys
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product,combinations
from math import comb,isqrt
from collections import Counter
from pathlib import Path
import ns_sat_r3_geometry15 as geo
import ns_sat_relation_gate05 as g
import ns_sat_live_graph12 as lg
import ns_sat_proof_chain11 as pc
ROOT=Path(__file__).resolve().parents[2]
R=g.row
require=lg.require
SCOPE="R3_COMPACT_C3_INITIAL_STRAIN_TAIL"
# Dimensionless viscosity 1. Safe Sobolev constant C_S^2 <= 16/3 < 6.
# tail <= 1/12 reserves at least half the enstrophy dissipation.
TAIL_CAP=Q(1,12)
KGRID=(Q(1,200),Q(1,64),Q(1,16),Q(1,2),Q(5),Q(50))
RESOLUTIONS=(4,8)
SCALE=2**24
@lru_cache(maxsize=65536)
def sqrt_interval(x):
    require(x>=0,"negative square root")
    n=isqrt(x.numerator*SCALE*SCALE//x.denominator)
    lo=Q(n,SCALE)
    hi=lo if lo*lo==x else lo+Q(1,SCALE)
    require(lo*lo<=x<=hi*hi,"sqrt enclosure")
    return lo,hi
def imul(a,b):
    v=[x*y for x in a for y in b];return min(v),max(v)
@lru_cache(None)
def bernstein(m,d,n,i):
    p=geo.poly(m,d);degree=len(p)-1
    a=Q(-1)+Q(2*i,n);h=Q(2,n)
    # Exact power basis under x=a+h*t, then power-to-Bernstein transform.
    c=[sum((Q(p[k])*comb(k,j)*a**(k-j)*h**j for k in range(j,degree+1)),Q(0))
       for j in range(degree+1)]
    b=[sum((c[j]*Q(comb(k,j),comb(degree,j)) for j in range(k+1)),Q(0))
       for k in range(degree+1)]
    # Independently reconstruct every power coefficient from finite differences.
    for j in range(degree+1):
        require(c[j]==comb(degree,j)*sum(((-1)**(j-k)*comb(j,k)*b[k] for k in range(j+1)),Q(0)),
                "Bernstein inverse drift")
    return min(b),max(b)
def ibound(p,n,cell):
    lo=hi=Q(0)
    for key,c in p.items():
        term=(Q(c),Q(c))
        for axis,(m,d) in enumerate(key):
            term=imul(term,bernstein(m,d,n,cell[axis]))
        lo+=term[0];hi+=term[1]
    return lo,hi
def eigen_interval(S):
    # For each coordinate plane, restrict S to its 2x2 principal block.
    # Cauchy interlacing: smallest block eigenvalue <= lambda_2 <= largest.
    # Diagonal interval bounds in Loewner order, exact off-diagonal modulus.
    lows=[];highs=[]
    for i,j in combinations(range(3),2):
        a,b=S[i][i];c,d=S[j][j]
        off=max(map(abs,S[i][j]))
        l=(a+c-sqrt_interval((a-c)**2+4*off**2)[1])/2
        h=(b+d+sqrt_interval((b-d)**2+4*off**2)[1])/2
        lows.append(l);highs.append(h)
    lo=max(Q(0),max(lows));hi=max(Q(0),min(highs))
    require(lo<=hi,"inconsistent eigenvalue enclosure")
    return lo,hi
def controls():
    def mat(a):return [[(Q(x),Q(x)) for x in row] for row in a]
    require(eigen_interval(mat([[-2,0,0],[0,1,0],[0,0,1]]))==(Q(1),Q(1)),"two positive eigenvalues")
    require(eigen_interval(mat([[-1,0,0],[0,-1,0],[0,0,2]]))==(Q(0),Q(0)),"negative middle eigenvalue")
    require(eigen_interval(mat([[0,1,0],[1,0,0],[0,0,0]]))==(Q(0),Q(0)),"pure shear")
def make_cells():
    u=geo.field(geo.SPEC)
    grad=[[geo.deriv(u[i],j) for j in range(3)] for i in range(3)]
    S=[[geo.add((grad[i][j],Q(1,2)),(grad[j][i],Q(1,2))) for j in range(3)] for i in range(3)]
    require(not geo.add(*[(S[i][i],1) for i in range(3)]),"strain trace")
    cells={}
    for n in RESOLUTIONS:
        table={}
        for cell in product(range(n),repeat=3):
            M=[[None]*3 for _ in range(3)]
            for i in range(3):
                for j in range(i,3):
                    M[i][j]=M[j][i]=ibound(S[i][j],n,cell)
            lo,hi=eigen_interval(M)
            if n==RESOLUTIONS[-1]:
                parent=tuple(c//2 for c in cell)
                a,b=cells[n//2][parent]
                lo=max(lo,a);hi=min(hi,b)
                require(lo<=hi,"parent/child enclosure mismatch")
            table[cell]=(lo,hi)
        require(len(table)==n**3,"cell coverage")
        cells[n]=table
    return cells
def tail_integral(counts,n,threshold):
    # Exact integration of cell-wise constants; lower and upper bounds
    # cover the whole cube, with zero field outside.
    lo=hi=Q(0);volume=Q(8,n**3)
    for (a,b),count in counts.items():
        x=max(Q(0),a-threshold);y=max(Q(0),b-threshold)
        lo+=count*x*sqrt_interval(x)[0]
        hi+=count*y*sqrt_interval(y)[1]
    require(0<=lo<=hi,"tail integral enclosure")
    return volume*lo,volume*hi
def scaled(base,amp,q):
    E,Z,P,D,det=base
    return amp**2*E,amp**2*q**4*Z,amp**3*q**9*P,amp**2*q**8*D
def candidate(base,cells,amp,q,K):
    E,Z,P,D=scaled(base,amp,q)
    require(Z>0 and D>0 and K>0,"invalid threshold")
    M=K*(1+Z)
    # m_q(x)=amp*q^5*m(q^2*x); J_q^2=(amp*q)^3*J_base^2.
    threshold=M/(amp*q**5);factor=(amp*q)**3
    interval={}
    for n in RESOLUTIONS:
        lo,hi=tail_integral(cells[n],n,threshold)
        interval[n]=(factor*lo**2,factor*hi**2)
    lo,hi=interval[RESOLUTIONS[-1]]
    oldlo,oldhi=interval[RESOLUTIONS[0]]
    require(oldlo<=lo<=hi<=oldhi,"refinement lost enclosure")
    # Independent trace-free moment bound: m^2 <= |S|^2/6 and
    # (x-1)^3/x^4 <= 27/256 for x>=1. Thus J^2 <= 3 Z^2/(1024 M).
    moment_cap=3*Z**2/(1024*M)
    # Independent consequence of production bound P<=2 M Z+6 A D,
    # A=||(m-M)_+||_{3/2}; if P>2 M Z this gives a lower bound for A.
    production_lower=max(Q(0),(P-2*M*Z)/(6*D))**3
    low=max(lo,production_lower);upper=min(hi,moment_cap)
    require(low<=upper,"geometric interval vs exact production/moment bound")
    limit=TAIL_CAP**3
    verdict="ADMITTED_INITIAL_TAIL" if upper<=limit else ("REFUTED_INITIAL_TAIL" if low>limit else "UNKNOWN_INITIAL_TAIL")
    # The direct exact initial jet must respect the conditional inequality.
    if verdict=="ADMITTED_INITIAL_TAIL":
        require(P-D<=2*M*Z-D/2,"conditional dissipation reserve violated")
    return dict(scope=SCOPE,amp=str(amp),q=q,K=str(K),E=str(E),Z=str(Z),P=str(P),D=str(D),M=str(M),
        coarse_cell_lower=str(oldlo),coarse_cell_upper=str(oldhi),
        fine_cell_lower=str(lo),fine_cell_upper=str(hi),moment_upper=str(moment_cap),
        production_lower=str(production_lower),tail_norm_cube_lower=str(low),tail_norm_cube_upper=str(upper),
        verdict=verdict)
def query(out,name,rows,pool,seconds):
    src=out/(name+".cnf");cert=out/(name+".cert")
    src.write_text(lg.encode(len(rows),pool))
    status="SAT" if pool else "UNSAT"
    p=subprocess.run([sys.executable,str(ROOT/"runtime/core/run.py"),str(src),str(cert),
          "--seconds",str(seconds),"--audit-seconds","15"],text=True,capture_output=True,timeout=seconds+25)
    require(p.returncode==0 and json.loads(p.stdout)["status"]==status,"native decision incomplete")
    v=subprocess.run([sys.executable,str(ROOT/"runtime/core/verify.py"),str(src),str(cert),
         "10" if pool else "20","--seconds","15"],text=True,capture_output=True,timeout=25)
    require(v.returncode==0 and json.loads(v.stdout)["status"]==status and
            src.read_text()==lg.encode(len(rows),pool),"native replay failed")
    idx=None
    if pool:
        selected=[int(x) for x in cert.read_text().split()[1:] if int(x)>0]
        require(len(selected)==1 and selected[0] in pool,"wrong candidate")
        idx=selected[0]
    return dict(status=status,selected=idx,eligible=len(pool),cnf_sha256=lg.sha(src),
                certificate_sha256=lg.sha(cert))
def catalog_run(out,base,counts,seconds):
    out.mkdir()
    cases=[(Q(geo.AMP),q) for q in geo.QGRID]+[(Q(1,1024),q) for q in (1,16,256)]
    results=[]
    for idx,(amp,q) in enumerate(cases):
        p=out/("case_%02d"%idx);p.mkdir()
        rows=[candidate(base,counts,amp,q,K) for K in KGRID]
        require(all(Q(r["E"])==amp**2*base[0] for r in rows),"fixed energy drift")
        table=p/"candidates.json";g.dump(table,rows)
        reread=json.loads(table.read_text())
        require(reread==[candidate(base,counts,amp,q,K) for K in KGRID],"tail candidate replay drift")
        yes={i+1 for i,r in enumerate(reread) if r["verdict"]=="ADMITTED_INITIAL_TAIL"}
        no={i+1 for i,r in enumerate(reread) if r["verdict"]=="REFUTED_INITIAL_TAIL"}
        require(not yes.intersection(no),"inconsistent tail decision")
        if yes:
            least=min(yes,key=lambda i:Q(reread[i-1]["K"]))
            best=query(p,"least_certified",reread,{least},seconds)
            better=query(p,"smaller_certified",reread,{i for i in yes if Q(reread[i-1]["K"])<Q(reread[least-1]["K"])},seconds)
            require(best["selected"]==least and better["status"]=="UNSAT","finite certified optimum drift")
            bestK=reread[least-1]["K"]
        else:
            best=query(p,"any_certified",reread,set(),seconds);better=None;bestK=None
        witness=query(p,"refuted_tail",reread,no,seconds)
        result=dict(amp=str(amp),q=q,admitted=len(yes),refuted=len(no),
                    unknown=len(rows)-len(yes)-len(no),least_certified_K=bestK,
                    source_catalog_sha256=lg.sha(table),selection=best,better=better,refutation=witness)
        results.append(result)
        print("NS_ORCH16_CASE",json.dumps(result),flush=True)
    return results

def graph(out,seconds):
    out.mkdir()
    # Pointwise slots: h=2 M Z, z=P_signed, e=D, I=Z', N=tail production cap,
    # P=2K Z(1+Z), V=(Z')_+. Nonlinear definitions are analytic premises.
    base=[R(s=1),R(h=1),R(e=1),R(N=1),R(P=1),R(h=1,N=1,z=-1)]
    base+=g.eq(I=1,z=-1,e=1)
    reserve=[R(e=1,N=-2)]+g.eq(P=1,h=-1)
    semantics={"s":"enstrophy","h":"2 M Z","z":"signed vortex production",
               "e":"enstrophy dissipation D","I":"Z derivative","N":"6 A D",
               "P":"2 K Z(1+Z)","V":"positive surplus"}
    receipts={};results=[]
    def emit(name,rows,claim,expected,scope,sem,parents=()):
        msg={"schema":"DRNAS_NS_STRAIN_TAIL16","node":name,"scope":scope,
             "semantics":sem,"parents":list(parents),"rows":pc.canonical_rows(rows),
             "claim":pc.canonical_rows([claim])[0],
             "source_revision":lg.git_head(ROOT),"source_sha256":lg.sha(Path(__file__)),
             "analytic_premise":"Betchov + Sobolev C^2<=6; tail cap 1/12; M=K(1+Z); unforced nu=1",
             "parent_receipts":{p:lg.sha(out/p/"receipt.json") for p in parents}}
        c=lg.emit(out,name,msg,rows,claim,expected,seconds)
        receipts[name]=(msg,rows,claim,expected)
        results.append(dict(node=name,verdict=expected,export=c is not None,parents=list(parents)))
        return c
    def parent(name):
        m,rows,claim,want=receipts[name]
        require(want=="ENTAILED_SCOPED","nonentailed parent")
        return lg.replay(out,name,m,rows,claim,want)
    scope="R3_EXISTING_SMOOTH_INTERVAL_CONDITIONAL_POINTWISE"
    emit("dissipation_reserve",base+reserve,R(P=1,I=-1,e=Q(-1,2)),"ENTAILED_SCOPED",scope,semantics)
    cap=parent("dissipation_reserve")
    emit("positive_branch",base+reserve+[cap,R(I=1)]+g.eq(V=1,I=-1),
         R(P=1,V=-1),"ENTAILED_SCOPED",scope,semantics,("dissipation_reserve",))
    emit("nonpositive_branch",base+reserve+[cap,R(I=-1)]+g.eq(V=1),
         R(P=1,V=-1),"ENTAILED_SCOPED",scope,semantics,("dissipation_reserve",))
    emit("missing_tail_budget",base+g.eq(P=1,h=-1)+[R(I=1)]+g.eq(V=1,I=-1),
         R(P=1,V=-1),"UNKNOWN_NOT_ENTAILED",scope,semantics)
    # Explicit reviewed analytic transition: sign branches cover every real I;
    # divide by (1+Z)>0 and integrate on the same smooth interval.
    # Do NOT import pointwise affine rows into integral variable slots.
    parent("positive_branch");parent("nonpositive_branch")
    K=Q(1,16)
    sem2={"s":"initial energy E0","h":"final energy E(T)","z":"integral Z",
          "I":"integral positive normalized surplus G","DH":"log enstrophy ratio",
          "K":"fixed 1/16 for this affine graph; generic formula in analytic note"}
    integral=g.eq(s=1,h=-1,z=-2)+[R(s=1),R(h=1),R(z=1),R(I=1),R(I=1,DH=-1)]
    integ_scope="R3_EXISTING_SMOOTH_INTERVAL_CONDITIONAL_ENERGY_CLOCK"
    budget=R(z=2*K,I=-1)
    emit("energy_clock",integral,R(s=Q(1,2),z=-1),"ENTAILED_SCOPED",integ_scope,sem2)
    emit("integrated_feedback",integral+[budget,parent("energy_clock")],
         R(s=K,I=-1),"ENTAILED_SCOPED",integ_scope,sem2,("energy_clock","positive_branch","nonpositive_branch"))
    emit("log_enstrophy_cap",integral+[budget,parent("energy_clock"),parent("integrated_feedback")],
         R(s=K,DH=-1),"ENTAILED_SCOPED",integ_scope,sem2,("energy_clock","integrated_feedback"))
    emit("missing_integrated_budget",integral,R(s=K,DH=-1),"UNKNOWN_NOT_ENTAILED",integ_scope,sem2)
    m,rows,claim,want=receipts["log_enstrophy_cap"]
    rejected=0
    for bad in (dict(m,scope="T3"),dict(m,analytic_premise="energy alone"),dict(m,parent_receipts={})):
        try:lg.replay(out,"log_enstrophy_cap",bad,rows,claim,want)
        except ValueError:rejected+=1
        else:raise ValueError("foreign or weakened premise admitted")
    return results,rejected
def main():
    a=argparse.ArgumentParser(description=__doc__);a.add_argument("--out",type=Path,required=True)
    a.add_argument("--seconds",type=float,default=10);a=a.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    controls()
    base=geo.stats(geo.SPEC)
    require(base[2]>0 and base[2]==-4*base[4],"ORCH15 source mismatch")
    cells=make_cells()
    # All cells are continuous interval enclosures, not sample points.
    cellfile=out/"cell_bounds.json"
    serial={str(n):[{"cell":list(c),"lower":str(v[0]),"upper":str(v[1])} for c,v in table.items()] for n,table in cells.items()}
    g.dump(cellfile,serial)
    archived=json.loads(cellfile.read_text())
    require(archived==serial,"cell ledger drift")
    counts={n:Counter({}) for n in RESOLUTIONS}
    for n in RESOLUTIONS:
        counts[n].update((Q(r["lower"]),Q(r["upper"])) for r in archived[str(n)])
        require(sum(counts[n].values())==n**3,"archived cover")
    results=catalog_run(out/"catalog",base,counts,a.seconds)
    relations,rejected=graph(out/"graph",a.seconds)
    summary=dict(scope=SCOPE,cases=len(results),candidates=len(results)*len(KGRID),
        cells={str(n):len(t) for n,t in cells.items()},cell_archive_sha256=lg.sha(cellfile),
        admitted=sum(r["admitted"] for r in results),refuted=sum(r["refuted"] for r in results),
        unknown=sum(r["unknown"] for r in results),case_results=results,
        relations=relations,foreign_imports_rejected=rejected,eigenvalue_controls=3,
        open_obligation="For each admissible R3 datum, prove a finite K independent of endpoint such that excess strain tail norm <= nu/12 on every existing smooth interval, or develop another sufficient criterion",
        time_uniform_tail="UNKNOWN",registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    g.dump(out/"summary.json",summary)
    print("NS_ORCH16_SUMMARY",json.dumps(summary),flush=True)
if __name__=="__main__":main()
