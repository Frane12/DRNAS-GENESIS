#!/usr/bin/env python3
"""ORCH20: signed helical cancellation in the full R3 Fourier defect.

New explicit radial-shell classes, not an alteration or admission of the two
original UNKNOWN descriptors. Pair symmetrization is an analytic identity.
"""
import argparse
import itertools
import json
import sys
from fractions import Fraction as Q
from pathlib import Path
import ns_sat_adaptive_decomposition18 as old
import ns_sat_unknown_frontier19 as frontier

g,lg=old.g,old.lg
require=old.require
SCOPE="R3_RADIAL_HELICAL_SHELLS_CONDITIONAL"
SCHEMA="DRNAS_NS_HELICAL_SHELL20_V1"
DENSITY="REAL_RADIAL_SMOOTH_COMPACT_SHELL_L1_LE_1"
GRID=frontier.GRID
SPLITS=old.SPLITS
ROOT=old.ROOT
AXES=((1,0,0),(0,1,0),(0,0,1))

def atom(name,m,p,s,scale,width):
    return dict(id=name,mass=str(Q(m)),axis=list(AXES[p]),helicity=s,
        scale=str(Q(2)**scale),relative_width=str(Q(width)),density=DENSITY)

def target(name,atoms,tail):
    return dict(schema=SCHEMA,scope=SCOPE,nu="1",case=name,atoms=atoms,
        remainder_Xminus1_upper=str(Q(tail)),
        remainder_assumption="REAL_SOLENOIDAL_SCHWARTZ_WITH_GIVEN_NORM_CAP")

def tests():
    tiny=lambda n:Q(1,2**n)
    return [
      target("same_helicity_pair",[
        atom("a",4,0,1,0,tiny(224)),atom("b",4,1,1,0,tiny(224))],tiny(180)),
      target("same_helicity_triple",[
        atom("a",4,0,1,0,tiny(320)),atom("b",4,1,1,0,tiny(320)),
        atom("c",4,2,1,0,tiny(320))],tiny(240)),
      target("separated_helical_shells",[
        atom("a",4,0,1,0,tiny(160)),atom("b",4,1,1,128,tiny(160))],tiny(160)),
      target("opposite_helicity_overlap",[
        atom("a",4,0,1,0,tiny(224)),atom("b",4,1,-1,0,tiny(224))],tiny(180)),
      target("broad_radial_overlap",[
        atom("a",4,0,1,0,Q(1,2)),atom("b",4,1,1,0,Q(1,2))],0),
      target("small_mixed_control",[
        atom("a",Q(1,16),0,1,0,1),atom("b",Q(1,32),1,-1,1,1)],Q(1,128)),
      target("large_uncertified_tail",[
        atom("a",4,2,1,0,tiny(224))],Q(1,2)),
    ]

def parse(t):
    require(t["schema"]==SCHEMA and t["scope"]==SCOPE and t["nu"]=="1"
        and t["remainder_assumption"]=="REAL_SOLENOIDAL_SCHWARTZ_WITH_GIVEN_NORM_CAP",
        "foreign descriptor premises")
    tau=Q(t["remainder_Xminus1_upper"])
    require(tau>=0 and 1<=len(t["atoms"])<=6,"invalid tail or atom count")
    ids=set();atoms=[]
    for r in t["atoms"]:
        name=r["id"]
        require(isinstance(name,str) and name and name not in ids,"duplicate atom")
        ids.add(name)
        m,L,d=map(Q,(r["mass"],r["scale"],r["relative_width"]))
        s=r["helicity"];p=tuple(r["axis"])
        require(0<m<=32 and L>0 and 0<d<=1 and type(s) is int and s in (-1,1)
                and p in AXES and r["density"]==DENSITY,"foreign shell premise")
        require(all(max(q.numerator.bit_length(),q.denominator.bit_length())<=4096
                    for q in (m,L,d,tau)),"computation budget")
        atoms.append(dict(id=name,m=m,L=L,U=L*(1+d),s=s,p=p))
    return atoms,tau

def pair(a,b,i,k):
    L,K=a["L"],b["L"]
    U,V=a["U"],b["U"]
    same=a["s"]==b["s"]
    # Symmetrized integrand = -P(a_hat cross b_hat)(s_b |zeta|-s_a |eta|)/2.
    # Same sign: reverse triangle inequality supplies universal factor 1/2.
    generic=Q(1,2) if same else Q(1)
    signed_gap=max(abs(a["s"]*x-b["s"]*y) for x in (L,U) for y in (K,V))
    separation=max(Q(0),L-V,K-U)
    peak=max(L,K);marginal=Q(1,2*peak)
    def split(j):
        r=peak/Q(2**j)
        return generic*min(Q(1),2*r*marginal)+signed_gap/(2*r)
    best,j=min((split(j),j) for j in SPLITS)
    factor=min(generic,best,signed_gap/(2*separation) if separation else generic)
    rate=L*L+K*K;J=a["m"]*b["m"]*L*K/rate
    require(0<=factor<=1 and J>0,"invalid signed envelope")
    return dict(i=i,k=k,source=a["id"],receiver=b["id"],same_helicity=same,
        rate=str(rate),J=str(J),signed_gap=str(signed_gap),output_lower=str(separation),
        marginal=str(marginal),generic=str(generic),split_power=j,split_bound=str(best),
        factor=str(factor),F=str(J*factor))

def audit_pair(a,b,i,k,r):
    require((r["i"],r["k"],r["source"],r["receiver"])==(i,k,a["id"],b["id"]),
            "pair identity drift")
    L,K=a["L"],b["L"];U,V=a["U"],b["U"]
    same=(a["s"]*b["s"]==1);generic=Q(1,2) if same else Q(1)
    gap=max(U-K,V-L) if same else U+V
    sep=max(Q(0),max(L,K)-min(U,V))
    # For intersecting shells max lower - min upper is nonpositive.
    ratio=L/K
    J=a["m"]*b["m"]*ratio/(1+ratio**2)
    require(r["same_helicity"] is same and Q(r["generic"])==generic
        and Q(r["signed_gap"])==gap and Q(r["output_lower"])==sep
        and Q(r["rate"])==L**2+K**2 and Q(r["J"])==J
        and Q(r["marginal"])==Q(1,2*max(L,K)),"signed envelope premise drift")
    # Independent formula: radius=peak*2^-j, radial marginal event <=2^-j.
    def bound(j):
        return generic/Q(2**j)+gap*Q(2**j)/(2*max(L,K))
    j=r["split_power"]
    require(j in SPLITS and Q(r["split_bound"])==bound(j)
        and bound(j)==min(map(bound,SPLITS)),"split replay")
    f=min(generic,bound(j),gap/(2*sep) if sep else generic)
    require(Q(r["factor"])==f and Q(r["F"])==J*f,"signed pair replay")

def matrix(atoms):
    return [pair(a,b,i,k) for i,a in enumerate(atoms) for k,b in enumerate(atoms)]

def audit_matrix(atoms,pairs):
    n=len(atoms);require(len(pairs)==n*n,"lost ordered interaction")
    for i,a in enumerate(atoms):
        for k,b in enumerate(atoms):
            audit_pair(a,b,i,k,pairs[i*n+k])

def baseline(pairs):
    # Same input, same heat reference, all ordered interactions, but no
    # helical information: generic solenoidal factor 1 for every pair.
    return [dict(r,factor="1",F=r["J"]) for r in pairs]

# Exact Gaussian-rational vector algebra: no floating-point phase inference.
def C(x=0,y=0):return (Q(x),Q(y))
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def neg(a):return (-a[0],-a[1])
def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def sub(a,b):return add(a,neg(b))
def scale(a,k):return tuple(mul(x,C(k)) for x in a)
def vsum(a,b):return tuple(add(x,y) for x,y in zip(a,b))
def dot(a,b):
    v=C()
    for x,y in zip(a,b):v=add(v,mul(x,y))
    return v
def cross(a,b):
    return tuple(sub(mul(a[(i+1)%3],b[(i+2)%3]),mul(a[(i+2)%3],b[(i+1)%3])) for i in range(3))
def vi(a):return tuple(mul(x,C(0,1)) for x in a)
def proj_num(k,v):
    # |k|^2 P_k v; integer/rational exact.
    kk=dot(k,k);kv=dot(k,v)
    return tuple(sub(mul(kk,x),mul(y,kv)) for x,y in zip(v,k))
def vector_repr(a):return [[str(x),str(y)] for x,y in a]

def mode_checks():
    a=(C(),C(1),C(0,1));eta=(C(1),C(),C())
    results=[]
    for radius,s in ((1,1),(1,-1),(2,1)):
        zeta=(C(),C(radius),C());b=(C(0,s),C(),C(1))
        require(dot(a,eta)==dot(b,zeta)==C(),"mode solenoidality")
        require(vi(cross(eta,a))==a and vi(cross(zeta,b))==scale(b,s*radius),
                "curl eigenmode identity")
        k=vsum(eta,zeta)
        lhs=proj_num(k,vi(tuple(add(mul(dot(a,zeta),v),mul(dot(b,eta),u))
                         for u,v in zip(a,b))))
        rhs=scale(proj_num(k,cross(a,b)),1-s*radius)
        require(lhs==rhs,"symmetrized signed curl identity")
        nonzero=any(v!=C() for v in lhs)
        require(nonzero==(s*radius!=1),"exact mode cancellation regression")
        results.append(dict(radius=radius,helicity=s,projected_pair_numerator=vector_repr(lhs),
            nonzero=nonzero,scope="exact mode algebra only, not a whole-space PDE datum"))
    return results

def run_case(out,t,seconds):
    out.mkdir()
    g.dump(out/"target.json",t);t=lg.read(out/"target.json")
    atoms,tau=parse(t);n=len(atoms)
    pairs=matrix(atoms);g.dump(out/"pairs.json",pairs);pairs=lg.read(out/"pairs.json")
    audit_matrix(atoms,pairs)
    generic=baseline(pairs)
    g.dump(out/"generic_pairs.json",generic);generic=lg.read(out/"generic_pairs.json")
    require(len(generic)==len(pairs) and all(
        r==dict(p,factor="1",F=p["J"]) for r,p in zip(generic,pairs)),"baseline changed data")
    # Reuse the existing arithmetic/graph adapter, with an explicit NEW
    # scope and expanded positive Young grid; never import old atom premises.
    saved_scope,saved_grid=old.SCOPE,old.GRID
    old.SCOPE,old.GRID=SCOPE,GRID
    try:
        indices=list(itertools.product(("generic","signed"),range(2**n),range(len(GRID))))
        table={"generic":generic,"signed":pairs}
        rows=[dict(old.candidate(atoms,tau,table[mode],mask,p),mode=mode)
                for mode,mask,p in indices]
        g.dump(out/"candidates.json",rows);rows=lg.read(out/"candidates.json")
        require(len(rows)==len(indices),"lost catalog")
        valid={}
        for i,(r,(mode,mask,p)) in enumerate(zip(rows,indices),1):
            require(r["mode"]==mode,"mode identity")
            if old.audit_candidate(atoms,tau,table[mode],r,mask,p):
                valid[i]=mode
        # The improved envelope cannot lose any baseline admission.
        half=len(rows)//2
        require(all(i+half in valid for i,m in valid.items() if m=="generic"),
                "signed bound degraded baseline")
        coarse={i for i,m in valid.items() if m=="generic"}
        signed={i for i,m in valid.items() if m=="signed"}
        decisions=[]
        old.native(out,"generic_admission",rows,coarse,decisions)
        selected=old.native(out,"signed_admission",rows,signed,decisions)
        gain={i for i in signed if i-half not in coarse}
        old.native(out,"new_signed_admission",rows,gain,decisions)
        chosen=None;row=None;graph=None
        if selected is not None:
            score=lambda i:(-Q(rows[i-1]["full_clock"]),Q(rows[i-1]["margin"]),-i)
            best=max(signed,key=score)
            chosen=old.native(out,"best_signed_clock",rows,{best},decisions)
            require(chosen==best,"native optimum identity")
            old.native(out,"strictly_better_signed",rows,{i for i in signed if score(i)>score(best)},decisions)
            row=rows[best-1]
        tamper=0
        for bad in (pairs[:-1], [dict(pairs[0],factor="0",F="0")]+pairs[1:],
                    [dict(pairs[0],signed_gap="999")]+pairs[1:]):
            try:audit_matrix(atoms,bad)
            except ValueError:tamper+=1
            else:raise ValueError("invalid signed envelope accepted")
        if row is not None:
            for bad in (dict(row,scope=frontier.SCOPE),dict(row,epsilon=str(Q(row["epsilon"])+1))):
                try:old.audit_candidate(atoms,tau,pairs,bad,row["mask"],row["param"])
                except ValueError:tamper+=1
                else:raise ValueError("invalid candidate accepted")
        g.dump(out/"decisions.json",decisions)
        source=dict(target_sha256=lg.sha(out/"target.json"),pair_matrix_sha256=lg.sha(out/"pairs.json"),
            generic_pairs_sha256=lg.sha(out/"generic_pairs.json"),candidates_sha256=lg.sha(out/"candidates.json"),
            decisions_sha256=lg.sha(out/"decisions.json"),source_revision=lg.git_head(ROOT),
            consumer_sha256=lg.sha(Path(__file__)),selected_index=chosen,
            analytic_premises="radial smooth compact densities, Hermitian helicity vectors, complete symmetrized curl defect, original remainder bound")
        if row is not None:
            graph=old.graph(out/"graph",t,row,source,seconds)
            require(graph["entailed"]==5 and graph["unknown"]==2
                and graph["foreign_imports_rejected"]==4 and not graph["failures"]
                and not graph["blocked"],"scoped graph regression")
        result=dict(case=t["case"],scope=SCOPE,atoms=n,ordered_pairs=n*n,
            candidates=len(rows),generic_admitted=len(coarse),signed_admitted=len(signed),
            newly_admitted=len(gain),selected_atoms=None if row is None else row["kept"],
            clock=None if row is None else row["full_clock"],
            dyadic_enstrophy_exponent=None if row is None else row["enstrophy_dyadic_exponent"],
            status="ADMITTED_CONDITIONAL" if row is not None else "UNKNOWN_CATALOG",
            native_sat=sum(d["status"]=="SAT" for d in decisions),
            native_unsat=sum(d["status"]=="UNSAT" for d in decisions),
            tamper_controls=tamper,source=source,graph=graph,
            registered_nhc_certificate=False,universal_regularity="UNKNOWN")
        g.dump(out/"summary.json",result)
        print("NS_ORCH20_CASE",json.dumps(result),flush=True)
        return result
    finally:
        old.SCOPE,old.GRID=saved_scope,saved_grid

def replay_old_unknown(out,seconds):
    out.mkdir()
    targets={t["case"]:t for t in old.tests()}
    rows=[]
    for name in frontier.NAMES[:2]:
        t=targets[name];p=out/name
        parent=old.run_case(p,t,seconds)
        require(parent["status"]=="UNKNOWN_CATALOG","original descriptor regression")
        atoms,tau=old.parse(t)
        pairs=lg.read(p/"pairs.json");old.audit_matrix(atoms,pairs)
        diag=frontier.obstruction(t,atoms,tau,pairs)
        rows.append(dict(case=name,status="UNKNOWN",source=parent["source"],diagnostic=diag,
            parent_summary_sha256=lg.sha(p/"summary.json")))
    g.dump(out/"summary.json",rows)
    return rows

def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--seconds",type=float,default=10)
    a=p.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    witnesses=mode_checks();g.dump(out/"exact_mode_checks.json",witnesses)
    failures=[];results=[];parents=[]
    try:parents=replay_old_unknown(out/"original_unknown",a.seconds)
    except (ValueError,RuntimeError,AssertionError,KeyError,ArithmeticError,OSError) as exc:
        failures.append(dict(case="original_unknown",reason=type(exc).__name__+": "+str(exc)))
    targets=tests()
    for i,t in enumerate(targets):
        try:results.append(run_case(out/("case_%02d"%i),t,a.seconds))
        except (ValueError,RuntimeError,AssertionError,KeyError,ArithmeticError,OSError) as exc:
            failures.append(dict(case=t["case"],reason=type(exc).__name__+": "+str(exc)))
    by={r["case"]:r for r in results}
    expected={"same_helicity_pair":(False,True),"same_helicity_triple":(False,True),
        "separated_helical_shells":(False,True),"opposite_helicity_overlap":(False,False),
        "broad_radial_overlap":(False,False),"small_mixed_control":(True,True),
        "large_uncertified_tail":(False,False)}
    for name,(coarse,improved) in expected.items():
        row=by.get(name,{})
        if not row or (bool(row["generic_admitted"]),bool(row["signed_admitted"]))!=(coarse,improved):
            failures.append(dict(case=name,reason="expected scoped comparison failed"))
    summary=dict(scope=SCOPE,new_cases=len(targets),completed=len(results),
        original_unknown_preserved=len(parents),exact_mode_checks=len(witnesses),
        candidates=sum(r["candidates"] for r in results),
        ordered_pairs=sum(r["ordered_pairs"] for r in results),
        generic_admitted_cases=sum(bool(r["generic_admitted"]) for r in results),
        signed_admitted_cases=sum(bool(r["signed_admitted"]) for r in results),
        newly_admitted_cases=sum(not r["generic_admitted"] and bool(r["signed_admitted"]) for r in results),
        signed_admitted_candidates=sum(r["signed_admitted"] for r in results),
        native_sat=sum(r["native_sat"] for r in results),native_unsat=sum(r["native_unsat"] for r in results),
        graph_entailments=sum(r["graph"]["entailed"] for r in results if r["graph"]),
        graph_unknown=sum(r["graph"]["unknown"] for r in results if r["graph"]),
        failures=failures,registered_nhc_certificate=False,universal_regularity="UNKNOWN",
        open_obligation="Certify signed residuals for actual broad mixed-helicity data and independent remainder decompositions; arbitrary data not covered")
    g.dump(out/"summary.json",dict(summary,results=results,original_unknown=parents))
    print("NS_ORCH20_SUMMARY",json.dumps(summary),flush=True)
    if failures:raise RuntimeError("ORCH20 signed shell regression failed")

if __name__=="__main__":main()
