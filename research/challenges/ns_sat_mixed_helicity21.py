#!/usr/bin/env python3
"""ORCH21: mixed helicity and angular geometry, full signed R3 defect."""
import argparse
import itertools
import json
import sys
from fractions import Fraction as Q
from pathlib import Path
import ns_sat_adaptive_decomposition18 as old
import ns_sat_unknown_frontier19 as frontier
import ns_sat_signed_helical20 as hel

g,lg,require=old.g,old.lg,old.require
ROOT=old.ROOT
SCOPE="R3_MIXED_HELICITY_CONE_SHELLS_CONDITIONAL"
SCHEMA="DRNAS_NS_MIXED_HELICITY21_V1"
DENSITY="SMOOTH_HERMITIAN_CONE_SHELL_L1_LE_1_AXIAL_MARGINAL_CAP"
GRID=frontier.GRID
SPLITS=old.SPLITS
MODES=("sym_generic","signed_radial","signed_angular")

def atom(name,m,axis,s,power,width,angle,H=4):
    return dict(id=name,mass=str(Q(m)),axis=axis,helicity=s,scale=str(Q(2)**power),
        radial_width=str(Q(width)),angular_sine=str(Q(angle)),marginal=str(Q(H)),density=DENSITY)

def target(name,atoms,tail):
    return dict(schema=SCHEMA,scope=SCOPE,nu="1",case=name,atoms=atoms,
        remainder_Xminus1_upper=str(Q(tail)),
        remainder_assumption="REAL_SOLENOIDAL_SCHWARTZ_WITH_GIVEN_NORM_CAP")

def tests():
    tiny=lambda n:Q(1,2**n)
    return [
        target("mixed_collinear_pair",[
            atom("a",4,0,1,0,1,tiny(224)),atom("b",4,0,-1,0,1,tiny(224))],tiny(180)),
        target("mixed_collinear_triple",[
            atom("a",4,0,1,0,1,tiny(256)),atom("b",3,0,-1,0,1,tiny(256)),
            atom("c",2,0,1,0,1,tiny(256))],tiny(180)),
        target("mixed_cross_separated_scales",[
            atom("a",4,0,1,0,1,tiny(224)),atom("b",4,1,-1,128,1,tiny(224))],tiny(180)),
        target("mixed_cross_same_scale",[
            atom("a",4,0,1,0,1,tiny(224)),atom("b",4,1,-1,0,1,tiny(224))],tiny(180)),
        target("mixed_full_angular_narrow_shell",[
            atom("a",4,0,1,0,tiny(224),1,2),atom("b",4,1,-1,0,tiny(224),1,2)],tiny(180)),
        target("same_sign_radial_control",[
            atom("a",4,0,1,0,tiny(224),1,2),atom("b",4,1,1,0,tiny(224),1,2)],tiny(180)),
        target("small_mixed_control",[
            atom("a",Q(1,16),0,1,0,1,1),atom("b",Q(1,32),1,-1,1,1,1)],Q(1,128)),
        target("large_uncertified_tail",[
            atom("a",4,0,1,0,1,tiny(224))],Q(1,2)),
    ]

def parse(t):
    require(t["schema"]==SCHEMA and t["scope"]==SCOPE and t["nu"]=="1"
        and t["remainder_assumption"]=="REAL_SOLENOIDAL_SCHWARTZ_WITH_GIVEN_NORM_CAP",
        "foreign scope or premise")
    tau=Q(t["remainder_Xminus1_upper"])
    require(tau>=0 and 1<=len(t["atoms"])<=6,"invalid remainder or atom count")
    ids=set();atoms=[]
    for r in t["atoms"]:
        m,L,w,d,H=map(Q,(r["mass"],r["scale"],r["radial_width"],r["angular_sine"],r["marginal"]))
        s,n=r["helicity"],r["axis"]
        require(type(s) is int and s in (-1,1) and type(n) is int and n in (0,1,2)
            and 0<m<=32 and L>0 and 0<w<=1 and 0<d<=1 and H>0
            and r["density"]==DENSITY,"foreign cone or shell premise")
        require(all(max(q.numerator.bit_length(),q.denominator.bit_length())<=4096
            for q in (m,L,w,d,H,tau)),"computation budget")
        require(isinstance(r["id"],str) and r["id"] and r["id"] not in ids,"duplicate atom")
        ids.add(r["id"])
        atoms.append(dict(id=r["id"],m=m,L=L,U=L*(1+w),d=d,H=H,s=s,n=n))
    return atoms,tau

def pair(a,b,i,k):
    L,K=a["L"],b["L"];U,V=a["U"],b["U"]
    gap=max(abs(a["s"]*x-b["s"]*y) for x in (L,U) for y in (K,V))
    sep=max(Q(0),L-V,K-U)
    angle=min(Q(1),a["d"]+b["d"]) if a["n"]==b["n"] else Q(1)
    angular=(U+V)*angle/2
    marginal=min(a["H"]/L,b["H"]/K)
    peak=max(L,K);half=Q(1,2)
    def envelope(D):
        def split(j):
            r=peak/Q(2**j)
            return half*min(Q(1),2*r*marginal)+D/r
        value,j=min((split(j),j) for j in SPLITS)
        return min(half,value,D/sep if sep else half),j,value
    signed,j,S=envelope(gap/2)
    combined,l,T=envelope(min(gap/2,angular))
    J=a["m"]*b["m"]*L*K/(L*L+K*K)
    require(0<=combined<=signed<=half,"nonmonotone envelope")
    return dict(i=i,k=k,source=a["id"],receiver=b["id"],
        helicities=[a["s"],b["s"]],axes=[a["n"],b["n"]],
        rate=str(L*L+K*K),J=str(J),signed_gap=str(gap),
        angular_sine_upper=str(angle),angular_numerator=str(angular),
        separation=str(sep),marginal=str(marginal),signed_split_power=j,
        signed_split=str(S),combined_split_power=l,combined_split=str(T),
        factors=dict(sym_generic=str(half),signed_radial=str(signed),signed_angular=str(combined)))

def audit_pair(a,b,i,k,r):
    require((r["i"],r["k"],r["source"],r["receiver"])==(i,k,a["id"],b["id"]),
            "pair identity")
    L,K=a["L"],b["L"];U,V=a["U"],b["U"];ratio=L/K
    same=a["s"]*b["s"]==1
    gap=max(U-K,V-L) if same else U+V
    sep=max(Q(0),max(L,K)-min(U,V))
    angle=Q(1) if a["n"]!=b["n"] else min(Q(1),a["d"]+b["d"])
    D=(U+V)*angle/2
    H=min(a["H"]/L,b["H"]/K);peak=max(L,K)
    J=a["m"]*b["m"]*ratio/(1+ratio**2)
    require(r["helicities"]==[a["s"],b["s"]] and r["axes"]==[a["n"],b["n"]]
        and tuple(Q(r[x]) for x in ("J","rate","signed_gap","angular_sine_upper",
                                    "angular_numerator","separation","marginal"))
        ==(J,L*L+K*K,gap,angle,D,sep,H),"geometry or spectral ledger drift")
    def audit(prefix,numerator):
        def value(j):
            q=Q(2**j)/peak
            return min(Q(1,2),H/q)+numerator*q
        j=r[prefix+"_split_power"];v=Q(r[prefix+"_split"])
        require(j in SPLITS and v==value(j)==min(map(value,SPLITS)),"split replay")
        return min(Q(1,2),v,numerator/sep if sep else Q(1,2))
    s=audit("signed",gap/2);c=audit("combined",min(gap/2,D))
    require(r["factors"]==dict(sym_generic="1/2",signed_radial=str(s),signed_angular=str(c))
        and 0<=c<=s<=Q(1,2),"forged factor")

def matrix(atoms):
    return [pair(a,b,i,k) for i,a in enumerate(atoms) for k,b in enumerate(atoms)]

def audit_matrix(atoms,rows):
    n=len(atoms);require(len(rows)==n*n,"missing ordered pair")
    for i,a in enumerate(atoms):
        for k,b in enumerate(atoms):
            audit_pair(a,b,i,k,rows[i*n+k])

def tables(pairs):
    return {m:[dict(r,factor=r["factors"][m],F=str(Q(r["J"])*Q(r["factors"][m])))
               for r in pairs] for m in MODES}

def exact_modes(out):
    out.mkdir()
    C=hel.C
    def norm2(v):return sum((x*x+y*y for x,y in v),Q(0))
    rows=[];zeros=0
    directions=((1,0),(Q(3,5),Q(4,5)),(0,1),(Q(-3,5),Q(4,5)),(-1,0))
    for (x,y),(R,S),(sa,sb) in itertools.product(directions,((1,1),(1,2),(2,5)),
                                                itertools.product((1,-1),repeat=2)):
        eta=(C(R),C(),C());zeta=(C(S*x),C(S*y),C())
        a=(C(),C(1),C(0,sa));b=(C(-y),C(x),C(0,sb))
        require(hel.dot(a,eta)==hel.dot(b,zeta)==C(),"non-solenoidal mode")
        require(hel.vi(hel.cross(eta,a))==hel.scale(a,sa*R)
            and hel.vi(hel.cross(zeta,b))==hel.scale(b,sb*S),"helicity identity")
        k=hel.vsum(eta,zeta);k2=norm2(k)
        conv=hel.vi(tuple(hel.add(hel.mul(hel.dot(a,zeta),v),hel.mul(hel.dot(b,eta),u))
                         for u,v in zip(a,b)))
        if k2==0:
            require(norm2(conv)==0,"zero output not zero");zeros+=1;continue
        lhs=hel.proj_num(k,conv)
        rhs=hel.scale(hel.proj_num(k,hel.cross(a,b)),sa*R-sb*S)
        require(lhs==rhs,"signed identity")
        # |a|=|b|=sqrt(2); lhs contains the factor |k|^2.
        measured=norm2(lhs)/(16*k2**3)
        exact=Q((sa*R-sb*S)**2)*y*y*(k2+(sa*R+sb*S)**2)/(16*k2*k2)
        require(measured==exact and measured<=Q(1,4),"projected mixed-helicity identity")
        rows.append(dict(cos=str(x),sin=str(y),radii=[R,S],helicities=[sa,sb],
            output_norm_sq=str(k2),normalized_factor_sq=str(measured)))
    g.dump(out/"candidates.json",rows)
    rows=lg.read(out/"candidates.json");decisions=[]
    old.native(out,"mixed_zero",rows,{i for i,r in enumerate(rows,1)
        if r["helicities"][0]!=r["helicities"][1] and Q(r["normalized_factor_sq"])==0},decisions)
    old.native(out,"mixed_nonzero",rows,{i for i,r in enumerate(rows,1)
        if r["helicities"][0]!=r["helicities"][1] and Q(r["normalized_factor_sq"])>0},decisions)
    old.native(out,"violates_half_bound",rows,{i for i,r in enumerate(rows,1)
        if Q(r["normalized_factor_sq"])>Q(1,4)},decisions)
    require([d["status"] for d in decisions]==["SAT","SAT","UNSAT"],"mode control regression")
    g.dump(out/"decisions.json",decisions)
    return dict(nonzero_output_modes=len(rows),zero_output_controls=zeros,
        native_sat=2,native_unsat=1,scope="exact mode algebra, not finite-energy R3 solutions")

def run_case(out,t,seconds):
    out.mkdir()
    g.dump(out/"target.json",t);t=lg.read(out/"target.json")
    atoms,tau=parse(t);n=len(atoms)
    pairs=matrix(atoms);g.dump(out/"pairs.json",pairs);pairs=lg.read(out/"pairs.json")
    audit_matrix(atoms,pairs)
    table=tables(pairs);g.dump(out/"tables.json",table);table=lg.read(out/"tables.json")
    require(table==tables(pairs),"mode table altered")
    saved_scope,saved_grid=old.SCOPE,old.GRID;old.SCOPE,old.GRID=SCOPE,GRID
    try:
        indices=list(itertools.product(MODES,range(2**n),range(len(GRID))))
        rows=[dict(old.candidate(atoms,tau,table[m],mask,p),mode=m) for m,mask,p in indices]
        g.dump(out/"candidates.json",rows);rows=lg.read(out/"candidates.json")
        require(len(rows)==len(indices),"lost catalog")
        valid={m:set() for m in MODES}
        for i,(r,(m,mask,p)) in enumerate(zip(rows,indices),1):
            require(r["mode"]==m,"foreign mode")
            if old.audit_candidate(atoms,tau,table[m],r,mask,p):valid[m].add(i)
        block=len(rows)//3
        require(all(i+block in valid["signed_radial"] for i in valid["sym_generic"])
            and all(i+block in valid["signed_angular"] for i in valid["signed_radial"]),
            "improved bound lost a previous admission")
        decisions=[]
        for m in MODES:old.native(out,m+"_admission",rows,valid[m],decisions)
        gain={i for i in valid["signed_angular"] if i-block not in valid["signed_radial"]}
        old.native(out,"new_angular_admission",rows,gain,decisions)
        chosen=None;row=None;graph=None
        if valid["signed_angular"]:
            score=lambda i:(-Q(rows[i-1]["full_clock"]),Q(rows[i-1]["margin"]),-i)
            best=max(valid["signed_angular"],key=score)
            chosen=old.native(out,"best_clock",rows,{best},decisions)
            require(chosen==best,"native optimum mismatch")
            old.native(out,"strictly_better",rows,{i for i in valid["signed_angular"]
                       if score(i)>score(best)},decisions)
            row=rows[best-1]
        tamper=0
        for bad in (pairs[:-1],[dict(pairs[0],helicities=[0,0])]+pairs[1:],
                    [dict(pairs[0],angular_sine_upper="0")]+pairs[1:],
                    [dict(pairs[0],factors=dict(sym_generic="0",signed_radial="0",signed_angular="0"))]+pairs[1:]):
            try:audit_matrix(atoms,bad)
            except ValueError:tamper+=1
            else:raise ValueError("invalid signed geometry accepted")
        if row is not None:
            for bad in (dict(row,scope=hel.SCOPE),dict(row,epsilon=str(Q(row["epsilon"])+1))):
                try:old.audit_candidate(atoms,tau,table["signed_angular"],bad,row["mask"],row["param"])
                except ValueError:tamper+=1
                else:raise ValueError("foreign scope or lost remainder accepted")
        g.dump(out/"decisions.json",decisions)
        source=dict(target_sha256=lg.sha(out/"target.json"),pair_matrix_sha256=lg.sha(out/"pairs.json"),
            tables_sha256=lg.sha(out/"tables.json"),candidates_sha256=lg.sha(out/"candidates.json"),
            decisions_sha256=lg.sha(out/"decisions.json"),source_revision=lg.git_head(ROOT),
            consumer_sha256=lg.sha(Path(__file__)),selected_index=chosen,
            analytic_premises="explicit Hermitian cone-shell helicity and marginal envelopes; full signed and geometric defect; original remainder")
        if row is not None:
            graph=old.graph(out/"graph",t,row,source,seconds)
            require(graph["entailed"]==5 and graph["unknown"]==2
                and graph["foreign_imports_rejected"]==4 and not graph["failures"]
                and not graph["blocked"],"scoped graph regression")
        result=dict(case=t["case"],scope=SCOPE,atoms=n,ordered_pairs=n*n,candidates=len(rows),
            admissions={m:len(valid[m]) for m in MODES},new_angular_candidates=len(gain),
            selected_atoms=None if row is None else row["kept"],clock=None if row is None else row["full_clock"],
            dyadic_enstrophy_exponent=None if row is None else row["enstrophy_dyadic_exponent"],
            status="ADMITTED_CONDITIONAL" if row is not None else "UNKNOWN_CATALOG",
            native_sat=sum(d["status"]=="SAT" for d in decisions),
            native_unsat=sum(d["status"]=="UNSAT" for d in decisions),
            tamper_controls=tamper,source=source,graph=graph,
            registered_nhc_certificate=False,universal_regularity="UNKNOWN")
        g.dump(out/"summary.json",result);print("NS_ORCH21_CASE",json.dumps(result),flush=True)
        return result
    finally:
        old.SCOPE,old.GRID=saved_scope,saved_grid

def original_unknown(out,seconds):
    # The original descriptors do not prescribe helical signs or phases.
    # Improve their bound only by the universal symmetrized projection cap,
    # never by assigning favorable helicity or replacing the remainder.
    out.mkdir()
    targets={t["case"]:t for t in old.tests()};results=[]
    for name in frontier.NAMES[:2]:
        t=targets[name];p=out/name;p.mkdir()
        parent=old.run_case(p/"parent18",t,seconds)
        require(parent["status"]=="UNKNOWN_CATALOG","parent scope regression")
        atoms,tau=old.parse(t);n=len(atoms)
        source=lg.read(p/"parent18"/"pairs.json");old.audit_matrix(atoms,source)
        pairs=[]
        for i in range(n):
            for j in range(n):
                r=source[i*n+j];q=source[j*n+i]
                require(Q(r["J"])==Q(q["J"]),"asymmetric heat coefficient")
                f=min(Q(1,2),(Q(r["factor"])+Q(q["factor"]))/2)
                pairs.append(dict(r,factor=str(f),F=str(Q(r["J"])*f)))
        g.dump(p/"sym_pairs.json",pairs);pairs=lg.read(p/"sym_pairs.json")
        require(len(pairs)==n*n,"lost pair")
        for i in range(n):
            for j in range(n):
                r=source[i*n+j];q=source[j*n+i];z=pairs[i*n+j]
                f=min(Q(1,2),(Q(r["F"])+Q(q["F"]))/(2*Q(r["J"])))
                require(z==dict(r,factor=str(f),F=str(Q(r["J"])*f)),"symmetrized source drift")
        saved=old.GRID;old.GRID=GRID
        try:
            indices=list(itertools.product(range(2**n),range(len(GRID))))
            rows=[old.candidate(atoms,tau,pairs,mask,param) for mask,param in indices]
            g.dump(p/"candidates.json",rows);rows=lg.read(p/"candidates.json")
            valid={i for i,(r,(m,a)) in enumerate(zip(rows,indices),1)
                   if old.audit_candidate(atoms,tau,pairs,r,m,a)}
            decisions=[];old.native(p,"sym_admission",rows,valid,decisions)
            g.dump(p/"decisions.json",decisions)
            require(not valid,"original envelope limit regression")
            if name=="strong_broad_overlap":
                require(all(Q(pairs[i*n+i]["factor"])==Q(1,2) for i in range(n)),
                        "diagonal obstruction premise")
                diagnostic="same envelope: epsilon<b<1 forces all retained masses >3, F>27/4 and W>9/2"
            else:
                diagnostic="same supplied remainder 1/2 and heat growth J>49/8 block the bootstrap"
            results.append(dict(case=name,status="UNKNOWN_CATALOG",candidates=len(rows),
                native_status=decisions[0]["status"],scope=old.SCOPE,diagnostic=diagnostic,
                parent_summary_sha256=lg.sha(p/"parent18"/"summary.json"),
                sym_pairs_sha256=lg.sha(p/"sym_pairs.json"),decisions_sha256=lg.sha(p/"decisions.json")))
        finally:old.GRID=saved
    g.dump(out/"summary.json",results);return results

def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True);p.add_argument("--seconds",type=float,default=10)
    a=p.parse_args();out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    mode=exact_modes(out/"mode_algebra")
    parents=original_unknown(out/"original_unknown",a.seconds)
    results=[];failures=[];targets=tests()
    for i,t in enumerate(targets):
        try:results.append(run_case(out/("case_%02d"%i),t,a.seconds))
        except (ValueError,RuntimeError,AssertionError,KeyError,ArithmeticError,OSError) as exc:
            failures.append(dict(case=t["case"],reason=type(exc).__name__+": "+str(exc)))
    expected={
        "mixed_collinear_pair":(False,False,True),"mixed_collinear_triple":(False,False,True),
        "mixed_cross_separated_scales":(False,False,True),"mixed_cross_same_scale":(False,False,False),
        "mixed_full_angular_narrow_shell":(False,False,False),"same_sign_radial_control":(False,True,True),
        "small_mixed_control":(True,True,True),"large_uncertified_tail":(False,False,False)}
    by={r["case"]:r for r in results}
    for name,want in expected.items():
        r=by.get(name)
        if not r or tuple(bool(r["admissions"][m]) for m in MODES)!=want:
            failures.append(dict(case=name,reason="expected scoped comparison failed"))
    summary=dict(scope=SCOPE,new_cases=len(targets),completed=len(results),
        original_unknown_preserved=len(parents),original_sym_candidates=sum(r["candidates"] for r in parents),
        exact_mode_checks=mode,candidates=sum(r["candidates"] for r in results),
        ordered_pairs=sum(r["ordered_pairs"] for r in results),
        admitted_cases={m:sum(bool(r["admissions"][m]) for r in results) for m in MODES},
        admitted_candidates={m:sum(r["admissions"][m] for r in results) for m in MODES},
        newly_admitted_angular_cases=sum(not r["admissions"]["signed_radial"] and bool(r["admissions"]["signed_angular"]) for r in results),
        native_sat=sum(r["native_sat"] for r in results),native_unsat=sum(r["native_unsat"] for r in results),
        graph_entailments=sum(r["graph"]["entailed"] for r in results if r["graph"]),
        graph_unknown=sum(r["graph"]["unknown"] for r in results if r["graph"]),failures=failures,
        registered_nhc_certificate=False,universal_regularity="UNKNOWN",
        open_obligation="Control broad same-scale crossed mixed helicity and certify unresolved remainder for actual data without imposing new hypotheses")
    g.dump(out/"summary.json",dict(summary,results=results,original_unknown=parents))
    print("NS_ORCH21_SUMMARY",json.dumps(summary),flush=True)
    if failures:raise RuntimeError("ORCH21 mixed-helicity comparison failed")

if __name__=="__main__":main()
