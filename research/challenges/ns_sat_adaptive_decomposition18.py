#!/usr/bin/env python3
"""ORCH18: adaptive subset selection for explicit R3 Fourier atom decompositions.

No opaque datum verification. The supplied Hermitian atom envelopes and
remainder norm cap are analytic hypotheses, not certified by a SAT model.
"""
import argparse,itertools,json,sys
from fractions import Fraction as Q
from math import ceil
from pathlib import Path
import ns_sat_relation_gate05 as g
import ns_sat_proof_chain11 as pc
import ns_sat_live_graph12 as lg
import ns_sat_r3_cover07 as core
ROOT=Path(__file__).resolve().parents[2]
SCOPE="R3_EXPLICIT_HERMITIAN_PROJECTED_ATOMS_CONDITIONAL"
SCHEMA="DRNAS_NS_FOURIER_DECOMPOSITION18_V1"
DENSITY="SMOOTH_HERMITIAN_MASS_LE_1_AXIAL_MARGINAL_CAP"
R=g.row
require=lg.require
GRID=core.GRID
AXES=((1,0,0),(0,1,0),(0,0,1))
FRAMES=(
    ((1,0,0),(0,0,1),(0,1,0)),
    (("3/5","4/5",0),(0,0,1),("-4/5","3/5",0)),
    ((0,0,1),(1,0,0),(0,1,0)),
    ((0,"3/5","4/5"),(1,0,0),(0,"-4/5","3/5")),
    (("7/9","-4/9","-4/9"),("-4/9","1/9","-8/9"),("-4/9","-8/9","1/9")),
    (("3/5","4/5",0),("-4/5","3/5",0),(0,0,1)),
)
SPLITS=(0,1,2,3)+tuple(range(4,513,4))

def dot(a,b):
    return sum((x*y for x,y in zip(a,b)),Q(0))

def atom(name,m,frame,scale_power,width_power,H=2):
    return dict(id=name,mass=str(Q(m)),frame=[list(map(str,v)) for v in FRAMES[frame]],
        scale=str(2**scale_power),width=str(Q(1,2**width_power)),marginal=str(Q(H)),density=DENSITY)

def target(name,atoms,tail="0"):
    return dict(schema=SCHEMA,scope=SCOPE,case=name,nu="1",atoms=atoms,
                remainder_Xminus1_upper=str(Q(tail)),
                remainder_assumption="REAL_SOLENOIDAL_SCHWARTZ_WITH_GIVEN_NORM_CAP")

def tests():
    return [
      target("small_broad_mixed",[
        atom("a","1/32",0,0,0),atom("b","1/64",4,1,1),
        atom("c","1/64",3,2,0)],"1/256"),
      target("oblique_shared_polarization",[
        atom("a","4",0,0,256),atom("b","4",1,0,256)],Q(1,2**160)),
      target("oblique_three_scales",[
        atom("a","4",0,0,256),atom("b","3",3,256,256),
        atom("c","2",4,512,256)],Q(1,2**128)),
      target("selective_broad_dust",[
        atom("core","4",0,0,96),atom("dust1",Q(1,2**20),2,0,1),
        atom("dust2",Q(1,2**20),4,0,1)],Q(1,2**32)),
      target("double_transverse_polarization",[
        atom("a","2",1,0,192),atom("b","3",5,0,192)],Q(1,2**100)),
      target("strong_broad_overlap",[
        atom("a","4",0,0,1),atom("b","4",2,0,1),atom("c","4",4,0,1)]),
      target("unresolved_remainder",[
        atom("a","4",1,0,256)],"1/2"),
      target("strict_boundary_control",[],"1/4"),
    ]

def parse(t):
    require(t["schema"]==SCHEMA and t["scope"]==SCOPE and t["nu"]=="1"
            and t["remainder_assumption"]=="REAL_SOLENOIDAL_SCHWARTZ_WITH_GIVEN_NORM_CAP",
            "foreign target premises")
    require(isinstance(t["case"],str) and t["case"] and
            len(t["case"])<=80 and all(c.isalnum() or c in "_-" for c in t["case"]),
            "invalid case identifier")
    tau=Q(t["remainder_Xminus1_upper"]);require(tau>=0,"negative remainder")
    require(len(t["atoms"])<=6,"finite descriptor budget exceeded")
    ids=set();atoms=[]
    for z in t["atoms"]:
        name=z["id"]
        require(isinstance(name,str) and name and name not in ids,"duplicate atom")
        ids.add(name)
        f=tuple(tuple(map(Q,v)) for v in z["frame"])
        require(len(f)==3 and all(len(v)==3 for v in f) and
                all(dot(f[i],f[j])==int(i==j) for i in range(3) for j in range(3)),
                "nonorthonormal rational frame")
        m,L,d,H=map(Q,(z["mass"],z["scale"],z["width"],z["marginal"]))
        require(0<m<=32 and L>0 and 0<d<=1 and H>0 and z["density"]==DENSITY,
                "invalid atom mass/support/marginal")
        # Computation budget, not a mathematical restriction on other data.
        for value in (m,L,d,H,*f[0],*f[1],*f[2]):
            require(max(value.numerator.bit_length(),value.denominator.bit_length())<=4096,
                    "descriptor rational exceeds computation budget")
        atoms.append(dict(id=name,m=m,L=L,d=d,H=H,n=f[0],p=f[1],q=f[2]))
    return atoms,tau

def extent(a,e):
    return a["L"]*(abs(dot(a["n"],e))/2+
                    a["d"]*(abs(dot(a["p"],e))+abs(dot(a["q"],e))))

def pair(a,b,i,k):
    Li,Lk=a["L"],b["L"]
    # P_eta p_i has norm <=1 and differs from p_i by <=delta_i.
    D=min(3*Lk,Lk*(2*abs(dot(a["p"],b["n"]))+
             b["d"]*(abs(dot(a["p"],b["p"]))+abs(dot(a["p"],b["q"])))+3*a["d"]))
    directions=tuple(tuple(map(Q,e)) for e in AXES)+(a["n"],a["p"],a["q"],b["n"],b["p"],b["q"])
    sign_bounds=[]
    for sign in (-1,1):
        sign_bounds.append(max([Q(0)]+[
            Q(3,2)*abs(Li*dot(a["n"],e)+sign*Lk*dot(b["n"],e))-extent(a,e)-extent(b,e)
            for e in directions]))
    sep=min(sign_bounds)
    marginal=min(a["H"]/Li,b["H"]/Lk)
    peak=max(Li,Lk)
    opts=[]
    for j in SPLITS:
        r=peak/Q(2**j)
        cap=D/r+min(Q(1),2*r*marginal)
        opts.append((cap,j,r))
    split,j,r=min(opts)
    factor=min(Q(1),split,D/sep if sep>0 else Q(1))
    # Every ordered pair is included, including diagonal and low outputs.
    rate=Li**2+Lk**2
    J=a["m"]*b["m"]*Li*Lk/rate
    require(0<=factor<=1 and J>0,"invalid pair envelope")
    return dict(i=i,k=k,source=a["id"],receiver=b["id"],rate=str(rate),J=str(J),dot_upper=str(D),
                output_lower=str(sep),sign_output_lowers=list(map(str,sign_bounds)),
                marginal_cap=str(marginal),split_power=j,split_radius=str(r),
                split_factor=str(split),factor=str(factor),F=str(J*factor))

def audit_pair(a,b,i,k,r):
    require((r["i"],r["k"],r["source"],r["receiver"])==(i,k,a["id"],b["id"]),
            "pair identity drift")
    Li,Lk=a["L"],b["L"]
    ratio=Li/Lk
    J=a["m"]*b["m"]*ratio/(1+ratio**2)
    require(Q(r["J"])==J and Q(r["rate"])==Li**2+Lk**2,"heat integral replay")
    # Independent dot arithmetic, expressed in receiver-frame coordinates.
    p=a["p"];coords=[abs(sum((x*y for x,y in zip(p,b[key])),Q(0))) for key in ("n","p","q")]
    D=Lk*min(Q(3),2*coords[0]+b["d"]*(coords[1]+coords[2])+3*a["d"])
    require(Q(r["dot_upper"])==D,"polarization bound replay")
    directions=tuple(tuple(map(Q,e)) for e in AXES)+(a["n"],a["p"],a["q"],b["n"],b["p"],b["q"])
    ls=[]
    for sign in (-1,1):
        ds=[]
        for e in directions:
            require(dot(e,e)==1,"nonunit test axis")
            # Sum projected intervals directly, accounting for negative box.
            proj=[]
            for obj,s in ((a,1),(b,sign)):
                x=s*obj["L"]*dot(obj["n"],e)
                d=obj["L"]*obj["d"]*(abs(dot(obj["p"],e))+abs(dot(obj["q"],e)))
                proj.append((min(x,2*x)-d,max(x,2*x)+d))
            lo=proj[0][0]+proj[1][0];hi=proj[0][1]+proj[1][1]
            ds.append(max(Q(0),lo,-hi))
        ls.append(max(ds))
    sep=min(ls)
    require(list(map(Q,r["sign_output_lowers"]))==ls and Q(r["output_lower"])==sep,"support lower replay")
    H=min(a["H"]/Li,b["H"]/Lk);peak=max(Li,Lk)
    j=r["split_power"];require(j in SPLITS and Q(r["split_radius"])==peak/Q(2**j),"split radius")
    def bound(j):
        s=Q(2**j)/peak
        return D*s+min(Q(1),2*H/s)
    split=bound(j)
    require(Q(r["marginal_cap"])==H and Q(r["split_factor"])==split and
            split==min(map(bound,SPLITS)),"marginal bound replay")
    factor=min(Q(1),split,D/sep if sep else Q(1))
    require(Q(r["factor"])==factor and Q(r["F"])==J*factor,"full pair replay")

def matrix(atoms):
    return [pair(a,b,i,k) for i,a in enumerate(atoms) for k,b in enumerate(atoms)]

def audit_matrix(atoms,rows):
    n=len(atoms);require(len(rows)==n*n,"incomplete ordered pair matrix")
    for i,a in enumerate(atoms):
        for k,b in enumerate(atoms):
            audit_pair(a,b,i,k,rows[i*n+k])

def candidate(atoms,tau,pairs,mask,param):
    n=len(atoms);require(0<=mask<2**n and 0<=param<len(GRID),"invalid catalog index")
    keep=[i for i in range(n) if mask&(1<<i)]
    omitted=[i for i in range(n) if i not in keep]
    eps=tau+sum((atoms[i]["m"] for i in omitted),Q(0))
    V=sum((atoms[i]["m"] for i in keep),Q(0))
    rows=[pairs[i*n+k] for i in keep for k in keep]
    J=sum((Q(r["J"]) for r in rows),Q(0))
    F=sum((Q(r["F"]) for r in rows),Q(0))
    b,a=GRID[param];c=1-a-b
    require(a>0 and b>0 and c>0,"nonpositive dissipation")
    power=ceil(100*J/(69*a))
    base=dict(scope=SCOPE,mask=mask,param=param,kept=[atoms[i]["id"] for i in keep],
              omitted=[atoms[i]["id"] for i in omitted],epsilon=str(eps),J=str(J),F=str(F),
              reference_clock=str(V),a=str(a),b=str(b),dissipation=str(c),power=power)
    if power>4096:
        return dict(base,verdict="UNKNOWN_COMPUTATION_BUDGET",admissible=False)
    B=2**power
    # Same time weighting as ORCH10, but recalculated for this exact subset.
    weighted=[]
    for r in rows:
        H=Q(5,8)/a*sum((Q(q["J"]) for q in rows if Q(q["rate"])>=Q(r["rate"])),Q(0))
        weight=Q(2,3)+Q(1,3)/(1+H+H**2/2)
        weighted.append(dict(i=r["i"],k=r["k"],H=str(H),weight=str(weight),
                             weighted=str(Q(r["F"])*weight)))
    W=sum((Q(r["weighted"]) for r in weighted),Q(0))
    Xstar=B*(eps+W);margin=b-Xstar;valid=margin>0
    require(0<=W<=F,"weighted residual drift")
    Yw=Xstar/c;Yu=(eps+F+(J/a)*Xstar)/c
    Y=min(Yw,Yu);clock=V+Y
    return dict(base,B=str(B),W=str(W),Xstar=str(Xstar),margin=str(margin),
                weighted_pairs=weighted,error_clock=str(Y) if valid else None,
                full_clock=str(clock) if valid else None,
                enstrophy_dyadic_exponent=ceil(3*clock) if valid else None,
                verdict="ADMITTED_CONDITIONAL" if valid else "UNKNOWN_SUFFICIENT_BOUND",
                admissible=valid)

def audit_candidate(atoms,tau,pairs,r,mask,param):
    n=len(atoms)
    require(r["scope"]==SCOPE and (r["mask"],r["param"])==(mask,param),"foreign candidate")
    keep=[i for i in range(n) if (mask>>i)&1]
    require(r["kept"]==[atoms[i]["id"] for i in keep] and
            r["omitted"]==[atoms[i]["id"] for i in range(n) if i not in keep],"lost input atom")
    V=sum((atoms[i]["m"] for i in keep),Q(0))
    eps=tau+sum((a["m"] for a in atoms),Q(0))-V
    require((Q(r["epsilon"]),Q(r["reference_clock"]))==(eps,V),"remainder or reference drift")
    b,a=GRID[param];c=1-a-b
    require((Q(r["a"]),Q(r["b"]),Q(r["dissipation"]))==(a,b,c) and c>0,"bootstrap parameters")
    ids={(i,k) for i in keep for k in keep}
    rows=[z for z in pairs if (z["i"],z["k"]) in ids]
    require(len(rows)==len(ids),"incomplete subset pair matrix")
    J=sum((Q(z["J"]) for z in rows),Q(0));F=sum((Q(z["F"]) for z in rows),Q(0))
    require((Q(r["J"]),Q(r["F"]))==(J,F),"candidate ledger sum")
    power=r["power"]
    require(type(power) is int and power>=0 and 69*a*(power-1)<100*J<=69*a*power,
            "exponential rounding")
    if power>4096:
        require(r["verdict"]=="UNKNOWN_COMPUTATION_BUDGET" and r["admissible"] is False,
                "unsupported exponent promoted")
        return False
    B=2**power;require(Q(r["B"])==B,"exponential cap")
    ledger=r["weighted_pairs"]
    require([(z["i"],z["k"]) for z in ledger]==[(z["i"],z["k"]) for z in rows],"weighted pair identity")
    W=Q(0)
    for pair,z in zip(rows,ledger):
        H=Q(5,8)*sum((Q(p["J"]) for p in rows if Q(p["rate"])>=Q(pair["rate"])),Q(0))/a
        den=2+2*H+H*H;w=(2*den+2)/(3*den)
        require((Q(z["H"]),Q(z["weight"]),Q(z["weighted"]))==(H,w,Q(pair["F"])*w),
                "weighted term replay")
        W+=Q(pair["F"])*w
    Xstar=B*(eps+W);margin=b-Xstar;valid=margin>0
    require((Q(r["W"]),Q(r["Xstar"]),Q(r["margin"]))==(W,Xstar,margin)
            and 0<=W<=F and r["admissible"] is valid,"strict bound replay")
    require(r["verdict"]==("ADMITTED_CONDITIONAL" if valid else "UNKNOWN_SUFFICIENT_BOUND"),
            "catalog status drift")
    if valid:
        Y=min(Xstar,eps+F+J/a*Xstar)/c;L=V+Y
        require((Q(r["error_clock"]),Q(r["full_clock"]),r["enstrophy_dyadic_exponent"])==
                (Y,L,ceil(3*L)),"dynamic clock replay")
        require(Y<b/c,"strict continuation reserve")
    else:
        require(r["error_clock"] is None and r["full_clock"] is None and
                r["enstrophy_dyadic_exponent"] is None,"failed bound exported")
    return valid

def native(out,tag,rows,pool,decisions):
    receipt=core.native(out,tag,rows,set(pool),"SAT" if pool else "UNSAT")
    decisions.append(dict(tag=tag,**receipt))
    return receipt.get("selected")

def graph(out,t,row,source,seconds):
    out.mkdir()
    eps,W,b,B,c,Y,V,L,F,J,a,Xstar=map(Q,[row[k] for k in (
      "epsilon","W","b","B","dissipation","error_clock","reference_clock","full_clock","F","J","a","Xstar")])
    sem={"s":"initial Xminus1 error","h":"weighted defect integral","z":"strict margin",
         "I":"error X1 integral","V":"reference X1 integral","P":"full X1 integral",
         "N":"integral K(t) Z(t)","net":"positive normalized enstrophy surplus",
         "DH":"log enstrophy ratio"}
    common=g.eq(z=1,s=B,h=B,constant=-b)+[R(**{key:1}) for key in
              ("s","h","I","V","P","N","net")]
    common += [R(h=-1,constant=W),R(V=-1,constant=V),
         R(I=1,V=1,P=-1),R(P=1,N=-1),R(N=2,net=-1),R(net=1,DH=-1)]
    tail=[R(s=-1,constant=eps)]
    diss=[R(s=B,h=B,I=-c),R(I=-c,constant=eps+F+J/a*Xstar)]
    bases={"full":common+tail+diss,"without_tail":common+diss,"without_diss":common+tail}
    nodes=[
      ("strict_margin","full",(),R(True,z=1),"ENTAILED_SCOPED"),
      ("error_clock","full",("strict_margin",),R(I=-1,constant=Y),"ENTAILED_SCOPED"),
      ("full_clock","full",("error_clock",),R(P=-1,constant=L),"ENTAILED_SCOPED"),
      ("dynamic_clock","full",("full_clock",),R(N=-1,constant=L),"ENTAILED_SCOPED"),
      ("log_enstrophy_cap","full",("dynamic_clock",),R(DH=-1,constant=2*L),"ENTAILED_SCOPED"),
      ("missing_initial_remainder_cap","without_tail",(),R(True,z=1),"UNKNOWN_NOT_ENTAILED"),
      ("missing_dissipation_clock","without_diss",(),R(I=-1,constant=Y),"UNKNOWN_NOT_ENTAILED"),
    ]
    receipts={};results=[];failures=[];blocked=[]
    for name,mode,parents,claim,expected in nodes:
        if any(p not in receipts or receipts[p][3]!="ENTAILED_SCOPED" for p in parents):
            blocked.append(name);continue
        try:
            rows=list(bases[mode])
            for parent in parents:
                pm,pr,pclaim,pwant=receipts[parent]
                rows.append(lg.replay(out,parent,pm,pr,pclaim,pwant))
            msg=dict(schema="DRNAS_NS_DECOMPOSITION18_PROOF",scope=SCOPE,case=t["case"],
                node=name,premises=mode,semantics=sem,source=source,selected=row,
                parents=list(parents),parent_receipts={p:lg.sha(out/p/"receipt.json") for p in parents},
                analytical_bridge="explicit Fourier atom envelopes, full retained defect, all omitted mass plus remainder; ORCH17 weighted integral and dynamic threshold",
                revision=lg.git_head(ROOT),consumer_sha256=lg.sha(Path(__file__)),
                rows=pc.canonical_rows(rows),claim=pc.canonical_rows([claim])[0])
            result=lg.emit(out,name,msg,rows,claim,expected,seconds)
            receipts[name]=(msg,rows,claim,expected)
            results.append(dict(node=name,verdict=expected,export=result is not None))
        except (ValueError,RuntimeError,AssertionError,KeyError,OSError) as exc:
            failures.append(dict(node=name,reason=str(exc)))
    rejected=0
    if "log_enstrophy_cap" in receipts:
        msg,rows,claim,want=receipts["log_enstrophy_cap"]
        for bad in (dict(msg,scope="T3"),dict(msg,premises="without_tail"),
                    dict(msg,parent_receipts={}),dict(msg,case="foreign")):
            try:lg.replay(out,"log_enstrophy_cap",bad,rows,claim,want)
            except ValueError:rejected+=1
            else:raise ValueError("foreign source accepted")
    return dict(relations=results,entailed=sum(r["export"] for r in results),
        unknown=sum(r["verdict"]=="UNKNOWN_NOT_ENTAILED" for r in results),
        failures=failures,blocked=blocked,foreign_imports_rejected=rejected)

def run_case(out,t,seconds):
    out.mkdir()
    g.dump(out/"target.json",t);t=lg.read(out/"target.json")
    atoms,tau=parse(t);n=len(atoms)
    pairs=matrix(atoms);g.dump(out/"pairs.json",pairs);pairs=lg.read(out/"pairs.json")
    audit_matrix(atoms,pairs)
    indices=list(itertools.product(range(2**n),range(len(GRID))))
    rows=[candidate(atoms,tau,pairs,*i) for i in indices]
    g.dump(out/"candidates.json",rows);rows=lg.read(out/"candidates.json")
    valid={i+1 for i,(r,ind) in enumerate(zip(rows,indices)) if audit_candidate(atoms,tau,pairs,r,*ind)}
    require(len(rows)==len(indices),"candidate count")
    decisions=[]
    full={i for i in valid if rows[i-1]["mask"]==2**n-1}
    empty={i for i in valid if rows[i-1]["mask"]==0}
    native(out,"full_reference",rows,full,decisions)
    native(out,"empty_reference",rows,empty,decisions)
    chosen=native(out,"any_admitted",rows,valid,decisions)
    result=None;graph_result=None;tamper=0
    if chosen is not None:
        score=lambda i:(-Q(rows[i-1]["full_clock"]),Q(rows[i-1]["margin"]),-len(rows[i-1]["kept"]),-i)
        for step in range(len(rows)):
            better={i for i in valid if score(i)>score(chosen)}
            if not better:break
            ordered=sorted(better,key=score)
            tier={i for i in better if score(i)>=score(ordered[len(ordered)//2])}
            chosen=native(out,"improve_%02d"%step,rows,tier,decisions)
        else:raise RuntimeError("finite search did not terminate")
        require(score(chosen)==max(map(score,valid)),"finite clock optimum drift")
        native(out,"strictly_better",rows,{i for i in valid if score(i)>score(chosen)},decisions)
        result=rows[chosen-1]
        for bad in (dict(result,scope="T3"),dict(result,epsilon=str(Q(result["epsilon"])+1)),
                    dict(result,omitted=result["omitted"]+["missing"]),dict(result,admissible=False)):
            try:audit_candidate(atoms,tau,pairs,bad,result["mask"],result["param"])
            except ValueError:tamper+=1
            else:raise ValueError("tampered candidate admitted")
    if pairs:
        try:audit_matrix(atoms,pairs[:-1])
        except ValueError:tamper+=1
        else:raise ValueError("omitted ordered interaction accepted")
    g.dump(out/"decisions.json",decisions)
    source=dict(target_sha256=lg.sha(out/"target.json"),pair_matrix_sha256=lg.sha(out/"pairs.json"),
                candidates_sha256=lg.sha(out/"candidates.json"),decisions_sha256=lg.sha(out/"decisions.json"),
                selected_index=chosen,source_revision=lg.git_head(ROOT))
    if result is not None:
        graph_result=graph(out/"graph",t,result,source,seconds)
    status="ADMITTED_CONDITIONAL" if result is not None else "UNKNOWN_CATALOG"
    summary=dict(case=t["case"],scope=SCOPE,atoms=n,ordered_pairs=n*n,candidates=len(rows),
        admitted=len(valid),full_reference_admitted=len(full),empty_reference_admitted=len(empty),
        selected_mask=None if result is None else result["mask"],
        selected_atoms=None if result is None else result["kept"],
        omitted_atoms=None if result is None else result["omitted"],
        epsilon=None if result is None else result["epsilon"],
        clock=None if result is None else result["full_clock"],
        dyadic_enstrophy_exponent=None if result is None else result["enstrophy_dyadic_exponent"],
        native_sat=sum(z["status"]=="SAT" for z in decisions),
        native_unsat=sum(z["status"]=="UNSAT" for z in decisions),
        tamper_controls= tamper,source=source,graph=graph_result,status=status,
        universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    g.dump(out/"summary.json",summary)
    print("NS_ORCH18_CASE",json.dumps(summary),flush=True)
    if graph_result is not None:
        require(graph_result["entailed"]==5 and graph_result["unknown"]==2 and
                graph_result["foreign_imports_rejected"]==4 and not graph_result["failures"] and
                not graph_result["blocked"],"conditional graph regression")
    return summary

def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    require(2*(Q(1,3)+Q(1,81)+Q(1,1215))>Q(69,100),"ln2 bound")
    require(sum((Q(1,x) for x in (1,1,2,6,24)),Q(0))>Q(8,3),"exp lower")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--input",type=Path,help="one explicit conditional decomposition descriptor")
    p.add_argument("--seconds",type=float,default=10)
    a=p.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    targets=[lg.read(a.input)] if a.input else tests()
    results=[];failures=[]
    for i,t in enumerate(targets):
        try:results.append(run_case(out/("case_%02d"%i),t,a.seconds))
        except (ValueError,RuntimeError,AssertionError,KeyError,ArithmeticError,OSError) as exc:
            failures.append(dict(case=t.get("case",str(i)),reason=type(exc).__name__+": "+str(exc)))
    if not a.input:
        by={r["case"]:r for r in results}
        for name,want in (
            ("small_broad_mixed","ADMITTED_CONDITIONAL"),("oblique_shared_polarization","ADMITTED_CONDITIONAL"),
            ("oblique_three_scales","ADMITTED_CONDITIONAL"),("selective_broad_dust","ADMITTED_CONDITIONAL"),
            ("double_transverse_polarization","ADMITTED_CONDITIONAL"),("strong_broad_overlap","UNKNOWN_CATALOG"),
            ("unresolved_remainder","UNKNOWN_CATALOG"),("strict_boundary_control","UNKNOWN_CATALOG")):
            if by.get(name,{}).get("status")!=want:
                failures.append(dict(case=name,reason="expected scoped regression did not hold"))
    summary=dict(scope=SCOPE,cases=len(targets),completed=len(results),
        candidates=sum(r["candidates"] for r in results),ordered_pairs=sum(r["ordered_pairs"] for r in results),
        admitted_cases=sum(r["status"]=="ADMITTED_CONDITIONAL" for r in results),
        unknown_cases=sum(r["status"]=="UNKNOWN_CATALOG" for r in results),
        admitted_candidates=sum(r["admitted"] for r in results),
        native_sat=sum(r["native_sat"] for r in results),native_unsat=sum(r["native_unsat"] for r in results),
        selected_graph_entailments=sum(r["graph"]["entailed"] for r in results if r["graph"]),
        selected_graph_unknown=sum(r["graph"]["unknown"] for r in results if r["graph"]),
        failures=failures,universal_regularity="UNKNOWN",registered_nhc_certificate=False,
        open_obligation="Certify decomposition envelopes for arbitrary data and find a successful reference for all admissible data")
    g.dump(out/"summary.json",dict(summary,results=results))
    print("NS_ORCH18_SUMMARY",json.dumps(summary),flush=True)
    if failures:raise RuntimeError("incomplete decomposition regression")
if __name__=="__main__":main()
