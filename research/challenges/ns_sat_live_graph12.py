#!/usr/bin/env python3
"""Replay live, source-pinned ORCH10 evidence and derive a scoped radius interval."""
import argparse, hashlib, itertools, json, subprocess, sys
from pathlib import Path
from fractions import Fraction as Q
import ns_sat_relation_gate05 as g
import ns_sat_proof_chain11 as pc

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
PIN="545435fb3a3666696c5d3c8cad332fadf919d118"
SCOPE="R3_UNFORCED_SOLENOIDAL_POLARIZED_DUHAMEL"
GROUPS={"R3-POLARIZED10-PAIR":"pair","R3-POLARIZED10-TRIPLE":"triple","R3-POLARIZED10-CONTROL":"control"}
# ORCH05 affine kernel slots are deliberately bound to new meanings in each
# message. These are not the ORCH05 periodic variables or its fact catalog.
SEMANTICS={"s":"perturbation radius (critical norm)","h":"weighted residual W",
           "z":"strict bootstrap margin","e":"sum of Young parameter and bootstrap cap"}
R=g.row
def read(p):return json.loads(p.read_text())
def require(test,reason):
    if not test:raise ValueError(reason)
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def git_head(p):return subprocess.check_output(["git","rev-parse","HEAD"],cwd=p,text=True).strip()
def encode(n,pool):
    cs=[list(range(1,n+1))]
    cs.extend([-i,-j] for i,j in itertools.combinations(range(1,n+1),2))
    cs.extend([-i] for i in range(1,n+1) if i not in pool)
    return "p cnf %d %d\n"%(n,len(cs))+"".join(" ".join(map(str,c))+" 0\n" for c in cs)

def artifact_ledger(root,worker):
    ledger=read(root/"ledger.json")
    require(ledger["worker"] in GROUPS and ledger["worker_sha"]==PIN and git_head(worker)==PIN,
            "foreign worker revision or route")
    require(ledger["worker_status"]=="EXECUTED_RESEARCH","source worker did not finish")
    reg=read(HERE/"ns_sat_workers.json")
    matches=[w for w in reg if w["id"]==ledger["worker"]]
    require(len(matches)==1 and matches[0]["sha"]==PIN and matches[0]["scope"]==ledger["scope"],
            "unregistered worker scope")
    evidence={}
    for entry in ledger["artifacts"]:
        rel=Path(entry["path"])
        require(not rel.is_absolute() and ".." not in rel.parts and rel.parts[0]=="worker-evidence","unsafe artifact path")
        p=root/rel
        require(p.is_file() and p.resolve().is_relative_to(root) and not p.is_symlink(),
                "invalid artifact")
        require(str(rel) not in evidence and sha(p)==entry["sha256"],"artifact hash drift")
        evidence[str(rel)]=entry["sha256"]
    return ledger,evidence

def check_file(root,p,evidence):
    require(str(p.relative_to(root)) in evidence and sha(p)==evidence[str(p.relative_to(root))],
            "artifact outside original worker ledger")

def verify_selection(root,folder,tag,rec,n,pool,status,evidence):
    src=folder/(tag+".cnf");cert=folder/(tag+".cert");audit=folder/(tag+".audit.json")
    for p,k in ((src,"cnf_sha256"),(cert,"certificate_sha256"),(audit,"audit_sha256"),
                (folder/"candidates.json","rows_sha256")):
        check_file(root,p,evidence)
        require(sha(p)==rec[k],"receipt/artifact digest drift")
    require(rec["status"]==status and src.read_text()==encode(n,pool),"foreign selection CNF")
    p=subprocess.run([sys.executable,str(ROOT/"runtime/core/verify.py"),str(src),str(cert),
                      "10" if status=="SAT" else "20","--seconds","15"],
                     text=True,capture_output=True,timeout=25)
    require(p.returncode==0 and json.loads(p.stdout)["status"]==status,"source selection replay failed")
    if status=="SAT":
        values=cert.read_text().split()
        require(values[0]=="v","model header")
        pos=[int(v) for v in values[1:] if int(v)>0]
        require(len(pos)==1 and pos[0] in pool and rec["selected"]==pos[0],"selection model mismatch")
        return pos[0]
    return None

def replay_case(root,folder,name,producer,evidence):
    for filename in ("candidates.json","summary.json"):
        check_file(root,folder/filename,evidence)
    catalog=read(folder/"candidates.json");summary=read(folder/"summary.json")
    require(catalog["scope"]==SCOPE and catalog["source"]==producer.SOURCE and catalog["case"]==name,
            "foreign candidate scope/source")
    grid=[(j,gap,param) for j,gap in producer.prev.SUPPORT for param in producer.geo.PARAMS]
    rows=catalog["rows"]
    require(len(rows)==len(grid) and len(rows)>0,"incomplete catalog")
    # Call the pinned worker's separate arithmetic replay, not its builder.
    valid={i+1 for i,(row,params) in enumerate(zip(rows,grid)) if producer.replay(row,name,*params)}
    require(valid,"no admissible row")
    old={i+1 for i,row in enumerate(rows) if row["parent"]["admissible"]}
    require(old and old<=valid,"baseline regression")
    def score(i):return (Q(rows[i-1]["epsilon"]),-grid[i-1][1],-grid[i-1][0])
    def oldscore(i):return (Q(rows[i-1]["parent"]["epsilon"]),-grid[i-1][1],-grid[i-1][0])
    # Reconstruct each finite selection and its strict improvement query
    # independently from the archived exact rows, including the final UNSAT.
    receipts=iter(summary["decisions"]);decisions=0
    def audit(tag,pool,status):
        nonlocal decisions
        decisions+=1
        return verify_selection(root,folder,tag,next(receipts),len(rows),pool,status,evidence)
    def select(tag,pool,rank):
        chosen=audit(tag+"_select",pool,"SAT")
        for step in range(len(rows)):
            better={i for i in pool if rank(i)>rank(chosen)}
            if not better:
                audit(tag+"_optimal",set(),"UNSAT")
                require(rank(chosen)==max(map(rank,pool)),"finite optimum mismatch")
                return chosen
            order=sorted(better,key=rank)
            tier={i for i in better if rank(i)>=rank(order[len(order)//2])}
            chosen=audit(tag+"_improve_%02d"%step,tier,"SAT")
        raise ValueError("finite selection did not terminate")
    best=select("radius",valid,score);oldrad=oldscore(max(old,key=oldscore))[0]
    select("width",{i for i in valid if score(i)[0]>=oldrad},
           lambda i:(-grid[i-1][0],-grid[i-1][1],score(i)[0]))
    overlap={i for i in valid if grid[i-1][1]==0}
    audit("overlap",overlap,"SAT" if overlap else "UNSAT")
    require(next(receipts,None) is None,"unexpected source receipt")
    row=rows[best-1];j,gap,param=grid[best-1]
    require(summary["case"]==name and summary["scope"]==SCOPE and summary["admissible"]==len(valid)
            and summary["catalog"]==len(rows),"source summary mismatch")
    require(summary["best"]==dict(j=j,gap=gap,param=param,epsilon=row["epsilon"],
                                  polarizations=row["polarizations"]),"source winner mismatch")
    # Recompute the final scalar margin from the actual row.
    p=row["parent"];a=Q(p["parent"]["a"]);b=Q(p["parent"]["b"]);B=2**p["power"]
    W=Q(row["W"]);eps=Q(row["epsilon"]);margin=b-B*(eps+W)
    require(eps>0 and W>=0 and a>0 and b>0 and a+b<1 and margin>0
            and margin==Q(row["margin"]),"invalid scalar admission")
    return dict(case=name,scope=SCOPE,worker_sha=PIN,source_catalog_sha256=sha(folder/"candidates.json"),
                source_summary_sha256=sha(folder/"summary.json"),candidate_index=best,
                catalog_size=len(rows),admissible_count=len(valid),source_decisions_replayed=decisions,
                analytic_status="CONDITIONAL_ON_ORCH10_ANALYTIC_BOUNDS",
                equation="unforced incompressible NS, R3, nu=1",
                j=j,gap=gap,param=param,polarizations=row["polarizations"],
                epsilon=str(eps),W=str(W),a=str(a),b=str(b),B=str(B),margin=str(margin))

def terms(facts):
    eps,W,a,b,B,margin=(Q(facts[k]) for k in ("epsilon","W","a","b","B","margin"))
    # r() represents c + dot(coefficients, variables) >= 0 (strict > 0).
    constants=g.eq(h=1,constant=-W)+g.eq(z=1,s=B,h=B,constant=-b)+g.eq(e=1,constant=-a-b)
    base=constants+[R(s=1),R(s=-1,constant=eps)]
    nodes=[
      ("radius_interval_margin",[],R(z=1,constant=-margin)),
      ("strict_positive_margin",["radius_interval_margin"],R(True,z=1)),
      ("weighted_residual_admission",["strict_positive_margin"],R(True,s=-1,h=-1,constant=b/B)),
      ("positive_dissipation_slack",[],R(True,e=-1,constant=1)),
    ]
    boundary=constants+g.eq(s=1,constant=-(b/B-W))
    return base,nodes,boundary

def typed_message(facts,node,parents,claim,rows):
    return {"schema":"DRNAS_NS_LIVE_AFFINE_V1","source_facts":facts,"node":node,
            "parents":parents,"semantics":SEMANTICS,"scope":SCOPE,
            "consumer_revision":git_head(ROOT),"consumer_sha256":sha(Path(__file__)),
            "rows":pc.canonical_rows(rows),"claim":pc.canonical_rows([claim])[0]}

def replay(out,name,msg,rows,claim,expected):
    p=out/name;rec=read(p/"receipt.json")
    require(rec["message"]==msg,"typed message scope, source or assumptions drift")
    base=pc.replay_decision(p,"base",rows,rec["base"])
    yes=pc.replay_decision(p,"claim",rows+[claim],rec["claim_test"])
    no=pc.replay_decision(p,"negated",rows+[g.negate(claim)],rec["negation_test"])
    actual=pc.verdict(base,yes,no)
    require(actual==expected and rec["verdict"]==actual and rec["export"]==(actual=="ENTAILED_SCOPED"),
            "invalid export or verdict")
    return claim if actual=="ENTAILED_SCOPED" else None

def emit(out,name,msg,rows,claim,expected,seconds):
    p=out/name;p.mkdir()
    rec={"message":msg,"base":g.decide(p,"base",rows,seconds)}
    require(rec["base"]["status"]=="SAT","inconsistent or unresolved premise")
    rec["claim_test"]=g.decide(p,"claim",rows+[claim],seconds)
    rec["negation_test"]=g.decide(p,"negated",rows+[g.negate(claim)],seconds)
    rec["verdict"]=pc.verdict(rec["base"]["status"],rec["claim_test"]["status"],rec["negation_test"]["status"])
    rec["export"]=False
    rec["registered_nhc_certificate"]=False
    rec["universal_regularity"]="UNKNOWN"
    # Stage a candidate, then require independent replay before a trusted
    # receipt can be consumed. A failure leaves only research evidence.
    g.dump(p/"candidate.json",rec)
    require(rec["verdict"]==expected,"unexpected scoped consequence")
    for tag,inputs,key in (("base",rows,"base"),("claim",rows+[claim],"claim_test"),
                           ("negated",rows+[g.negate(claim)],"negation_test")):
        pc.replay_decision(p,tag,inputs,rec[key])
    rec["export"]=expected=="ENTAILED_SCOPED"
    g.dump(p/"receipt.json",rec)
    return replay(out,name,msg,rows,claim,expected)

def case_graph(out,facts,seconds):
    out.mkdir()
    base,nodes,boundary=terms(facts)
    admitted={};blocked=[];failures=[];messages={}
    for name,parents,claim in nodes:
        if any(p not in admitted for p in parents):
            blocked.append(name);continue
        try:
            rows=list(base)
            for parent in parents:
                pm,pr,pc_claim=messages[parent]
                rows.append(replay(out,parent,pm,pr,pc_claim,"ENTAILED_SCOPED"))
            msg=typed_message(facts,name,parents,claim,rows)
            admitted[name]=emit(out,name,msg,rows,claim,"ENTAILED_SCOPED",seconds)
            messages[name]=(msg,rows,claim)
        except (ValueError,KeyError,OSError,RuntimeError,AssertionError,subprocess.SubprocessError) as err:
            failures.append({"node":name,"reason":str(err)})
    # Exact equality at the boundary MUST be rejected: no theorem import.
    eqclaim=R(True,z=1)
    emit(out,"strict_equality_control",typed_message(facts,"strict_equality_control",[],eqclaim,boundary),
         boundary,eqclaim,"REFUTED_SCOPED",seconds)
    # Change the scope at the consumer, while keeping source evidence fixed.
    rejected=0
    if "radius_interval_margin" in messages:
        m,rows,claim=messages["radius_interval_margin"]
        for bad in (dict(m,scope="T3"),dict(m,source_facts=dict(facts,worker_sha="foreign"))):
            try:replay(out,"radius_interval_margin",bad,rows,claim,"ENTAILED_SCOPED")
            except ValueError:rejected+=1
            else:raise ValueError("foreign input accepted")
    return {"case":facts["case"],"source_decisions_replayed":facts["source_decisions_replayed"],
            "catalog_rows_replayed":facts["catalog_size"],"proved_conditional_relations":len(admitted),
            "blocked":blocked,"failures":failures,"boundary_refuted":True,"foreign_messages_rejected":rejected,
            "source_facts":facts,"universal_regularity":"UNKNOWN","registered_nhc_certificate":False}

def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--orchestrator-dir",type=Path,required=True)
    p.add_argument("--worker",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--seconds",type=float,default=10)
    a=p.parse_args()
    root=a.orchestrator_dir.resolve();worker=a.worker.resolve();out=a.out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    ledger,evidence=artifact_ledger(root,worker)
    sys.path.insert(0,str(worker/"research/challenges"))
    import ns_sat_r3_polarized10 as producer
    require(Path(producer.__file__).resolve().is_relative_to(worker),"foreign arithmetic replay module")
    cases=producer.geo.GROUPS[GROUPS[ledger["worker"]]]
    results=[];failures=[]
    for name in cases:
        try:
            folder=root/"worker-evidence/ns_r3_polarized10_results"/name
            facts=replay_case(root,folder,name,producer,evidence)
            result=case_graph(out/name,facts,a.seconds);results.append(result)
            brief={k:v for k,v in result.items() if k!="source_facts"}
            print("NS_ORCH12_CASE",json.dumps(brief),flush=True)
            if result["proved_conditional_relations"]!=4 or result["failures"] or result["blocked"] or result["foreign_messages_rejected"]!=2:
                failures.append({"case":name,"reason":"incomplete graph"})
        except (ValueError,KeyError,StopIteration,OSError,RuntimeError,AssertionError,subprocess.SubprocessError) as err:
            failures.append({"case":name,"reason":type(err).__name__+": "+str(err)})
    summary={"route":ledger["worker"],"cases":len(cases),"completed":len(results),
             "source_catalog_rows_replayed":sum(r["catalog_rows_replayed"] for r in results),
             "source_native_decisions_replayed":sum(r["source_decisions_replayed"] for r in results),
             "conditional_relations":sum(r["proved_conditional_relations"] for r in results),
             "boundary_refutations":sum(r["boundary_refuted"] for r in results),
             "foreign_messages_rejected":sum(r["foreign_messages_rejected"] for r in results),
             "failures":failures,"universal_regularity":"UNKNOWN","registered_nhc_certificate":False,
             "scope":"Actual worker archives, finite selection and exact conditional R3 scalar implications only"}
    g.dump(out/"summary.json",dict(summary,results=results))
    print("NS_ORCH12_SUMMARY",json.dumps(summary),flush=True)
    if failures:raise RuntimeError("live evidence replay incomplete; independent results retained")
if __name__=="__main__":main()
