#!/usr/bin/env python3
"""ORCH11: exact, source-bound proof-message consumer; fixed ORCH05 catalog only."""
import argparse, dataclasses, hashlib, json, subprocess, sys
from pathlib import Path
from fractions import Fraction as F
import ns_sat_relation_gate05 as g
import ns_sat_sequence11 as seq

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
r=g.row

@dataclasses.dataclass(frozen=True)
class Node:
    id:str
    producer:str
    scope:str
    conditions:tuple
    claim:tuple
    parents:tuple=()
    expected:str="ENTAILED_SCOPED"

POS_COND=(r(True,s=1,constant=F(-1025,2048)),)
NODES=(
    Node("z_positive","ORCH03_RATE_ADAPTER",g.POS,POS_COND,r(True,z=1)),
    Node("h_positive","ORCH04_HARMONIC_ADAPTER",g.POS,POS_COND,r(True,h=1),("z_positive",)),
    Node("energy_decay","ORCH05_BALANCE_ADAPTER",g.POS,POS_COND,r(True,e=-1),("z_positive","h_positive")),
    Node("absolute_flux","ORCH05_FLUX_ADAPTER",g.INTERVAL,(),r(V=-1,constant=F(28845,4))),
    Node("positive_flux","ORCH05_SIGNED_ADAPTER",g.INTERVAL,(),r(P=-1,constant=F(28845,4)),("absolute_flux",)),
    Node("negative_flux","ORCH05_SIGNED_ADAPTER",g.INTERVAL,(),r(N=-1,constant=F(28845,4)),("absolute_flux","positive_flux")),
    Node("unknown_converse","ORCH05_FALSIFICATION_ADAPTER",g.POS,(r(True,h=1),),r(True,z=1),(),"UNKNOWN_NOT_ENTAILED"),
    Node("refuted_negative","ORCH05_FALSIFICATION_ADAPTER",g.NEG,(),r(True,h=1),(),"REFUTED_SCOPED"),
)
BY={n.id:n for n in NODES}
FILES=("ns_sat_relation_gate05.py","ns_sat_sequence11.py","ns_sat_proof_chain11.py","ns_sat_workers.json")

def canonical_rows(rows):
    return [{"coefficients":[str(x) for x in a],"strict":s} for a,s in rows]

def read_json(p):
    return json.loads(p.read_text())

def source_binding():
    return {"revision":subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
            "files":{name:g.digest(HERE/name) for name in FILES}}

def metadata(node,binding):
    return {"schema":"DRNAS_NS_SCOPED_RELATION_V1","id":node.id,
            "producer":node.producer,"scope":node.scope,
            "normalization":"ORCH05 fixed catalog; exact rational scalar relations",
            "operator_ir":"AFFINE_RATIONAL_STRICT_OR_WEAK",
            "variables":list(g.NAMES),"conditions":canonical_rows(node.conditions),
            "claim":canonical_rows([node.claim])[0],"parents":list(node.parents),
            "sources":[f.source for f in g.facts_for(node.scope)],
            "source_binding":binding}

def expected_cnf(rows,proof):
    clauses=[[i+1] for i in range(len(rows))]
    if proof["kind"]=="UNSAT":
        support=[i+1 for i,w in enumerate(proof["weights"]) if F(w)>0]
        if not support: raise ValueError("empty conflict")
        clauses.append([-i for i in support])
    return "p cnf %d %d\n"%(len(rows),len(clauses))+"".join(" ".join(map(str,c))+" 0\n" for c in clauses)

def replay_decision(folder,name,rows,receipt):
    status=receipt.get("status")
    if status not in ("SAT","UNSAT"):
        raise ValueError("decision not replayable")
    src,cert,ev=(folder/(name+suffix) for suffix in (".cnf",".cert",".theory.json"))
    for p,key in ((src,"cnf_sha256"),(cert,"certificate_sha256"),(ev,"theory_sha256")):
        if g.digest(p)!=receipt.get(key):
            raise ValueError("evidence hash mismatch")
    archive=read_json(ev)
    if archive["variables"]!=list(g.NAMES) or archive["rows"]!=canonical_rows(rows):
        raise ValueError("foreign theory rows")
    proof=archive["proof"]
    if proof["kind"]!=status:
        raise ValueError("theory/native verdict mismatch")
    g.separate_audit(rows,proof)
    if src.read_text()!=expected_cnf(rows,proof):
        raise ValueError("CNF does not encode these exact premises")
    # CORE's independent verifier accepts DIMACS exit status 10 for models,
    # 20 for UNSAT proofs. Never read an UNSAT certificate as a SAT model.
    code={"SAT":"10","UNSAT":"20"}[status]
    p=subprocess.run([sys.executable,str(ROOT/"runtime/core/verify.py"),str(src),str(cert),
                      code,"--seconds","15"],text=True,capture_output=True,timeout=25)
    if p.returncode or json.loads(p.stdout).get("status")!=status:
        raise ValueError("native "+status+" certificate replay failed: "+p.stdout[-500:])
    return status

def verdict(base,yes,no):
    if base!="SAT":
        return "BLOCKED_INCONSISTENT" if base=="UNSAT" else "UNKNOWN"
    return {("SAT","UNSAT"):"ENTAILED_SCOPED",("UNSAT","SAT"):"REFUTED_SCOPED",
            ("SAT","SAT"):"UNKNOWN_NOT_ENTAILED"}.get((yes,no),"UNKNOWN")

def parent_rows(out,node,binding,stack=()):
    if node.id in stack:
        raise ValueError("cycle")
    rows=[]
    for parent_id in node.parents:
        parent=BY[parent_id]
        if parent.scope!=node.scope or parent.conditions!=node.conditions:
            raise ValueError("scope or conditional premise mismatch")
        rec=replay_node(out,parent,binding,stack+(node.id,))
        if rec["verdict"]!="ENTAILED_SCOPED":
            raise ValueError("nonentailed import")
        rows.append(parent.claim)
    return rows

def inputs_for(out,node,binding,stack=()):
    return g.collect(node.scope,g.facts_for(node.scope))+list(node.conditions)+parent_rows(out,node,binding,stack)

def replay_node(out,node,binding,stack=(),receipt=None):
    folder=out/node.id
    rec=read_json(folder/"receipt.json") if receipt is None else receipt
    if rec["message"]!=metadata(node,binding):
        raise ValueError("message identity, scope, source or assumptions drift")
    rows=inputs_for(out,node,binding,stack)
    base=replay_decision(folder,"base",rows,rec["base"])
    if base!="SAT":
        raise ValueError("inconsistent imported premises")
    yes=replay_decision(folder,"claim",rows+[node.claim],rec["claim_test"])
    no=replay_decision(folder,"negated",rows+[g.negate(node.claim)],rec["negation_test"])
    actual=verdict(base,yes,no)
    if rec["verdict"]!=actual or rec["export"]!=(actual=="ENTAILED_SCOPED"):
        raise ValueError("verdict or export tampered")
    return rec

def emit(out,node,binding,seconds):
    folder=out/node.id
    folder.mkdir()
    rows=inputs_for(out,node,binding)
    base=g.decide(folder,"base",rows,seconds)
    yes=no={"status":"UNKNOWN"}
    if base.get("status")=="SAT":
        yes=g.decide(folder,"claim",rows+[node.claim],seconds)
        no=g.decide(folder,"negated",rows+[g.negate(node.claim)],seconds)
    v=verdict(base.get("status"),yes.get("status"),no.get("status"))
    rec={"message":metadata(node,binding),"base":base,"claim_test":yes,"negation_test":no,
         "verdict":v,"export":v=="ENTAILED_SCOPED","registered_nhc_certificate":False,
         "universal_regularity":"UNKNOWN"}
    # Stage producer output separately. The public receipt exists only after
    # consumer replay (or as an explicitly blocked, non-exportable result).
    g.dump(folder/"candidate.json",rec)
    if v in ("ENTAILED_SCOPED","REFUTED_SCOPED","UNKNOWN_NOT_ENTAILED"):
        replay_node(out,node,binding,receipt=rec)
        rec["consumer_replayed"]=True
    elif v=="BLOCKED_INCONSISTENT":
        replay_decision(folder,"base",rows,base)
        rec["consumer_replayed"]=True
    else:
        rec["consumer_replayed"]=False
        rec["export"]=False
    g.dump(folder/"receipt.json",rec)
    print("NS_ORCH11_RELATION",json.dumps({"id":node.id,"parents":node.parents,
          "verdict":v,"consumer_replayed":rec["consumer_replayed"],"export":rec["export"],"scope":node.scope}),flush=True)
    return rec

def blocked_receipt(out,node,binding,verdict_name,reason):
    folder=out/node.id
    folder.mkdir(exist_ok=True)
    rec={"message":metadata(node,binding),"verdict":verdict_name,"export":False,
         "consumer_replayed":False,"reason":reason,
         "registered_nhc_certificate":False,"universal_regularity":"UNKNOWN"}
    g.dump(folder/"receipt.json",rec)
    print("NS_ORCH11_BLOCKED",json.dumps({"id":node.id,"verdict":verdict_name,"reason":reason}),flush=True)
    return rec

def run_graph(out,nodes,binding,seconds,emitter=emit):
    # A rejected/unresolved branch cannot authorize a descendant, but must
    # not suppress independent branches. The known catalog's regression
    # expectations are checked separately, after the complete traversal.
    seen={}
    for node in nodes:
        if node.id in seen:
            raise ValueError("duplicate node")
        missing=[k for k in node.parents if not seen.get(k,{}).get("export",False)
                 or not seen[k].get("consumer_replayed",False)
                 or seen[k].get("verdict")!="ENTAILED_SCOPED"]
        if missing:
            rec=blocked_receipt(out,node,binding,"BLOCKED_DEPENDENCY",",".join(missing))
        else:
            try:
                rec=emitter(out,node,binding,seconds)
            except (ValueError, KeyError, TypeError, OSError, AssertionError, RuntimeError,
                    subprocess.SubprocessError) as err:
                rec=blocked_receipt(out,node,binding,"REPLAY_REJECTED",type(err).__name__+": "+str(err))
        seen[node.id]=rec
    return list(seen.values())

def continuation_controls(out,binding):
    # Test the graph policy only, with deliberately synthetic outcomes;
    # these files are not proof messages and cannot be imported.
    tested=0
    for mode in ("REPLAY_REJECTED","REFUTED_SCOPED","UNKNOWN_NOT_ENTAILED"):
        folder=out/("policy_"+mode)
        folder.mkdir()
        attempted=[]
        def synthetic(root,node,source,seconds):
            attempted.append(node.id)
            if node.id=="z_positive" and mode=="REPLAY_REJECTED":
                raise ValueError("injected certificate replay failure")
            return {"verdict":mode if node.id=="z_positive" else "UNKNOWN_NOT_ENTAILED",
                    "export":False,"consumer_replayed":False}
        recs=run_graph(folder,[BY["z_positive"],BY["h_positive"],BY["absolute_flux"]],
                       binding,0,emitter=synthetic)
        if attempted!=["z_positive","absolute_flux"] or recs[1]["verdict"]!="BLOCKED_DEPENDENCY" or any(x["export"] for x in recs):
            raise RuntimeError("independent continuation policy regression")
        tested+=1
    return tested

def rejection(fn):
    try:
        fn()
    except (ValueError,KeyError,FileNotFoundError,AssertionError,subprocess.TimeoutExpired):
        return 1
    raise RuntimeError("negative control was accepted")

def changed_file(path,change,fn):
    old=path.read_bytes()
    try:
        path.write_bytes(change(old))
        return rejection(fn)
    finally:
        path.write_bytes(old)

def controls(out,binding):
    z=BY["z_positive"]; h=BY["h_positive"]
    rejected=0
    rejected+=rejection(lambda: parent_rows(out,dataclasses.replace(h,scope=g.NEG),binding))
    rejected+=rejection(lambda: parent_rows(out,dataclasses.replace(h,conditions=()),binding))
    unknown=BY["unknown_converse"]
    rejected+=rejection(lambda: parent_rows(out,dataclasses.replace(unknown,id="unknown_consumer",parents=(unknown.id,)),binding))
    def change_scope(old):
        rec=json.loads(old); rec["message"]["scope"]=g.NEG; return json.dumps(rec).encode()
    rejected+=changed_file(out/z.id/"receipt.json",change_scope,lambda: replay_node(out,z,binding))
    rejected+=changed_file(out/z.id/"claim.cnf",lambda old:old+b"c changed\n",lambda:replay_node(out,z,binding))
    def false_export(old):
        rec=json.loads(old); rec["export"]=True; rec["verdict"]="ENTAILED_SCOPED"; return json.dumps(rec).encode()
    rejected+=changed_file(out/unknown.id/"receipt.json",false_export,lambda:replay_node(out,unknown,binding))
    return rejected

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--seconds",type=float,default=10)
    a=p.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    reg=read_json(HERE/"ns_sat_workers.json")
    phases=seq.manifest(reg)
    counts={w["id"]:0 for w in reg}
    order=[]
    for _ in reg:
        phase,pool=seq.sequence_pool(reg,counts)
        worker=reg[pool[0]-1]["id"]
        counts[worker]+=1;order.append(phase)
    if order!=sorted(order) or any(v!=1 for v in counts.values()):
        raise RuntimeError("sequence coverage control failed")
    binding=source_binding()
    receipts=run_graph(out,NODES,binding,a.seconds)
    mismatches=[{"id":node.id,"expected":node.expected,"actual":rec["verdict"]}
                for node,rec in zip(NODES,receipts) if rec["verdict"]!=node.expected or not rec.get("consumer_replayed")]
    continuation=continuation_controls(out,binding)
    rejected=controls(out,binding) if not mismatches else None
    summary={"registered_routes":len(reg),"all_routes_transport_manifest":True,
             "phases":{phase:sum(v==phase for v in phases.values()) for phase,_ in seq.STAGES},
             "scoped_catalog_relations":len(receipts),
             "entailed":sum(x["export"] for x in receipts),
             "unknown":sum(x["verdict"]=="UNKNOWN_NOT_ENTAILED" for x in receipts),
             "refuted":sum(x["verdict"]=="REFUTED_SCOPED" for x in receipts),
             "negative_controls_rejected":rejected,
             "continuation_policy_controls":continuation,
             "regression_mismatches":mismatches,
             "blocked":sum(x["verdict"].startswith("BLOCKED") or x["verdict"]=="REPLAY_REJECTED" for x in receipts),
             "open_obligations":list(seq.OPEN_OBLIGATIONS),
             "legacy_worker_theorem_import":"BLOCKED_PENDING_ADAPTER",
             "registered_nhc_certificate":False,"universal_regularity":"UNKNOWN"}
    g.dump(out/"summary.json",summary)
    print("NS_ORCH11_SUMMARY",json.dumps(summary),flush=True)
    if mismatches or rejected!=6 or continuation!=3:
        raise RuntimeError("proof regression failed; independent branches retained, integration blocked")

if __name__=="__main__":
    main()
