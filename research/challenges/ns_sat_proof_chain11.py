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
    p=subprocess.run([sys.executable,str(ROOT/"runtime/core/verify.py"),str(src),str(cert),
                      "10","--seconds","15"],text=True,capture_output=True,timeout=25)
    if p.returncode or json.loads(p.stdout).get("status")!=status:
        raise ValueError("native certificate replay failed")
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

def replay_node(out,node,binding,stack=()):
    folder=out/node.id
    rec=read_json(folder/"receipt.json")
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
    g.dump(folder/"receipt.json",rec)
    if v!=node.expected:
        raise RuntimeError("unexpected proof decision: "+node.id+" "+v)
    replay_node(out,node,binding)
    print("NS_ORCH11_RELATION",json.dumps({"id":node.id,"parents":node.parents,
          "verdict":v,"consumer_replayed":True,"export":rec["export"],"scope":node.scope}),flush=True)
    return rec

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
    receipts=[emit(out,node,binding,a.seconds) for node in NODES]
    rejected=controls(out,binding)
    summary={"registered_routes":len(reg),"all_routes_transport_manifest":True,
             "phases":{phase:sum(v==phase for v in phases.values()) for phase,_ in seq.STAGES},
             "scoped_catalog_relations":len(receipts),
             "entailed":sum(x["export"] for x in receipts),
             "unknown":sum(x["verdict"]=="UNKNOWN_NOT_ENTAILED" for x in receipts),
             "refuted":sum(x["verdict"]=="REFUTED_SCOPED" for x in receipts),
             "negative_controls_rejected":rejected,
             "open_obligations":list(seq.OPEN_OBLIGATIONS),
             "legacy_worker_theorem_import":"BLOCKED_PENDING_ADAPTER",
             "registered_nhc_certificate":False,"universal_regularity":"UNKNOWN"}
    g.dump(out/"summary.json",summary)
    print("NS_ORCH11_SUMMARY",json.dumps(summary),flush=True)

if __name__=="__main__":
    main()
