#!/usr/bin/env python3
"""Native CORE gates every worker selection. Worker evidence never self-promotes."""
import argparse, hashlib, itertools, json, os, pathlib, shutil, subprocess, sys
import ns_sat_sequence11 as sequence11
HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
REG = json.loads((HERE / "ns_sat_workers.json").read_text())
IDS = [w["id"] for w in REG]
def dump(p, x):
    p.write_text(json.dumps(x, indent=2, sort_keys=True) + "\n")
def digest(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1024*1024), b""): h.update(chunk)
    return h.hexdigest()
def committed_catalog(entry):
    """Load the catalog named by the registered route from the controller commit."""
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    path = entry["controller_catalog"]
    content = subprocess.check_output(["git", "show", f"{revision}:{path}"], cwd=ROOT)
    return content, {"commit": revision, "path": path, "sha256": hashlib.sha256(content).hexdigest()}

def solve(out, label, clauses):
    src, cert = out/(label+".cnf"), out/(label+".cert")
    src.write_text("p cnf %d %d\n" % (len(REG), len(clauses)) +
                   "".join(" ".join(map(str,c))+" 0\n" for c in clauses))
    p = subprocess.run([sys.executable, str(ROOT/"runtime/core/run.py"),str(src),str(cert),
                        "--seconds","10","--audit-seconds","15"],
                       capture_output=True,text=True,timeout=40)
    try: result=json.loads(p.stdout)
    except ValueError: result={"status":"ERROR","stderr":p.stderr[-3000:]}
    dump(out/(label+".json"), result)
    if p.returncode or result.get("status") not in ("SAT","UNSAT") or not cert.is_file():
        raise RuntimeError("native CORE did not return an audited decision: "+str(result))
    return result["status"],cert
def onehot():
    return [list(range(1,len(REG)+1))]+[[-i,-j] for i,j in itertools.combinations(range(1,len(REG)+1),2)]
def load_state(prior):
    if not prior: return {k:0 for k in IDS}
    data=json.loads(prior.read_text())
    counts=data["attempts"]
    if not isinstance(counts,dict) or any(type(v) is not int or v<0 for v in counts.values()):
        raise ValueError("invalid scheduling ledger")
    return {k:counts.get(k,0) for k in IDS}
def plan(a):
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    counts=load_state(a.prior)
    # A contradictory control must be independently rejected by native CORE.
    status,_=solve(out,"negative_control",onehot()+[[1],[-1]])
    if status!="UNSAT": raise RuntimeError("negative control failed")
    eligible=[i for i,k in enumerate(IDS,1) if not a.only or k==a.only]
    if not eligible: raise ValueError("no eligible worker")
    sequence11.manifest(REG)
    phase=None
    if a.sequence and not a.only:
        phase,tier=sequence11.sequence_pool(REG,counts)
    else:
        floor=min(counts[IDS[i-1]] for i in eligible)
        tier=[i for i in eligible if counts[IDS[i-1]]==floor]
    clauses=onehot()+[[-i] for i in range(1,len(REG)+1) if i not in tier]
    status,cert=solve(out,"selection",clauses)
    if status!="SAT": raise RuntimeError("no audited schedule; no fallback")
    tokens=cert.read_text().split()
    if not tokens or tokens[0]!="v": raise RuntimeError("unexpected native model format")
    model=[int(s) for s in tokens[1:] if s!="v"]
    chosen=[i for i in model if 1<=i<=len(REG)]
    if len(chosen)!=1 or chosen[0] not in tier: raise RuntimeError("model violates policy")
    w=REG[chosen[0]-1]
    result={"schema":1,"worker":w,"attempts":counts,"eligible":[IDS[i-1] for i in tier],
            "selection":"AUDITED_NATIVE_SAT","sequence_phase":phase,"cnf_sha256":digest(out/"selection.cnf"),
            "certificate_sha256":digest(cert),"scope":"scheduler only",
            "universal_regularity":"UNKNOWN"}
    if "controller_catalog" in w:
        _, result["catalog"] = committed_catalog(w)
    dump(out/"plan.json",result)
    if a.github_output:
        with a.github_output.open("a") as f:
            f.write("ref="+w["sha"]+"\nid="+w["id"]+"\n")
    print("NS_ORCH_PLAN",json.dumps(result),flush=True)
def execute(a):
    out=a.out.resolve();worker=a.worker.resolve()
    data=json.loads((out/"plan.json").read_text())
    # Recheck the plan artifacts and exact registered source, never run arbitrary commands.
    w=next((x for x in REG if x==data["worker"]),None)
    if w is None or data["selection"]!="AUDITED_NATIVE_SAT": raise ValueError("invalid plan")
    if digest(out/"selection.cnf")!=data["cnf_sha256"] or digest(out/"selection.cert")!=data["certificate_sha256"]:
        raise ValueError("plan evidence changed")
    sequence11.manifest(REG)
    if data.get("sequence_phase") is not None:
        phase,tier=sequence11.sequence_pool(REG,data["attempts"])
        clauses=onehot()+[[-i] for i in range(1,len(REG)+1) if i not in tier]
        expected="p cnf %d %d\n"%(len(REG),len(clauses))+"".join(" ".join(map(str,c))+" 0\n" for c in clauses)
        if phase!=data["sequence_phase"] or data["eligible"]!=[IDS[i-1] for i in tier] or (out/"selection.cnf").read_text()!=expected:
            raise ValueError("sequence decision does not match the reviewed policy")
    # Replay the native SAT proof through the independent verifier before executing.
    check=subprocess.run([sys.executable,str(ROOT/"runtime/core/verify.py"),str(out/"selection.cnf"),
                          str(out/"selection.cert"),"10","--seconds","15"],capture_output=True,text=True,timeout=25)
    if check.returncode or json.loads(check.stdout).get("status")!="SAT": raise RuntimeError("selection audit failed")
    tokens=(out/"selection.cert").read_text().split()
    if [int(s) for s in tokens[1:] if s!="v" and 1<=int(s)<=len(REG)]!=[IDS.index(w["id"])+1]:
        raise ValueError("worker does not match model")
    head=subprocess.check_output(["git","rev-parse","HEAD"],cwd=worker,text=True).strip()
    if head!=w["sha"]: raise ValueError("worker source mismatch")
    args = list(w["args"])
    if "controller_catalog" in w:
        content, provenance = committed_catalog(w)
        if data.get("catalog") != provenance:
            raise ValueError("controller catalog differs from the planned commit or digest")
        catalog_path = out / "controller-input.json"
        catalog_path.write_bytes(content)
        args.extend(["--catalog", str(catalog_path)])
    counts=data["attempts"];counts[w["id"]]+=1
    state={"attempts":counts,"worker":w["id"],"worker_sha":head,"scope":w["scope"],
           "worker_status":"NOT_RUN","universal_regularity":"UNKNOWN",
           "registered_nhc_certificate":False,"artifacts":[]}
    if "controller_catalog" in w:
        state["catalog"] = provenance
    def call(args,timeout,log):
        with (out/log).open("w") as f:
            return subprocess.run(args,cwd=worker,stdout=f,stderr=subprocess.STDOUT,timeout=timeout,check=True)
    try:
        if w["deps"]=="runtime": call([sys.executable,"-m","pip","install","-r","runtime/requirements.txt"],600,"deps.log")
        elif w["deps"] in ("numeric","numeric-exact"):
            call([sys.executable,"-m","pip","install","numpy==2.3.5","scipy==1.17.0"]+
                 (["gmpy2"] if w["deps"]=="numeric-exact" else []),600,"deps.log")
        if w["native"]: call(["bash","runtime/core/build.sh"],600,"build.log")
        call([sys.executable,*args],w["seconds"],"worker.log")
        state["worker_status"]="EXECUTED_RESEARCH"
    except subprocess.TimeoutExpired: state["worker_status"]="TIMEOUT"
    except subprocess.CalledProcessError as e: state.update(worker_status="ERROR",returncode=e.returncode)
    finally:
        ev=out/"worker-evidence";ev.mkdir(exist_ok=True)
        for name in w["outputs"]:
            p=worker/name
            if p.is_file(): shutil.copy2(p,ev/p.name)
            elif p.is_dir(): shutil.copytree(p,ev/p.name,dirs_exist_ok=True)
        for p in sorted(ev.rglob("*")):
            if p.is_file(): state["artifacts"].append({"path":str(p.relative_to(out)),"sha256":digest(p)})
        dump(out/"communication.json",sequence11.research_message(REG,w,state))
        dump(out/"ledger.json",state)
        print("NS_ORCH_RESULT",json.dumps({k:v for k,v in state.items() if k!="artifacts"}),flush=True)
    return 0 if state["worker_status"]=="EXECUTED_RESEARCH" else 1
def main():
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest="action",required=True)
    q=sub.add_parser("plan");q.add_argument("--out",type=pathlib.Path,required=True)
    q.add_argument("--prior",type=pathlib.Path);q.add_argument("--only",choices=IDS);q.add_argument("--sequence",action="store_true")
    q.add_argument("--github-output",type=pathlib.Path)
    q=sub.add_parser("execute");q.add_argument("--out",type=pathlib.Path,required=True);q.add_argument("--worker",type=pathlib.Path,required=True)
    a=p.parse_args()
    return plan(a) if a.action=="plan" else execute(a)
if __name__=="__main__": sys.exit(main())
