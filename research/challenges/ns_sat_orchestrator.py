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
def dimacs(clauses):
    rows = (" ".join(map(str, row)) + " 0\n" for row in clauses)
    return f"p cnf {len(REG)} {len(clauses)}\n" + "".join(rows)

def solve(out, label, clauses):
    src, cert = out/(label+".cnf"), out/(label+".cert")
    src.write_text(dimacs(clauses))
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
    data = json.loads(prior.read_text()) if prior else {"attempts": {}}
    counts=data["attempts"]
    if not isinstance(counts,dict) or any(type(v) is not int or v<0 for v in counts.values()):
        raise ValueError("invalid scheduling ledger")
    receipts = data.get("research_receipts", {})
    if not isinstance(receipts, dict):
        raise ValueError("invalid research receipt index")
    # Old ledgers lack receipts. Only carry observations for the same source.
    receipts = {w["id"]: receipts[w["id"]] for w in REG
                if isinstance(receipts.get(w["id"]), dict)
                and receipts[w["id"]].get("source_revision") == w["sha"]}
    return {k:counts.get(k,0) for k in IDS}, receipts
def plan(a):
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    counts,receipts=load_state(a.prior)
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
            "research_receipts":receipts,"selection":"AUDITED_NATIVE_SAT","sequence_phase":phase,"cnf_sha256":digest(out/"selection.cnf"),
            "certificate_sha256":digest(cert),"scope":"scheduler only",
            "universal_regularity":"UNKNOWN"}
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
        expected=dimacs(clauses)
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
    counts=data["attempts"];counts[w["id"]]+=1
    state={"attempts":counts,"worker":w["id"],"worker_sha":head,"scope":w["scope"],
           "worker_status":"NOT_RUN","universal_regularity":"UNKNOWN",
           "registered_nhc_certificate":False,"artifacts":[]}
    def call(args,timeout,log):
        with (out/log).open("w") as f:
            return subprocess.run(args,cwd=worker,stdout=f,stderr=subprocess.STDOUT,timeout=timeout,check=True)
    try:
        if w["deps"]=="runtime": call([sys.executable,"-m","pip","install","-r","runtime/requirements.txt"],600,"deps.log")
        elif w["deps"] in ("numeric","numeric-exact"):
            call([sys.executable,"-m","pip","install","numpy==2.3.5","scipy==1.17.0"]+
                 (["gmpy2"] if w["deps"]=="numeric-exact" else []),600,"deps.log")
        elif w["deps"] == "sympy":
            call([sys.executable, "-m", "pip", "install", "sympy==1.14.0"], 600, "deps.log")
        if w["native"]: call(["bash","runtime/core/build.sh"],600,"build.log")
        interpreter = "node" if w["args"][0].endswith(".js") else sys.executable
        call([interpreter,*w["args"]],w["seconds"],"worker.log")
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
        message = sequence11.research_message(REG, w, state)
        dump(out/"communication.json", message)
        receipts = data.get("research_receipts", {}).copy()
        log = out / "worker.log"
        receipts[w["id"]] = {
            "source_revision": head, "execution_status": state["worker_status"],
            "communication_sha256": digest(out/"communication.json"),
            "log_sha256": digest(log) if log.is_file() else None,
            "actions_run": os.environ.get("GITHUB_RUN_ID"),
            "actions_attempt": os.environ.get("GITHUB_RUN_ATTEMPT"),
        }
        state["research_receipts"] = receipts
        phases = sequence11.manifest(REG)
        entrypoints = {entry["args"][0] for entry in REG}
        tracked = subprocess.check_output(
            ["git", "ls-files", "--", "research/challenges/ns*.py",
             "research/challenges/ns*.js", "research/challenges/irs*.py",
             "research/challenges/irs*.js", "research/navier_stokes/*.py",
             "research/navier_stokes/*.js"], cwd=ROOT, text=True).splitlines()
        dump(out/"joint-research.json", {
            "coordination_issue": "https://github.com/Frane12/DRNAS-GENESIS/issues/291",
            "obligation": "Bound critical feeding for all potential terminal centres on one unforced R3 trajectory",
            "routes": [{"id": route["id"], "scope": route["scope"],
                        "phase": phases[route["id"]], "source_revision": route["sha"],
                        "last_observation": receipts.get(route["id"])} for route in REG],
            "other_tracked_sources_to_review": sorted(set(tracked) - entrypoints),
            "theorem_import": "BLOCKED_PENDING_TYPED_REPLAY", "universal_regularity": "UNKNOWN",
        })
        dump(out/"ledger.json",state)
        print("NS_ORCH_RESULT",json.dumps({k:v for k,v in state.items() if k not in ("artifacts","research_receipts")}),flush=True)
    return 0 if state["worker_status"]=="EXECUTED_RESEARCH" else 1
def collect(a):
    """Verify pinned receipts and the two original scheduling decisions per worker."""
    expected = {w["id"]: w for w in REG if w.get("campaign") == "axial-height"}
    if a.pr_controls:
        expected = {i: expected[i] for i in ("R3-AXIAL-ANNULUS", "R3-AXIAL-HEIGHT04", "R3-Z-COLLAPSE02")}
    observed = {}
    for path in sorted(a.inputs.glob("*/communication.json")):
        folder = path.parent
        message = json.loads(path.read_text())
        name = message["producer"]
        if name not in expected:
            continue
        w = expected[name]
        ledger = json.loads((folder/"ledger.json").read_text())
        receipt = ledger["research_receipts"][name]
        if (name in observed or message != sequence11.research_message(REG, w, ledger)
                or message["execution_status"] != "EXECUTED_RESEARCH"
                or receipt["source_revision"] != w["sha"]
                or digest(path) != receipt["communication_sha256"]
                or digest(folder/"worker.log") != receipt["log_sha256"]):
            raise ValueError("inconsistent or duplicate research receipt: " + name)
        for artifact in message["evidence"]:
            evidence = (folder / artifact["path"]).resolve()
            if not evidence.is_relative_to((folder/"worker-evidence").resolve()) or digest(evidence) != artifact["sha256"]:
                raise ValueError("worker evidence mismatch: " + name)
        selection = IDS.index(name) + 1
        for label, code, clauses in (
                ("selection", 10, onehot()+[[-i] for i in range(1,len(REG)+1) if i != selection]),
                ("negative_control", 20, onehot()+[[1],[-1]])):
            cnf = folder/(label+".cnf")
            cert = folder/(label+".cert")
            if cnf.read_text() != dimacs(clauses):
                raise ValueError("wrong scheduler CNF: " + name)
            status = subprocess.check_output(
                [sys.executable, str(ROOT/"runtime/core/verify.py"), str(cnf), str(cert),
                 str(code), "--seconds", "15"], text=True, timeout=25)
            if json.loads(status)["status"] != {10:"SAT", 20:"UNSAT"}[code]:
                raise ValueError("scheduler certificate mismatch: " + name)
        observed[name] = {**receipt, "scope": w["scope"], "evidence": message["evidence"]}
    if observed.keys() != expected.keys():
        raise ValueError("missing campaign receipts: " + str(sorted(expected.keys()-observed.keys())))
    dump(a.out, {"routes": observed, "verified_scheduling_decisions": 2*len(observed),
                 "coordination_issue": "https://github.com/Frane12/DRNAS-GENESIS/issues/291",
                 "open_obligation": "Prove a trajectory-wide upper bound on critical feeding, including cancellation, shrinking height and moving cores",
                 "scope":"finite research only", "universal_regularity":"UNKNOWN"})
    print("Verified joint research receipts:", len(observed))

def main():
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest="action",required=True)
    q=sub.add_parser("plan");q.add_argument("--out",type=pathlib.Path,required=True)
    q.add_argument("--prior",type=pathlib.Path);q.add_argument("--only",choices=IDS);q.add_argument("--sequence",action="store_true")
    q.add_argument("--github-output",type=pathlib.Path)
    q=sub.add_parser("execute");q.add_argument("--out",type=pathlib.Path,required=True);q.add_argument("--worker",type=pathlib.Path,required=True)
    q=sub.add_parser("collect", help="replay the axial campaign receipts")
    q.add_argument("--inputs", type=pathlib.Path, required=True)
    q.add_argument("--out", type=pathlib.Path, required=True)
    q.add_argument("--pr-controls", action="store_true")
    a=p.parse_args()
    if a.action == "collect": return collect(a)
    return plan(a) if a.action=="plan" else execute(a)
if __name__=="__main__": sys.exit(main())
