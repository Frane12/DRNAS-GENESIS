#!/usr/bin/env python3
"""Researcher-facing gateway. Rich research context, strict native proof boundary.
No client-supplied certificate, executable code, shell expression or external path
is treated as a proof or executed by this gateway.
"""
import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import time
from uuid import uuid4

ROOT = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.path.insert(0, str(ROOT / "runtime/developer_kit"))
import bridge

VERSION = "drnas-research-1.0"
MAX_BYTES = 2_000_000
MAX_JOBS = 300
MAX_PHASES = 64
MAX_AXES = 8
ID = re.compile(r"[A-Za-z][A-Za-z0-9_-]{0,47}")
TOKEN = re.compile(r"\$param:([A-Za-z][A-Za-z0-9_-]{0,47})")
CLAIM = re.compile(r"[A-Z][A-Z0-9_]{0,79}")
EXACT = re.compile(r"[+-]?[0-9]{1,7}(?:/[1-9][0-9]{0,6})?")
CONDITIONS = {"always", "if_verified", "if_open"}

def require(ok, msg):
    if not ok:
        raise ValueError(msg)
def fields(obj, required, optional=()):
    require(type(obj) is dict, "Expected object")
    require(set(required) <= set(obj) <= set(required) | set(optional),
            "Missing or unsupported fields: " + str(sorted(set(obj) - set(required) - set(optional))))
def identifier(s):
    return type(s) is str and ID.fullmatch(s) is not None
def text(s, limit):
    return type(s) is str and 0 < len(s.strip()) <= limit
def seconds(s, limit):
    return type(s) in (int,float) and math.isfinite(s) and 0 < s <= limit
def digest_bytes(b):
    return sha256(b).hexdigest()
def save(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
def rational(v):
    require(type(v) in (str,int) and EXACT.fullmatch(str(v)), "Range requires exact bounded rational")
    return Fraction(v)
def axis_values(spec):
    if type(spec) is list:
        require(1 <= len(spec) <= MAX_JOBS, "Empty/oversized axis")
        require(all(type(v) in (str,int,bool) or v is None for v in spec),
                "Axis values must be exact JSON scalars; use rational strings")
        return spec
    fields(spec, ("start","stop","step","type"))
    require(spec["type"] in ("integer","rational"), "Range type must be integer or rational")
    a,b,d=(rational(spec[k]) for k in ("start","stop","step"))
    require(d != 0 and (b-a)*d >= 0, "Range direction mismatch")
    n=(b-a)//d+1
    require(1<=n<=MAX_JOBS, "Range expansion exceeds limit")
    vs=[a+i*d for i in range(n)]
    if spec["type"]=="integer":
        require(all(v.denominator==1 for v in vs), "Noninteger range")
        return [int(v) for v in vs]
    return [str(v) for v in vs]
def placeholders(obj):
    if type(obj) is str:
        m=TOKEN.fullmatch(obj)
        if m:return {m.group(1)}
        require(not obj.startswith("$param:"), "Malformed parameter token")
    if type(obj) is list:
        return set().union(*(placeholders(x) for x in obj))
    if type(obj) is dict:
        return set().union(*(placeholders(x) for x in obj.values()))
    return set()
def substitute(obj, values):
    if type(obj) is str:
        m=TOKEN.fullmatch(obj)
        if m:return values[m.group(1)]
    if type(obj) is list:return [substitute(x,values) for x in obj]
    if type(obj) is dict:return {k:substitute(v,values) for k,v in obj.items()}
    return obj

def compile_request(req):
    bridge.check_depth(req)
    fields(req, ("protocol","brief","phases"), ("context","assumptions","budget","parent_dossier_sha256"))
    require(req["protocol"]==VERSION, "Unsupported gateway protocol")
    require(text(req["brief"],20000), "Research brief required (max 20000 characters)")
    require(type(req.get("context",{})) is dict, "Context must be an object")
    if "parent_dossier_sha256" in req:
        require(type(req["parent_dossier_sha256"]) is str and
                re.fullmatch("[0-9a-f]{64}",req["parent_dossier_sha256"]), "Invalid parent dossier digest")
    assumptions=req.get("assumptions",[])
    require(type(assumptions) is list and len(assumptions)<=32 and
            all(text(x,1000) for x in assumptions),"Invalid assumptions")
    budget=req.get("budget",{})
    fields(budget, (), ("seconds","per_trial_seconds"))
    require(seconds(budget.get("seconds",600),3600),"Campaign budget must be in (0,3600]")
    require(seconds(budget.get("per_trial_seconds",60),600),"Trial budget must be in (0,600]")
    phases=req["phases"]
    require(type(phases) is list and 1<=len(phases)<=MAX_PHASES,"Invalid phase count")
    compiled=[]; seen=set(); total=0
    for phase in phases:
        fields(phase,("id","task"),("summary","assumptions","axes","depends_on",
                                    "when","claim","seconds","context"))
        name=phase["id"]
        require(identifier(name) and name not in seen,"Invalid or duplicate phase identifier")
        deps=phase.get("depends_on",[])
        require(type(deps) is list and all(identifier(d) for d in deps) and
                len(set(deps))==len(deps) and set(deps)<=seen,
                "Dependencies must name distinct earlier phases")
        when=phase.get("when","always")
        require(when in CONDITIONS,"Invalid phase condition")
        target=phase.get("claim")
        require(target is None or (type(target) is str and CLAIM.fullmatch(target)),"Invalid claim ID")
        require(when=="always" or (deps and target),"Conditional phase needs dependency and claim")
        require(type(phase.get("context",{})) is dict,"Phase context must be an object")
        cap=phase.get("seconds",budget.get("per_trial_seconds",60))
        require(seconds(cap,600),"Invalid phase budget")
        axes=phase.get("axes",{})
        require(type(axes) is dict and len(axes)<=MAX_AXES and
                all(identifier(k) for k in axes),"Invalid parameter axes")
        require(placeholders(phase["task"])==set(axes),"Each axis must bind a whole task value, with no unbound or unused axes")
        values=[axis_values(v) for v in axes.values()]
        count=math.prod(map(len,values))
        total+=count
        require(total<=MAX_JOBS,"Campaign expansion exceeds 300 jobs; split explicitly")
        jobs=[]
        for idx,combo in enumerate(product(*values)):
            bindings=dict(zip(axes,combo))
            task=substitute(phase["task"],bindings)
            proposal={"schema_version":"1.0","action":"execute",
                      "user_message":req["brief"],"summary":phase.get("summary",name),
                      "assumptions":phase.get("assumptions",assumptions),"task":task}
            try:
                bridge.validate(proposal)
                require(len(json.dumps(proposal,ensure_ascii=False).encode())<=bridge.MAX_INPUT_BYTES,
                        "Expanded proposal exceeds native CORE size limit")
            except (ValueError,TypeError,KeyError,RecursionError) as e:
                raise ValueError(f"Phase {name}, trial {idx+1}: {e}") from e
            jobs.append({"id":f"{name}-{idx+1:03d}","bindings":bindings,
                         "proposal":proposal})
        compiled.append({"id":name,"depends_on":deps,"when":when,"claim":target,
                         "seconds":cap,"jobs":jobs})
        seen.add(name)
    return compiled

def direct_verified_claims(result):
    if result.get("job_state")!="COMPLETED" or result.get("verdict") not in (
            "VERIFIED_CLAIMS","VERIFIED_COUNTEREXAMPLE"):
        return []
    return [c for c in result.get("claims",[]) if type(c) is dict and
            c.get("claim") and c.get("scope") and c.get("verifier")]
def condition(phase, previous):
    deps=[previous[k] for k in phase["depends_on"]]
    if any(p["state"]!="COMPLETED" for p in deps):return "DEPENDENCY_NOT_COMPLETED"
    if phase["when"]=="always":return None
    target=phase["claim"]
    if any(target in r["verified_claim_ids"] for p in deps for r in p["trials"]):
        return None if phase["when"]=="if_verified" else "CONDITION_FALSE"
    if phase["when"]=="if_verified":return "CONDITION_FALSE"
    # Open is an actual direct UNKNOWN, not a skipped job, error, timeout,
    # portfolio or unregistered research output.
    if all(r.get("job_state")=="COMPLETED" and r.get("verdict") in
           ("UNKNOWN","VERIFIED_CLAIMS","VERIFIED_COUNTEREXAMPLE")
           for p in deps for r in p["trials"]):
        return None
    return "DEPENDENCY_EVIDENCE_INCOMPLETE"

def native_run(proposal, folder, cap):
    inp=folder/"proposal.json";save(inp,proposal)
    p=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(inp),
                      "--out",str(folder/"core"),"--seconds",str(cap)],
                     cwd=ROOT,capture_output=True,text=True,timeout=cap+10)
    (folder/"stdout.log").write_text(p.stdout,encoding="utf-8")
    (folder/"stderr.log").write_text(p.stderr,encoding="utf-8")
    result=bridge.strict_json(p.stdout.encode())
    require(type(result) is dict,"Native response was not an object")
    return result

def execute(req,raw,compiled,out,operator_cap,runner=native_run):
    root=out.resolve()/("research-"+uuid4().hex);root.mkdir(parents=True)
    (root/"research_request.json").write_bytes(raw)
    save(root/"compiled_plan.json",compiled)
    limit=min(req.get("budget",{}).get("seconds",600),operator_cap)
    deadline=time.monotonic()+limit
    dossier={"protocol":VERSION,"request_sha256":digest_bytes(raw),
             "budget_seconds":limit,"context":req.get("context",{}),
             "parent_dossier_sha256":req.get("parent_dossier_sha256"),
             "phases":[],"status":"RUNNING",
             "claim_policy":"Direct native NHC claims only; nested campaign and portfolio evidence remains in full native response."}
    previous={}
    for phase in compiled:
        row={"id":phase["id"],"state":"COMPLETED","trials":[]}
        reason=condition(phase,previous)
        if reason:
            row.update(state="SKIPPED",reason=reason,
                       unexecuted=[j["id"] for j in phase["jobs"]])
        else:
            for idx,job in enumerate(phase["jobs"]):
                # Reserve the subprocess termination allowance within global deadline.
                remaining=deadline-time.monotonic()-10
                if remaining<=0:
                    row.update(state="INCOMPLETE",reason="GLOBAL_BUDGET",
                               unexecuted=[j["id"] for j in phase["jobs"][idx:]])
                    break
                folder=root/job["id"];folder.mkdir()
                t=time.monotonic()
                try:
                    result=runner(job["proposal"],folder,min(phase["seconds"],remaining))
                except (subprocess.TimeoutExpired,ValueError,TypeError,KeyError,OSError,RecursionError) as e:
                    result={"job_state":"FAILED","verdict":"NOT_RUN","claims":[],"reason":str(e)}
                save(folder/"response.json",result)
                claims=direct_verified_claims(result)
                trial={"id":job["id"],"bindings":job["bindings"],
                       "job_state":result.get("job_state"),"verdict":result.get("verdict"),
                       "reason":result.get("reason"),"verified_claim_ids":[c["claim"] for c in claims],
                       "verified_claims":claims,"response":job["id"]+"/response.json",
                       "response_sha256":digest_bytes((folder/"response.json").read_bytes()),
                       "seconds":round(time.monotonic()-t,3)}
                row["trials"].append(trial)
                if result.get("job_state")!="COMPLETED":row["state"]="INCOMPLETE"
                save(root/"checkpoint.json",{"previous":list(previous.values()),"current":row})
        previous[phase["id"]]=row;dossier["phases"].append(row)
        save(root/"dossier.json",dossier)
    dossier["status"]="COMPLETED" if all(p["state"]=="COMPLETED" or
            (p["state"]=="SKIPPED" and p.get("reason")=="CONDITION_FALSE")
            for p in dossier["phases"]) else "COMPLETED_WITH_OPEN_WORK"
    dossier["work"]=str(root)
    dossier["elapsed_seconds"]=round(limit-(deadline-time.monotonic()),3)
    save(root/"dossier.json",dossier)
    # External researcher gets all inputs, outputs and native capabilities.
    # Uncertified material is not promoted to a proof.
    feedback={"protocol":VERSION,"parent_dossier_sha256":digest_bytes((root/"dossier.json").read_bytes()),
              "request":req,"capabilities":capabilities(),"dossier":dossier,
              "responses":{r["id"]:bridge.strict_json((root/r["response"]).read_bytes())
                          for p in dossier["phases"] for r in p["trials"]}}
    save(root/"researcher_feedback.json",feedback)
    return dossier

def native_parity_runner(binary):
    """Explicit operator-selected C++ diagnostic path; no silent fallback."""
    sys.path.insert(0,str(ROOT/"native_core"))
    from adapter import NativeFourier
    from integration import ns_fourier as ns
    native=NativeFourier(binary)
    def run(proposal,folder,cap):
        if proposal["task"]["kind"]!="navier_stokes":
            return native_run(proposal,folder,cap)
        t=time.monotonic()
        try:
            _,_,field=ns.parse(proposal["task"])
            q=native.nonlinear(field,field,seconds=min(20,cap/4))
            require(q==ns.nonlinear(field,field),"C++ nonlinear parity mismatch")
            d=native.duhamel(q,seconds=min(20,cap/4))
            require(d==ns.duhamel(q),"C++ Duhamel parity mismatch")
            h=native.heat(d,seconds=min(20,cap/4))
            require(h==ns.heat(d),"C++ heat parity mismatch")
        except (RuntimeError,subprocess.TimeoutExpired,ArithmeticError,ValueError) as e:
            raise ValueError("Native Fourier preflight failed: "+str(e)) from e
        remaining=cap-(time.monotonic()-t)
        require(remaining>0,"Native preflight exhausted trial budget")
        result=native_run(proposal,folder,remaining)
        result["native_fourier_preflight"]={"status":"EXACT_PARITY","operations":["nonlinear","duhamel","heat"],
            "scope":"Initial finite Fourier reference only; native CORE/NHC receipt remains authoritative."}
        return result
    return run

def capabilities():
    return {"protocol":VERSION,"native":bridge.capabilities(),
            "limits":{"input_bytes":MAX_BYTES,"phases":MAX_PHASES,"expanded_jobs":MAX_JOBS,
                      "axes_per_phase":MAX_AXES,"campaign_seconds":3600,"trial_seconds":600},
            "conditions":sorted(CONDITIONS),"parameter_token":"$param:name",
            "context_policy":"Preserved in research request and feedback; only explicitly bound task fields affect native computation.",
            "claim_policy":"NHC is authoritative; free text/context cannot certify anything.",
            "natural_language_planner":"EXTERNAL_RESEARCHER_OR_ASSISTANT","native_fourier_adapter":"Optional operator-selected C++ parity preflight; proof remains existing NHC."}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    group=p.add_mutually_exclusive_group(required=True)
    group.add_argument("--capabilities",action="store_true")
    group.add_argument("--file",type=Path)
    p.add_argument("--validate-only",action="store_true")
    p.add_argument("--out",type=Path,default=Path("runs"))
    p.add_argument("--seconds",type=float,default=600)
    p.add_argument("--native-fourier",type=Path,help="Explicit C++ Fourier executable for NS parity preflight")
    a=p.parse_args()
    try:
        if a.capabilities:result=capabilities()
        else:
            require(seconds(a.seconds,3600),"Operator cap must be in (0,3600]")
            with a.file.open("rb") as f:raw=f.read(MAX_BYTES+1)
            require(len(raw)<=MAX_BYTES,"Research request exceeds 2 MB")
            req=bridge.strict_json(raw);compiled=compile_request(req)
            result=({"status":"VALIDATED","phases":len(compiled),
                     "expanded_jobs":sum(len(x["jobs"]) for x in compiled),
                     "plan":compiled} if a.validate_only else
                    execute(req,raw,compiled,a.out,a.seconds,runner=native_parity_runner(a.native_fourier) if a.native_fourier else native_run))
        print(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False));return 0
    except (ValueError,TypeError,KeyError,OSError,RecursionError) as e:
        print(json.dumps({"status":"REJECTED","error":str(e)},ensure_ascii=False));return 1
if __name__=="__main__":
    sys.exit(main())
