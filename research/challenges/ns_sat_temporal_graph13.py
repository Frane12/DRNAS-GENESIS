#!/usr/bin/env python3
"""ORCH13: actual DB Taylor and IRS periodic continuation archives.

No mixing of norms, data, clocks or R3/T3. Endpoint vorticity is an L2
bound conditional on the source analytic enclosure, not a BKM bound.
"""
import argparse,gzip,json,re,subprocess,sys,time
from pathlib import Path
from fractions import Fraction as Q
import ns_sat_relation_gate05 as g
import ns_sat_proof_chain11 as pc
import ns_sat_live_graph12 as lg
import ns_sat_feedback_clock14 as feedback

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
DB_PIN="b4ffb208ed4d2bd139943a61b4973546bd8a57a6"
IRS_PIN="6a0b3bf5422639b279e5f67f37cd5e36f57d4e2b"
ROUTES={"DB06-CONTROL":DB_PIN,"DB06-CYCLIC":DB_PIN,"DB06-REFINE":DB_PIN,
        "IRS06-CONTROL":IRS_PIN,"IRS06-HARD":IRS_PIN}
R=g.row
require=lg.require
read=lg.read
sha=lg.sha

def ledger(root,worker):
    data=read(root/"ledger.json")
    route=data["worker"]
    require(route in ROUTES and data["worker_sha"]==ROUTES[route] and lg.git_head(worker)==ROUTES[route],
            "foreign worker/revision")
    require(data["worker_status"]=="EXECUTED_RESEARCH","source worker did not finish")
    reg=[w for w in read(HERE/"ns_sat_workers.json") if w["id"]==route]
    require(len(reg)==1 and reg[0]["sha"]==ROUTES[route] and reg[0]["scope"]==data["scope"],
            "scope/route mismatch")
    evidence={}
    for e in data["artifacts"]:
        rel=Path(e["path"])
        require(not rel.is_absolute() and ".." not in rel.parts and rel.parts and rel.parts[0]=="worker-evidence",
                "unsafe artifact path")
        p=root/rel
        require(p.is_file() and p.resolve().is_relative_to(root) and not p.is_symlink(),
                "invalid artifact")
        require(str(rel) not in evidence and sha(p)==e["sha256"],"artifact hash drift")
        evidence[str(rel)]=e["sha256"]
    return data,reg[0],evidence

def check_file(root,p,evidence):
    lg.check_file(root,p,evidence)

def arguments(reg):
    args=reg["args"][1:]
    require(len(args)%2==0 and all(args[i].startswith("--") for i in range(0,len(args),2)),
            "unexpected pinned worker arguments")
    return dict(zip(args[::2],args[1::2]))

def source_gate(root,folder,stem,margin,strict,verdict,record,evidence,suffixes,keys):
    """Rebuild exact affine assumptions and replay all 3 original decisions."""
    rows=g.eq(s=1,constant=-margin);claim=R(strict,s=1)
    true=margin>0 if strict else margin>=0
    expected="ENTAILED_SCOPED" if true else "REFUTED_SCOPED"
    require(verdict==expected,"source gate verdict drift")
    if record is not None:
        require(record["verdict"]==expected and Q(record["margin"])==margin,"source gate margin drift")
    statuses=("SAT","SAT" if true else "UNSAT","UNSAT" if true else "SAT")
    for suffix,key,inputs,status in zip(suffixes,keys,(rows,rows+[claim],rows+[g.negate(claim)]),statuses):
        name=stem+suffix
        hashes={}
        for ext,field in ((".cnf","cnf_sha256"),(".cert","certificate_sha256"),(".theory.json","theory_sha256")):
            p=folder/(name+ext);check_file(root,p,evidence);hashes[field]=sha(p)
        actual=dict(status=status,**hashes)
        if record is not None:
            require(all(record[key].get(k)==v for k,v in actual.items()),"source receipt hash drift")
        pc.replay_decision(folder,name,inputs,actual)
    return 3

def db_gate(root,folder,stem,margin,verdict,record,evidence):
    return source_gate(root,folder,stem,margin,True,verdict,record,evidence,
                       ("_base","_claim","_neg"),("base","claim","negation"))

def irs_gate(root,folder,stem,margin,strict,record,evidence):
    return source_gate(root,folder,stem,margin,strict,record["verdict"],record,evidence,
                       ("_premises","_claim","_negation"),("premises","claim","negation"))

def db_selection(root,folder,stem,options,decision,selected,evidence):
    valid=[i for i,o in enumerate(options,1) if o.get("gate",{}).get("verdict")=="ENTAILED_SCOPED"]
    require(valid,"selected step had no admissible alternative")
    floor=min(Q(options[i-1]["total_error"]) for i in valid)
    pool={i for i in valid if Q(options[i-1]["total_error"])==floor}
    src=folder/(stem+".cnf");cert=folder/(stem+".cert")
    for p,k in ((src,"cnf_sha256"),(cert,"certificate_sha256")):
        check_file(root,p,evidence);require(sha(p)==decision[k],"selection receipt drift")
    require(decision["native"]=="SAT" and decision["verdict"]=="AUTHORIZED" and
            decision["chosen"]==selected and set(decision["eligible"])==pool and
            src.read_text()==lg.encode(len(options),pool),"selection CNF mismatch")
    p=subprocess.run([sys.executable,str(ROOT/"runtime/core/verify.py"),str(src),str(cert),
                      "10","--seconds","15"],text=True,capture_output=True,timeout=25)
    require(p.returncode==0 and json.loads(p.stdout)["status"]=="SAT","source selection replay failed")
    tokens=cert.read_text().split()
    require(tokens[0]=="v" and [int(v) for v in tokens[1:] if int(v)>0]==[selected+1],
            "wrong selected polynomial")
    return 1

def replay_db(root,worker,data,reg,evidence,check):
    import numpy as np
    import ns_sat_db_continuation06 as db
    require(Path(db.__file__).resolve().is_relative_to(worker),"foreign DB replay module")
    args=arguments(reg);case=args["--case"];ratio=args["--ratio"]
    K=int(args["--K"]);L=int(args["--L"])
    orders=sorted(set(map(int,args["--orders"].split(","))))
    folder=root/"worker-evidence"/reg["outputs"][0]
    sp=folder/"summary.json";check_file(root,sp,evidence);s=read(sp)
    require((s["case"],s["ratio"],s["K"],s["L"],s["orders"])==(case,ratio,K,L,orders),"DB case mismatch")
    methods={j:db.ShellTaylor(K,j) for j in orders};sh=db.Shells(K,L)
    b=methods[orders[0]].s.initial(Q(ratio),case)
    Y=[Q(0)]*(L+1);t=Q(0)
    ref=methods[orders[0]].s.norms(b,db.D,True);err=Q(0);total=ref
    initial=folder/"initial_gate.json";check_file(root,initial,evidence);ig=read(initial)
    decisions=db_gate(root,folder,"initial_strict_entry",2-ref,ig["verdict"],ig,evidence)
    entered=ig["verdict"]=="ENTAILED_SCOPED"
    polys=0;min_margin=None;used=[]
    require(len(s["chain"])==s["accepted"]<=int(args["--maxsteps"]),"DB prefix count")
    for step,row in enumerate(s["chain"]):
        check()
        require(not entered and Q(row["start"])==t and list(map(Q,row["incoming"]))==Y,
                "disconnected DB prefix or step after strict entry")
        name=row["archive"]
        require(re.fullmatch(r"step_%03d_try_[0-3]\.json"%step,name) is not None,"unexpected step archive")
        ap=folder/name;check_file(root,ap,evidence);archive=read(ap);used.append(sha(ap))
        require(Q(archive["t"])==t and list(map(Q,archive["incoming"]))==Y and
                row["decision"]==archive["decision"],"DB archive continuity")
        dt=Q(archive["h"]);require(dt>0 and dt.numerator==1 and Q(row["end"])==t+dt,"DB time mismatch")
        H=dt.denominator
        opts=archive["options"]
        require([o["order"] for o in opts]==orders,"DB candidate order mismatch")
        selected=row["selected"];require(type(selected) is int and 0<=selected<len(opts),"invalid selected index")
        objects={}
        for idx,o in enumerate(opts):
            check()
            if "gate" not in o:
                require(idx!=selected,"selected unknown comparison")
                continue # UNKNOWN alternatives are not mathematical exclusions.
            j=o["order"];stem=ap.stem+"_p"+str(j)
            require(o["polynomial"]==stem+".npz","foreign polynomial archive")
            npz=folder/o["polynomial"];check_file(root,npz,evidence)
            require(sha(npz)==o["polynomial_sha256"],"polynomial hash drift")
            with np.load(npz,allow_pickle=False) as z:
                cs=list(z["cs"]);end=z["end"]
            U=list(map(Q,o["caps"]))
            audit=db.verify_polynomial(sh,methods[j],cs,end,b,Y,U,H)
            require(audit is not None,"Taylor full residual replay failed")
            for key,expected in (("endpoint",audit["E"]),("peaks",audit["peak"]),
                                 ("rates",audit["q"]),("forcing",audit["f"])):
                require(list(map(Q,o[key]))==list(expected),"DB comparison field drift: "+key)
            require([[Q(v) for v in r] for r in o["residual_shell_coeff"]]==
                    [[Q(v) for v in r] for r in audit["RR"]],
                    "full residual shell coefficient drift")
            require((Q(o["total_error"]),Q(o["ref"]),Q(o["tail_cap"]),Q(o["residual_integral"]))==
                    (audit["err"],audit["ref"],audit["tail_cap"],audit["residual_integral"]),
                    "DB arithmetic drift")
            decisions+=db_gate(root,folder,stem,audit["margin"],o["gate"]["verdict"],o["gate"],evidence)
            polys+=1;objects[idx]=(end,audit)
        decisions+=db_selection(root,folder,ap.stem+"_selection",opts,archive["decision"],selected,evidence)
        require(selected in objects,"missing selected polynomial")
        end,audit=objects[selected]
        require(audit["margin"]>0 and opts[selected]["order"]==row["order"],"invalid strict barrier")
        ref=audit["ref"];err=audit["err"];total=ref+err
        require((Q(row["reference_Xminus"]),Q(row["error_Xminus"]),Q(row["total_Xminus"]),
                 Q(row["infinite_tail_cap"]),list(map(Q,row["outgoing"])))==
                (ref,err,total,audit["tail_cap"],audit["E"]),"DB handoff drift")
        decisions+=db_gate(root,folder,ap.stem+"_strict_entry",2-total,row["tail_gate"],None,evidence)
        entered=row["tail_gate"]=="ENTAILED_SCOPED"
        min_margin=audit["margin"] if min_margin is None else min(min_margin,audit["margin"])
        t+=dt;b=end;Y=audit["E"]
    require(t==Q(s["time"]) and Y==list(map(Q,s["carried_error"])) and entered is s["strict_entry"],
            "DB summary not reconstructed")
    return dict(route=data["worker"],worker_sha=DB_PIN,scope="T3_DB11_SPECIFIED_DATUM_XMINUS_PREFIX",
        equation="unforced periodic NS; DB11 normalization",case=case,ratio=ratio,K=K,L=L,
        source_summary_sha256=sha(sp),prefix_archive_hashes=used,
        clock="DB rational time",norm="DB Xminus (not H1 or vorticity sup norm)",
        endpoint=str(t),error_upper=str(err),reference_upper=str(ref),norm_upper=str(total),
        tail_quantity=str(total),threshold="2",tail_eligible=entered,
        accepted_intervals=s["accepted"],polynomials_replayed=polys,
        min_barrier_margin=None if min_margin is None else str(min_margin),
        source_native_decisions_replayed=decisions,analytic_status="CONDITIONAL_ON_DB11_COMPARISON_LEMMA")

def replay_irs(root,worker,data,reg,evidence,check):
    # Source module loads its own exact Fourier integration package.
    import irs36_bulk_adaptive as irs
    from integration import ns62 as h
    require(Path(irs.__file__).resolve().is_relative_to(worker) and
            Path(h.__file__).resolve().is_relative_to(worker),"foreign IRS replay module")
    args=arguments(reg);case=int(args["--case"])
    folder=root/"worker-evidence"/reg["outputs"][0]
    sp=folder/"summary.json";check_file(root,sp,evidence);s=read(sp)
    task=read(worker/"research/challenges/DRNAS_IRS_19_TEMPORAL.json")["task"]["tasks"][case]
    nu,order,w=irs.ns.parse(task);require(order==3,"unexpected IRS order")
    require(s["case"]==case and s["route"]==args["--route"] and s["goal"]==int(args["--goal"]) and
            s["task_sha256"]==irs.ns61.digest(task),"IRS task mismatch")
    state=irs.ns.initial(w);x=Q(0);i=0;last=None
    initial_budget=feedback.initial_budget(state)
    patches=sorted(folder.glob("patch-*.json.gz"))
    require(len(patches)==len(s["patches"]),"IRS patch count mismatch")
    decisions=0;used=[];peak=Q(0)
    for path,reported in zip(patches,s["patches"]):
        check();check_file(root,path,evidence)
        require(path.name=="patch-%04d.json.gz"%i,"disconnected IRS certificate filename")
        with gzip.open(path,"rt") as f:cert=json.load(f)
        require(cert["start"]==i and Q(cert["incoming_H1"])==x and Q(cert["proof"]["initial_H1_error_upper"])==x,
                "IRS incoming state/error mismatch")
        next_state,carried,end=irs.base.replay(cert,state,x,i,check)
        require(i<end<=i+cert["requested"] and end==i+len(cert["steps"]),"IRS step continuity")
        ep=cert["endpoint"]
        bound=Q(cert["proof"]["endpoint_H1_error_upper"]);jump=Q(ep["handoff_H1_jump_upper"])
        critical=min(Q(ep["critical_A_before_rounding_upper"]),Q(ep["critical_A_after_rounding_upper"]))
        require(bound>=0 and jump>=0 and carried>=bound+jump and carried==Q(ep["carried_H1_error_upper"]),
                "IRS error handoff drift")
        gdir=folder/"native_gate";stem="patch_%04d"%i
        gp=gdir/(stem+".json");check_file(root,gp,evidence);gate=read(gp)
        require(gate==reported["native_gate"] and gate["start"]==i and gate["end"]==end and
                (Q(gate["incoming"]),Q(gate["endpoint_error"]),Q(gate["rounding_jump"]),Q(gate["carried"]))==
                (x,bound,jump,carried),"IRS source receipt drift")
        require(reported["start"]==i and reported["end"]==end and Q(reported["carried_H1"])==carried
                and reported["tail_gate"] is ep["tail_gate"],"IRS patch summary mismatch")
        decisions+=irs_gate(root,gdir,stem+"_advance",Q(end-i),True,gate["advancement"],evidence)
        decisions+=irs_gate(root,gdir,stem+"_handoff",carried-bound-jump,False,gate["handoff"],evidence)
        decisions+=irs_gate(root,gdir,stem+"_tail",Q(1,3)-critical,True,gate["tail"],evidence)
        require(ep["tail_gate"] is (critical<Q(1,3)),"IRS tail condition drift")
        peak=max(peak,Q(cert["proof"]["peak_H1_error_upper"]))
        used.append(sha(path));state,x,i=next_state,carried,end;last=ep
    require(i==s["certified_fine_steps"] and x==Q(s["carried_H1_error_upper"]) and
            Q(s["endpoint_z"])==irs.prev.z_at(i),"IRS summary not reconstructed")
    require(last is not None and i>0,"no nonempty IRS prefix to export")
    critical=min(Q(last["critical_A_before_rounding_upper"]),Q(last["critical_A_after_rounding_upper"]))
    require(Q(s["critical_A_upper"])==critical,"IRS final threshold drift")
    # Mean-zero solenoidal Fourier state in normalized coordinates:
    # Parseval gives ||curl U||_2 = ||grad U||_2, volume-normalized.
    for (k,phase),v in state.items():
        require(k!=irs.ns.ZERO and irs.ns.dot(k,v)==0,"non-solenoidal endpoint reference")
    ref=h.renewal_h1(state)
    require(ref>=0 and x>=0,"invalid H1 cap")
    return dict(route=data["worker"],worker_sha=IRS_PIN,scope="T3_IRS37_SPECIFIED_DATUM_H1_PREFIX",
        equation="unforced periodic NS, U=u/nu, tau=nu*t",case=case,task_sha256=s["task_sha256"],
        viscosity=str(nu),source_summary_sha256=sha(sp),prefix_archive_hashes=used,
        clock="IRS exact fine-index, z=exp(-tau/2)",endpoint=str(i),endpoint_z=s["endpoint_z"],
        norm="volume-normalized L2 curl U at certified endpoint, via gradient seminorm",
        error_upper=str(x),reference_upper=str(ref),norm_upper=str(ref+x),
        tail_quantity=str(critical),threshold="1/3",tail_eligible=bool(last["tail_gate"]),
        accepted_intervals=len(patches),polynomials_replayed=0,peak_H1_error_upper=str(peak),
        source_native_decisions_replayed=decisions,analytic_status="CONDITIONAL_ON_IRS_RENEWAL_ENCLOSURE",
        energy_feedback=feedback.endpoint_budget(initial_budget,state,x,ref+x))

def graph(out,facts,seconds):
    """Use one identical, explicit endpoint scope across dependent nodes."""
    endpoint,err,ref,upper,tail,threshold=(Q(facts[k]) for k in
        ("endpoint","error_upper","reference_upper","norm_upper","tail_quantity","threshold"))
    require(err>=0 and ref>=0 and upper==err+ref,"invalid derived endpoint cap")
    require(facts["tail_eligible"] is (tail<threshold),"strict threshold mismatch")
    # e is the unknown exact norm; h,z are nonnegative error and reference
    # upper bounds; e<=h+z is the conditional triangle/Parseval premise.
    # I is the *source sufficient-test quantity*, not e or an exact PDE norm.
    base=g.eq(s=1,constant=-endpoint)+g.eq(h=1,constant=-err)+g.eq(z=1,constant=-ref)+g.eq(I=1,constant=-tail)
    base += [R(e=1),R(e=-1,h=1,z=1)]
    nodes=[
      ("prefix_endpoint_nonnegative",(),R(s=1),"ENTAILED_SCOPED"),
      ("carried_error_nonnegative",("prefix_endpoint_nonnegative",),R(h=1),"ENTAILED_SCOPED"),
      ("reference_plus_error_cap",("carried_error_nonnegative",),R(e=-1,constant=upper),"ENTAILED_SCOPED"),
      ("strict_tail_entry",("prefix_endpoint_nonnegative",),R(True,I=-1,constant=threshold),
       "ENTAILED_SCOPED" if facts["tail_eligible"] else "REFUTED_SCOPED"),
    ]
    semantics={"s":facts["clock"],"h":"carried error upper bound","z":"reference norm upper bound",
               "e":facts["norm"],"I":"source sufficient tail-test quantity"}
    admitted={};messages={};failures=[];blocked=[];results=[]
    out.mkdir()
    for name,parents,claim,expected in nodes:
        if any(p not in admitted for p in parents):
            blocked.append(name);continue
        try:
            rows=list(base)
            for parent in parents:
                pm,pr,c=messages[parent]
                rows.append(lg.replay(out,parent,pm,pr,c,"ENTAILED_SCOPED"))
            msg={"schema":"DRNAS_NS_TEMPORAL_AFFINE_V1","source_facts":facts,"node":name,
                 "parents":list(parents),"scope":facts["scope"],"semantics":semantics,
                 "consumer_revision":lg.git_head(ROOT),"consumer_sha256":sha(Path(__file__)),
                 "rows":pc.canonical_rows(rows),"claim":pc.canonical_rows([claim])[0]}
            c=lg.emit(out,name,msg,rows,claim,expected,seconds)
            results.append({"id":name,"verdict":expected,"export":c is not None})
            if c is not None:
                admitted[name]=c;messages[name]=(msg,rows,claim)
        except (ValueError,KeyError,OSError,RuntimeError,AssertionError,subprocess.SubprocessError) as err:
            failures.append({"node":name,"reason":str(err)})
    # Refuting a sufficient entry inequality must not imply blow-up or block
    # independent finite-prefix conclusions. Test wrong domain/norm/datum.
    rejected=0
    if "reference_plus_error_cap" in messages:
        m,rows,claim=messages["reference_plus_error_cap"]
        for bad in (dict(m,scope="R3"),
                    dict(m,semantics=dict(semantics,e="vorticity L-infinity")),
                    dict(m,source_facts=dict(facts,case="foreign"))):
            try:lg.replay(out,"reference_plus_error_cap",bad,rows,claim,"ENTAILED_SCOPED")
            except ValueError:rejected+=1
            else:raise ValueError("foreign scope/norm/datum accepted")
    return dict(relations=results,blocked=blocked,failures=failures,foreign_messages_rejected=rejected,
                conditional_relations=sum(r["export"] for r in results),
                tail_refuted=any(r["id"]=="strict_tail_entry" and not r["export"] for r in results))

def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--orchestrator-dir",type=Path,required=True)
    p.add_argument("--worker",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--replay-budget",type=int,default=2400);p.add_argument("--seconds",type=float,default=10)
    p.add_argument("--feedback-out",type=Path)
    a=p.parse_args()
    root=a.orchestrator_dir.resolve();worker=a.worker.resolve();out=a.out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    data,reg,evidence=ledger(root,worker)
    deadline=time.monotonic()+a.replay_budget
    def check():
        if time.monotonic()>=deadline:raise TimeoutError("temporal replay budget")
    sys.path.insert(0,str(worker/"research/challenges"))
    sys.path.insert(0,str(worker/"runtime/core"))
    isdb=data["worker"].startswith("DB06-")
    facts=(replay_db if isdb else replay_irs)(root,worker,data,reg,evidence,check)
    result=graph(out/"graph",facts,a.seconds)
    summary=dict(route=data["worker"],scope=facts["scope"],accepted_intervals=facts["accepted_intervals"],
        endpoint=facts["endpoint"],norm=facts["norm"],norm_upper=facts["norm_upper"],
        polynomials_replayed=facts["polynomials_replayed"],source_native_decisions_replayed=facts["source_native_decisions_replayed"],
        tail_eligible=facts["tail_eligible"],**result,universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    g.dump(out/"summary.json",dict(summary,source_facts=facts))
    print("NS_ORCH13_SUMMARY",json.dumps(summary),flush=True)
    if result["failures"] or result["blocked"] or len(result["relations"])!=4 or result["foreign_messages_rejected"]!=3:
        raise RuntimeError("temporal proof graph incomplete; preserve independent research evidence")
    if a.feedback_out is not None:
        require(not isdb,"IRS H1 feedback adapter cannot consume DB Xminus")
        feedback.run(a.feedback_out.resolve(),facts,out/"graph",a.seconds)
if __name__=="__main__":main()
