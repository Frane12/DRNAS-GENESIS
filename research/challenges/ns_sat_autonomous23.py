#!/usr/bin/env python3
"""ORCH23: autonomous, evidence-driven R3 research frontier.

Typed experiments generated from audited outcomes, not arbitrary executable
code. The persistent checkpoint is scheduling memory, never theorem evidence.
"""
import argparse
import collections
import copy
import hashlib
import itertools
import json
import math
import sys
from fractions import Fraction as Q
from pathlib import Path
import ns_sat_time_adaptive22 as time22
import ns_sat_adaptive_decomposition18 as old

g,lg,require=old.g,old.lg,old.require
ROOT=old.ROOT
GOAL="R3_GLOBAL_REGULARITY_RESEARCH"
SCOPE="R3_AUTONOMOUS_REFERENCE_FRONTIER_CONDITIONAL"
SCHEMA="DRNAS_NS_AUTONOMOUS_MEMORY23_V1"
MAX_STAGES=4
MAX_DEPTH=5
MAX_HISTORY=2048
R=g.row

def fingerprint(x):
    return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(",",":")).encode()).hexdigest()

def operator_fingerprint():
    files=(Path(__file__),Path(time22.__file__),Path(old.__file__),
           Path(time22.mixed.__file__),Path(time22.frontier.__file__),
           Path(time22.mixed.hel.__file__),Path(g.__file__),Path(lg.__file__),
           Path(old.pc.__file__),Path(old.core.__file__))
    return fingerprint([lg.sha(p) for p in files])

def rat(v):
    require(isinstance(v,str),"rational must be canonical text")
    x=Q(v)
    require(str(x)==v and max(x.numerator.bit_length(),x.denominator.bit_length())<=4096,
            "noncanonical or excessive rational")
    return x

def decay(x):
    require(x>=0,"negative time")
    p=sum((x**j/Q(math.factorial(j)) for j in range(5)),Q(0))
    k=min(512,x//Q(7,10))
    return min(time22.exp_decay(x),1/p,Q(1,2**k))

def window(x):
    require(x>=0,"negative interval")
    if x<=1:return x-x*x/2+x*x*x/6
    B=time22.exp_growth(x)
    return 1-1/B if B is not None else Q(1)

def growth(H):
    K=time22.K;k=H//K;r=H-k*K
    if k>4096:return None
    polynomial=sum((r**j/Q(math.factorial(j)) for j in range(5)),Q(0))
    tail=r**5/(120*(1-r/6))
    return min(time22.exp_growth(H),2**k*(polynomial+tail))

def tight_stage(atoms,pairs,mask,start,end,eps,b,a):
    ids=[i for i in range(len(atoms)) if mask&(1<<i)]
    c=1-b/2-a
    require(c>0 and b>0 and a>=0 and (a>0 or not ids) and eps>=0,
            "invalid tight stage")
    J=F=V=Q(0);ledger=[]
    for i,j in itertools.product(ids,repeat=2):
        p=pairs[i*len(atoms)+j];lam=Q(p["rate"])
        f=decay(lam*start)*(Q(1) if end is None else window(lam*(end-start)))
        J+=Q(p["J"])*f;F+=Q(p["F"])*f
        ledger.append(dict(i=i,k=j,integral_factor=str(f)))
    for i in ids:
        x=atoms[i]
        V+=x["m"]*decay(x["L"]**2*start)*(Q(1) if end is None else window(x["U"]**2*(end-start)))
    H=J/(4*a) if ids else Q(0);B=growth(H)
    X=None if B is None else B*(eps+F);valid=X is not None and X<b
    return dict(mask=mask,start=str(start),end=None if end is None else str(end),
        epsilon=str(eps),b=str(b),a=str(a),c=str(c),J=str(J),F=str(F),V=str(V),H=str(H),
        B=None if B is None else str(B),Xstar=None if X is None else str(X),
        Y=str(X/c) if valid else None,ledger=ledger,admitted=valid)

def audit_tight(atoms,pairs,row,mask,start,end,eps,b,a):
    # Independent rational reconstruction of the refined heat factors.
    require((row["mask"],Q(row["start"]),None if row["end"] is None else Q(row["end"]),
             Q(row["epsilon"]),Q(row["b"]),Q(row["a"]))==(mask,start,end,eps,b,a),
            "tight stage identity drift")
    c=(2-b-2*a)/2
    require(c>0 and Q(row["c"])==c,"tight dissipation drift")
    ids={i for i in range(len(atoms)) if (mask>>i)&1}
    selected=[p for p in pairs if p["i"] in ids and p["k"] in ids]
    require(len(selected)==len(ids)**2==len(row["ledger"]),"tight pair lost")
    def D(x):
        return min(Q(1,2**min(512,x//1)),2/(2+2*x+x*x),
                   24/(24+24*x+12*x*x+4*x**3+x**4),
                   Q(1,2**min(512,(10*x)//7)))
    def W(x):
        if x<=1:return x*(6-3*x+x*x)/6
        k=x//time22.K
        if k>4096:return Q(1)
        return 1-(1-x+k*time22.K)/2**k
    J=F=Q(0)
    for p,z in zip(selected,row["ledger"]):
        i,j=p["i"],p["k"];lam=atoms[i]["L"]**2+atoms[j]["L"]**2
        require((z["i"],z["k"],Q(p["rate"]))==(i,j,lam),"tight pair identity")
        w=D(lam*start)*(Q(1) if end is None else W(lam*(end-start)))
        require(Q(z["integral_factor"])==w,"tight heat factor drift")
        J+=Q(p["J"])*w;F+=Q(p["F"])*w
    V=sum((atoms[i]["m"]*D(atoms[i]["L"]**2*start)*
           (Q(1) if end is None else W(atoms[i]["U"]**2*(end-start))) for i in ids),Q(0))
    H=J/(4*a) if ids else Q(0)
    require(tuple(Q(row[z]) for z in ("J","F","V","H"))==(J,F,V,H),"tight ledger drift")
    k=H//time22.K
    if k>4096:
        require(row["B"] is None and row["Xstar"] is None and row["Y"] is None
                and row["admitted"] is False,"growth budget promoted")
        return False
    r=H-k*time22.K
    p=(24+24*r+12*r*r+4*r**3+r**4)/24
    B=2**k*min(1/(1-r),p+r**5/(20*(6-r)))
    X=B*(eps+F);valid=X<b
    require(Q(row["B"])==B and Q(row["Xstar"])==X and row["admitted"] is valid
            and row["Y"]==(str(X/c) if valid else None),"tight strict bound drift")
    return valid

class Engine:
    def __init__(self):
        self.targets={t["case"]:t for t in time22.targets()}
        require(len(self.targets)==len(time22.targets()),"duplicate descriptor")
        self.target_hashes={k:fingerprint(v) for k,v in self.targets.items()}
        self.sources={}
        for name,t in self.targets.items():
            atoms,tau,raw,pairs=time22.source_pairs(t)
            require(len(pairs)==len(atoms)**2,"incomplete source pairs")
            self.sources[name]=(atoms,tau,raw,pairs)
        self.operator_sha=operator_fingerprint()
        self.rows={}
        self.history=[]
        self.seeds=[]
        self.used=set()

    def validate(self,task):
        require(set(task)=={"case","descriptor_sha256","stages"},"foreign experiment fields")
        name=task["case"]
        require(name in self.targets and task["descriptor_sha256"]==self.target_hashes[name],
                "descriptor changed")
        atoms=self.sources[name][0];n=len(atoms)
        stages=task["stages"]
        require(isinstance(stages,list) and 1<=len(stages)<=MAX_STAGES,"stage budget")
        start=Q(0);prev=(1<<n)-1
        for i,s in enumerate(stages):
            require(set(s)=={"mask","end","b","a","method"},"foreign stage fields")
            m=s["mask"];b,a=rat(s["b"]),rat(s["a"])
            require(type(m) is int and 0<=m<2**n and m&prev==m,
                    "invalid or increasing reference mask")
            require(b>0 and a>=0 and 1-b/2-a>0 and (a>0 or m==0),"invalid parameters")
            require(s["method"] in ("coarse","tight"),"unreviewed operator")
            if i==len(stages)-1:
                require(s["end"] is None,"schedule must cover infinity")
            else:
                end=rat(s["end"]);require(end>start,"noncontiguous time")
                start=end
            prev=m
        return fingerprint(task)

    def evaluate(self,task):
        key=self.validate(task);atoms,tau,raw,pairs=self.sources[task["case"]]
        start=Q(0);prev=None;records=[];I=V=Q(0);reason=None
        for i,s in enumerate(task["stages"]):
            mask=s["mask"];b,a=Q(s["b"]),Q(s["a"])
            end=None if s["end"] is None else Q(s["end"])
            if prev is None:
                dropped=Q(0);eps=time22.initial_error(atoms,tau,mask)
                require(eps==tau+sum((x["m"] for j,x in enumerate(atoms)
                                      if not (mask>>j)&1),Q(0)),"lost initial remainder")
            else:
                dropped=time22.dropped(atoms,prev["mask"],mask,start)
                direct=Q(0)
                for j,x in enumerate(atoms):
                    if (prev["mask"]^mask)&(1<<j):
                        z=x["L"]**2*start
                        direct+=x["m"]*min(Q(1,2**min(512,z//1)),2/(2+2*z+z*z))
                require(dropped==direct,"lost dropped atom")
                eps=Q(prev["Xstar"])+dropped
            if s["method"]=="coarse":
                row=time22.stage(atoms,pairs,mask,start,end,eps,b,a)
                valid=time22.audit_stage(atoms,pairs,row,mask,start,end,eps,b,a)
            else:
                row=tight_stage(atoms,pairs,mask,start,end,eps,b,a)
                valid=audit_tight(atoms,pairs,row,mask,start,end,eps,b,a)
            records.append(dict(method=s["method"],dropped_cap=str(dropped),stage=row))
            if not valid:
                if eps>=b:reason="ENTRY_CAP" if i==0 else "HANDOFF_CAP"
                elif row["Xstar"] is None:reason="COMPUTATION_BUDGET"
                elif eps+Q(row["F"])>=b:reason="NONLINEAR_DEFECT"
                else:reason="GROWTH_BUDGET"
                break
            I+=Q(row["Y"]);V+=Q(row["V"]);prev=row;start=end
        admitted=reason is None
        require(not admitted or len(records)==len(task["stages"]),"partial schedule promoted")
        failed=records[-1]["stage"] if not admitted else None
        ratio=None if admitted or failed["Xstar"] is None else str(Q(failed["Xstar"])/Q(failed["b"]))
        return dict(task_id=key,case=task["case"],scope=SCOPE,descriptor_scope=self.targets[task["case"]]["scope"],
            records=records,admitted=admitted,status="ADMITTED_CONDITIONAL" if admitted else "UNKNOWN_CATALOG",
            reason="CERTIFIED_SCHEDULE" if admitted else reason,
            failure_stage=None if admitted else len(records)-1,
            completed_stages=len(records) if admitted else len(records)-1,
            failure_ratio=ratio,error_clock=str(I) if admitted else None,
            reference_clock=str(V) if admitted else None,clock=str(I+V) if admitted else None,
            registered_nhc_certificate=False,universal_regularity="UNKNOWN")

    @staticmethod
    def compact(row):
        return {k:row[k] for k in ("task_id","case","status","reason","failure_stage",
                                  "completed_stages","failure_ratio","clock")}

    def from_spec(self,name,spec):
        mode,m,m2,T,b,a,b2,a2=spec
        stages=[dict(mask=m,end=None if T is None else str(T),b=str(b),a=str(a),method="coarse")]
        if mode=="handoff":
            stages.append(dict(mask=m2,end=None,b=str(b2),a=str(a2),method="coarse"))
        return dict(case=name,descriptor_sha256=self.target_hashes[name],stages=stages)

    def bootstrap(self):
        # Seed from the live ORCH22 operator, not from invented result labels.
        # The catalog ranking is a heuristic; chosen seeds are independently
        # evaluated and native-authorized in the loop.
        for name,(atoms,tau,raw,pairs) in self.sources.items():
            def key(item):
                spec,row=item
                if row["admitted"]:return (0,Q(row["clock"]),0)
                r=row["second"] if row["second"] is not None else row["first"]
                ratio=Q(r["Xstar"])/Q(r["b"]) if r["Xstar"] is not None else Q(2**8192)
                return (1,ratio,-int(row["second"] is not None))
            specs=list(time22.specs(atoms))
            spec,row=min(((s,time22.candidate(atoms,tau,pairs,s)) for s in specs),key=key)
            require(time22.audit(atoms,tau,pairs,spec,row)==row["admitted"],"seed audit")
            task=self.from_spec(name,spec);res=self.evaluate(task)
            require(res["admitted"]==row["admitted"] and res["clock"]==row["clock"],
                    "ORCH22 seed equivalence")
            self.seeds.append(dict(task=task,prediction=res["status"],baseline_catalog_size=len(specs)))

    def derive(self,task,row):
        """Generate legal typed child experiments from the actual outcome."""
        atoms=self.sources[task["case"]][0];n=len(atoms);ss=task["stages"]
        if row["admitted"]:
            j=max(range(len(ss)),key=lambda i:Q(row["records"][i]["stage"]["Y"])+Q(row["records"][i]["stage"]["V"]))
        else:j=row["failure_stage"]
        s=ss[j];b,a=Q(s["b"]),Q(s["a"]);m=s["mask"];c=1-b/2-a
        start=Q(0) if j==0 else Q(ss[j-1]["end"])
        end=None if s["end"] is None else Q(s["end"])
        proposals={}
        def add(rule,stages):
            child=dict(case=task["case"],descriptor_sha256=task["descriptor_sha256"],stages=stages)
            try:k=self.validate(child)
            except (ValueError,TypeError,KeyError,ArithmeticError):return
            if k!=row["task_id"] and k not in proposals:proposals[k]=(rule,child)
        def edit(rule,**kw):
            stages=copy.deepcopy(ss);stages[j].update(kw);add(rule,stages)
        if s["method"]=="coarse":edit("TIGHTEN_HEAT_AND_GROWTH",method="tight")
        # A positive remaining dissipation reserve is required in every move.
        edit("INCREASE_BOOTSTRAP_CAP",b=str(b+c))
        if m:
            edit("INCREASE_YOUNG_ALLOCATION",a=str(a+c/2))
            edit("INCREASE_DISSIPATION_RESERVE",a=str(a/2))
        edit("REDUCE_BOOTSTRAP_CAP",b=str(3*b/4))
        if row["reason"] in ("ENTRY_CAP","HANDOFF_CAP","CERTIFIED_SCHEDULE"):
            permitted=(1<<n)-1 if j==0 else ss[j-1]["mask"]
            for i in range(n):
                if (permitted>>i)&1 and not (m>>i)&1:
                    edit("KEEP_OMITTED_REFERENCE_ATOM",mask=m|(1<<i),
                         a=str(a if a>0 else c/2))
            if j>0 and ss[j-1]["mask"]!=m:
                previous_start=Q(0) if j==1 else Q(ss[j-2]["end"])
                delayed=(start+end)/2 if end is not None else start+(start-previous_start)/2
                stages=copy.deepcopy(ss);stages[j-1]["end"]=str(delayed)
                add("DELAY_REFERENCE_DROP",stages)
        if row["reason"]=="HANDOFF_CAP" and j>0:
            previous=ss[j-1]
            if previous["method"]=="coarse":
                stages=copy.deepcopy(ss);stages[j-1]["method"]="tight"
                add("TIGHTEN_PREVIOUS_STAGE",stages)
            bp,ap=Q(previous["b"]),Q(previous["a"])
            if previous["mask"]:
                stages=copy.deepcopy(ss)
                stages[j-1]["a"]=str(ap+(1-bp/2-ap)/2)
                add("REDUCE_CARRIED_GROWTH",stages)
        if m and len(ss)<MAX_STAGES:
            active=[atoms[i] for i in range(n) if (m>>i)&1]
            top=max(x["L"] for x in active)
            times=((start+end)/2,) if end is not None else (
                start+Q(1,4)/top**2,start+1/top**2,start+4/top**2)
            fast=sum(1<<i for i,x in enumerate(atoms) if (m>>i)&1 and x["L"]==top)
            for cut in times:
                stages=copy.deepcopy(ss);left=copy.deepcopy(s);left["end"]=str(cut)
                right=copy.deepcopy(s)
                stages[j:j+1]=[left,right]
                add("SPLIT_FAILED_TIME_WINDOW" if not row["admitted"] else "REFINE_CERTIFIED_CLOCK",stages)
                # Later masks must remain subsets; do not silently remove
                # atoms required by later stages.
                nextmask=m^fast
                if j+1==len(ss) or ss[j+1]["mask"]&nextmask==ss[j+1]["mask"]:
                    dropped=copy.deepcopy(stages);dropped[j+1]["mask"]=nextmask
                    if nextmask==0:dropped[j+1]["a"]="0"
                    add("DAMP_AND_DROP_FAST_GROUP",dropped)
        # Select the operator family by the mathematical failure, not by
        # a blind parameter sweep. Admitted schedules optimize their clock.
        permitted={
            "ENTRY_CAP":{"INCREASE_BOOTSTRAP_CAP","KEEP_OMITTED_REFERENCE_ATOM"},
            "HANDOFF_CAP":{"INCREASE_BOOTSTRAP_CAP","KEEP_OMITTED_REFERENCE_ATOM",
                "DELAY_REFERENCE_DROP","TIGHTEN_PREVIOUS_STAGE","REDUCE_CARRIED_GROWTH"},
            "NONLINEAR_DEFECT":{"TIGHTEN_HEAT_AND_GROWTH","INCREASE_BOOTSTRAP_CAP",
                "SPLIT_FAILED_TIME_WINDOW","DAMP_AND_DROP_FAST_GROUP"},
            "GROWTH_BUDGET":{"TIGHTEN_HEAT_AND_GROWTH","INCREASE_YOUNG_ALLOCATION",
                "INCREASE_BOOTSTRAP_CAP","REDUCE_BOOTSTRAP_CAP","SPLIT_FAILED_TIME_WINDOW",
                "DAMP_AND_DROP_FAST_GROUP"},
            "COMPUTATION_BUDGET":{"TIGHTEN_HEAT_AND_GROWTH","INCREASE_YOUNG_ALLOCATION",
                "SPLIT_FAILED_TIME_WINDOW","DAMP_AND_DROP_FAST_GROUP"},
            "CERTIFIED_SCHEDULE":set(rule for rule,child in proposals.values()),
        }[row["reason"]]
        return [(rule,child) for rule,child in proposals.values() if rule in permitted]

    def restore(self,path):
        mem=lg.read(path)
        require(mem["schema"]==SCHEMA and mem["goal"]==GOAL and
                mem["operator_sha256"]==self.operator_sha and mem["target_hashes"]==self.target_hashes,
                "memory revision or descriptor mismatch; explicit migration required")
        self.seeds=mem["seeds"]
        require(len(self.seeds)==len(self.targets) and {z["task"]["case"] for z in self.seeds}==set(self.targets),
                "seed manifest drift")
        seed_ids=set()
        for z in self.seeds:
            row=self.evaluate(z["task"])
            require(row["status"]==z["prediction"],"seed prediction drift")
            seed_ids.add(row["task_id"])
        require(len(mem["history"])<=MAX_HISTORY,"memory budget exceeded")
        for entry in mem["history"]:
            task=entry["task"];key=self.validate(task)
            require(key not in self.used and entry["task_id"]==key,"duplicate history")
            if entry["parent"] is None:
                require(key in seed_ids and entry["depth"]==0 and entry["rule"]=="SEED_ORCH22",
                        "unapproved seed")
            else:
                parent=next((x for x in self.history if x["task_id"]==entry["parent"]),None)
                require(parent is not None and entry["depth"]==parent["depth"]+1<=MAX_DEPTH,
                        "foreign history parent")
                require((entry["rule"],task) in self.derive(parent["task"],self.rows[parent["task_id"]]),
                        "unapproved history transformation")
            row=self.evaluate(task)
            require(self.compact(row)==entry["result"],"memory outcome arithmetic drift")
            require(entry["native_admission"]==("SAT" if row["admitted"] else "UNSAT"),
                    "memory status drift")
            # No previous graph/proof is imported or trusted by the planner.
            self.history.append(entry);self.used.add(key);self.rows[key]=row

    def pool(self):
        counts=collections.Counter(x["task"]["case"] for x in self.history)
        solved={x["task"]["case"] for x in self.history if x["result"]["status"]=="ADMITTED_CONDITIONAL"}
        seeds=[];feedback={}
        for z in self.seeds:
            task=z["task"];key=self.validate(task)
            if key not in self.used:
                seeds.append(dict(task_id=key,task=task,parent=None,depth=0,
                                  rule="SEED_ORCH22",prediction=z["prediction"]))
        for h in self.history:
            if h["depth"]>=MAX_DEPTH:continue
            for rule,task in self.derive(h["task"],self.rows[h["task_id"]]):
                key=self.validate(task)
                if key not in self.used and key not in feedback:
                    feedback[key]=dict(task_id=key,task=task,parent=h["task_id"],
                        depth=h["depth"]+1,rule=rule,prediction="UNTESTED")
        # Alternate feedback with untouched target coverage. A successful
        # scoped result generates improvements, and failed bounds generate
        # different typed actions. Do not retry an identical experiment.
        turn=len(self.history)
        if seeds and (not feedback or turn%3==0):
            preferred="UNKNOWN_CATALOG" if (turn//3)%2==0 else "ADMITTED_CONDITIONAL"
            pool=[z for z in seeds if z["prediction"]==preferred] or seeds
        else:pool=list(feedback.values()) or seeds
        order={"TIGHTEN_HEAT_AND_GROWTH":0,"SPLIT_FAILED_TIME_WINDOW":1,
               "KEEP_OMITTED_REFERENCE_ATOM":2,"DAMP_AND_DROP_FAST_GROUP":3,
               "DELAY_REFERENCE_DROP":4,"TIGHTEN_PREVIOUS_STAGE":0,"REDUCE_CARRIED_GROWTH":1,
               "INCREASE_BOOTSTRAP_CAP":5,
               "INCREASE_YOUNG_ALLOCATION":6,"INCREASE_DISSIPATION_RESERVE":7,
               "REFINE_CERTIFIED_CLOCK":8,"REDUCE_BOOTSTRAP_CAP":9,"SEED_ORCH22":0}
        ranked=sorted(pool,key=lambda z:(counts[z["task"]["case"]],z["task"]["case"] in solved,
            z["depth"],order[z["rule"]],z["task_id"]))
        return ranked[:16],seeds,list(feedback.values())

    def save(self,path):
        g.dump(path,dict(schema=SCHEMA,goal=GOAL,operator_sha256=self.operator_sha,
            target_hashes=self.target_hashes,seeds=self.seeds,history=self.history,
            memory_role="SCHEDULING_ONLY_NO_THEOREM_IMPORT",universal_regularity="UNKNOWN"))

    def obligations(self,seeds,feedback):
        result=[];available={x["task"]["case"] for x in seeds+feedback}
        for name in self.targets:
            rows=[h["result"] for h in self.history if h["task"]["case"]==name]
            if any(r["status"]=="ADMITTED_CONDITIONAL" for r in rows):continue
            reasons=collections.Counter(r["reason"] for r in rows)
            dominant=reasons.most_common(1)[0][0] if reasons else "UNTESTED"
            next_action={
                "ENTRY_CAP":"CERTIFY_REMAINDER_OR_CONSTRUCT_BETTER_INITIAL_REFERENCE",
                "HANDOFF_CAP":"CERTIFY_NONLINEAR_HANDOFF_OR_SMALLER_CARRIED_ERROR",
                "NONLINEAR_DEFECT":"DERIVE_SHARPER_SIGNED_RESIDUAL_OR_NONLINEAR_REFERENCE",
                "GROWTH_BUDGET":"DERIVE_SHARPER_TIME_INTEGRATED_PERTURBATION_BOUND",
                "COMPUTATION_BUDGET":"IMPROVE_EXACT_ARITHMETIC_OR_REFORMULATE_ESTIMATE",
                "UNTESTED":"EVALUATE_ORIGINAL_DESCRIPTOR",
            }.get(dominant,"DERIVE_NEW_REVIEWED_OPERATOR")
            result.append(dict(case=name,reason_counts=dict(reasons),
                state="ACTIVE_FRONTIER" if name in available else "LEMMA_REQUIRED",
                next_mathematical_obligation=next_action))
        return result

def proof(out,task,row,source,seconds):
    out.mkdir();I,V,L=map(Q,(row["error_clock"],row["reference_clock"],row["clock"]))
    rows=[R(I=1),R(V=1),R(P=1),R(DH=1),R(I=-1,constant=I),R(V=-1,constant=V),
          R(I=1,V=1,P=-1),R(P=2,DH=-1)]
    nodes=[("gradient_clock",rows,R(P=-1,constant=L),"ENTAILED_SCOPED"),
           ("log_enstrophy_cap",rows,R(DH=-1,constant=2*L),"ENTAILED_SCOPED"),
           ("missing_error_clock",rows[:4]+rows[5:],R(P=-1,constant=L),"UNKNOWN_NOT_ENTAILED")]
    for j in range(1,len(row["records"])):
        previous=row["records"][j-1]["stage"];now=row["records"][j]
        x=Q(previous["Xstar"]);d=Q(now["dropped_cap"]);e=Q(now["stage"]["epsilon"])
        require(x+d==e,"no-reset handoff")
        base=[R(s=1),R(e=1),R(z=1),R(s=-1,constant=x),R(e=-1,constant=d)]
        bridge=R(s=1,e=1,z=-1)
        nodes.extend([("handoff_%d"%j,base+[bridge],R(z=-1,constant=e),"ENTAILED_SCOPED"),
                      ("missing_handoff_%d"%j,base,R(z=-1,constant=e),"UNKNOWN_NOT_ENTAILED")])
    receipts=[]
    for name,premises,claim,want in nodes:
        msg=dict(schema="DRNAS_NS_AUTONOMOUS23_PROOF",scope=SCOPE,case=task["case"],
            descriptor_scope=row["descriptor_scope"],descriptor_sha256=task["descriptor_sha256"],
            node=name,source=source,analytic_premises="ORCH22 symmetrized perturbation, full heat interval bounds, carried errors, continuation",
            rows=old.pc.canonical_rows(premises),claim=old.pc.canonical_rows([claim])[0])
        value=lg.emit(out,name,msg,premises,claim,want,seconds)
        require((value is not None)==(want=="ENTAILED_SCOPED"),"invalid proof export")
        try:lg.replay(out,name,dict(msg,scope="T3"),premises,claim,want)
        except ValueError:pass
        else:raise ValueError("foreign scope accepted")
        receipts.append(dict(node=name,verdict=want,receipt_sha256=lg.sha(out/name/"receipt.json")))
    return dict(entailed=sum(r["verdict"]=="ENTAILED_SCOPED" for r in receipts),
        unknown=sum(r["verdict"]=="UNKNOWN_NOT_ENTAILED" for r in receipts),receipts=receipts)

def iterate(engine,out,seconds):
    pool,seeds,feedback=engine.pool()
    if not pool:return None
    out.mkdir();g.dump(out/"candidates.json",pool);pool=lg.read(out/"candidates.json")
    # Independent native UNSAT control and selection in the approved pool.
    decisions=[];old.native(out,"contradictory_empty_pool",pool,set(),decisions)
    chosen=old.native(out,"choose_experiment",pool,set(range(1,len(pool)+1)),decisions)
    require(chosen is not None,"native selection absent")
    selected=pool[chosen-1];task=selected["task"];key=engine.validate(task)
    require(key==selected["task_id"] and key not in engine.used,"duplicate/foreign selection")
    row=engine.evaluate(task)
    ev=out/"evaluation";ev.mkdir()
    g.dump(ev/"target.json",engine.targets[task["case"]])
    atoms,tau,raw,pairs=engine.sources[task["case"]]
    g.dump(ev/"source_pairs.json",raw);g.dump(ev/"full_pairs.json",pairs)
    g.dump(ev/"task.json",task);g.dump(ev/"candidates.json",[row])
    archived=lg.read(ev/"candidates.json")[0]
    require(archived==engine.evaluate(lg.read(ev/"task.json")),"experiment replay drift")
    require(lg.read(ev/"target.json")==engine.targets[task["case"]]
            and lg.read(ev/"source_pairs.json")==raw and lg.read(ev/"full_pairs.json")==pairs,
            "source evidence drift")
    admission=[]
    old.native(ev,"strict_admission",[archived],{1} if row["admitted"] else set(),admission)
    g.dump(out/"decisions.json",decisions);g.dump(ev/"decisions.json",admission)
    source=dict(task_sha256=lg.sha(ev/"task.json"),target_sha256=lg.sha(ev/"target.json"),
        source_pairs_sha256=lg.sha(ev/"source_pairs.json"),full_pairs_sha256=lg.sha(ev/"full_pairs.json"),
        evaluation_sha256=lg.sha(ev/"candidates.json"),selection_sha256=lg.sha(out/"decisions.json"),
        admission_sha256=lg.sha(ev/"decisions.json"),source_revision=lg.git_head(ROOT),
        consumer_sha256=lg.sha(Path(__file__)))
    graph=proof(ev/"graph",task,row,source,seconds) if row["admitted"] else None
    entry=dict(task_id=key,task=task,parent=selected["parent"],rule=selected["rule"],
        depth=selected["depth"],result=engine.compact(row),native_admission=admission[0]["status"],
        evidence=source,graph=graph)
    engine.history.append(entry);engine.used.add(key);engine.rows[key]=row
    g.dump(out/"result.json",entry)
    print("NS_ORCH23_ITERATION",json.dumps(dict(iteration=len(engine.history),case=task["case"],
        parent=entry["parent"],rule=entry["rule"],depth=entry["depth"],status=row["status"],
        reason=row["reason"],native_admission=entry["native_admission"],
        stages=len(task["stages"]),clock=row["clock"])),flush=True)
    return entry

def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    require(sum((Q(7,10)**j/Q(math.factorial(j)) for j in range(5)),Q(0))>2,
            "upper ln2 bound")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True);p.add_argument("--prior",type=Path)
    p.add_argument("--steps",type=int,default=12);p.add_argument("--seconds",type=float,default=10)
    a=p.parse_args();require(1<=a.steps<=48,"iteration budget")
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    engine=Engine()
    if a.prior:engine.restore(a.prior)
    else:engine.bootstrap()
    before=len(engine.history);added=[]
    for _ in range(a.steps):
        if len(engine.history)>=MAX_HISTORY:break
        entry=iterate(engine,out/("iteration_%05d"%(len(engine.history)+1)),a.seconds)
        if entry is None:break
        added.append(entry)
        engine.save(out/"memory.json")
    engine.save(out/"memory.json")
    pool,seeds,feedback=engine.pool()
    obligations=engine.obligations(seeds,feedback)
    g.dump(out/"obligations.json",obligations)
    summary=dict(scope=SCOPE,goal=GOAL,resumed=bool(a.prior),history_before=before,
        iterations=len(added),history_after=len(engine.history),
        feedback_generated=sum(x["parent"] is not None for x in added),
        native_admission_sat=sum(x["native_admission"]=="SAT" for x in added),
        native_admission_unsat=sum(x["native_admission"]=="UNSAT" for x in added),
        reason_counts=dict(collections.Counter(x["result"]["reason"] for x in added)),
        graph_entailments=sum(x["graph"]["entailed"] for x in added if x["graph"]),
        graph_unknown=sum(x["graph"]["unknown"] for x in added if x["graph"]),
        distinct_tasks=len(engine.used),untested_seeds=len(seeds),generated_frontier=len(feedback),
        open_obligations=len(obligations),lemma_required=sum(x["state"]=="LEMMA_REQUIRED" for x in obligations),
        controller_status=("MEMORY_LIMIT_REVIEW" if len(engine.history)>=MAX_HISTORY else
                           "FRONTIER_EXHAUSTED" if not pool else "ACTIVE_FRONTIER"),
        memory_sha256=lg.sha(out/"memory.json"),memory_role="SCHEDULING_ONLY",
        registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    require(len(engine.used)==len(engine.history),"duplicate history")
    g.dump(out/"summary.json",summary);print("NS_ORCH23_SUMMARY",json.dumps(summary),flush=True)

if __name__=="__main__":main()
