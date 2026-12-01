#!/usr/bin/env python3
"""ORCH24: typed symbolic relation and auxiliary-lemma discovery.

All facts are reconstructed from reviewed adapters. Search memory is not
proof memory. New premises are conjectures, never silently asserted facts.
"""
import argparse,collections,hashlib,itertools,json,sys
from fractions import Fraction as Q
from pathlib import Path
import ns_sat_autonomous23 as auto
import ns_sat_adaptive_decomposition18 as old

g,lg,pc,require=old.g,old.lg,old.pc,old.require
R=g.row
N=len(g.NAMES)
SCHEMA="DRNAS_NS_LEMMA_DISCOVERY24_V1"
VERDICTS={"ENTAILED_SCOPED","REFUTED_SCOPED","UNKNOWN_NOT_ENTAILED",
          "BLOCKED_INCONSISTENT","UNKNOWN"}
MAX_HISTORY=4096
MAX_DERIVED=24
MAX_CONTEXTS_PER_BATCH=8
MAX_DEPTH=4

def fingerprint(value):
    return hashlib.sha256(json.dumps(value,sort_keys=True,separators=(",",":")).encode()).hexdigest()

def canonical(row):
    a,s=row
    require(len(a)==N+1 and type(s) is bool,"invalid affine row")
    a=tuple(map(Q,a))
    k=next((abs(x) for x in a if x),Q(1))
    return (tuple(x/k for x in a),s)

def encode(row):
    return pc.canonical_rows([canonical(row)])[0]

def decode(row):
    require(set(row)=={"coefficients","strict"} and type(row["strict"]) is bool
            and len(row["coefficients"])==N+1,"invalid row schema")
    require(all(isinstance(x,str) for x in row["coefficients"]),"nonexact input")
    vals=tuple(Q(x) for x in row["coefficients"])
    require(all(max(x.numerator.bit_length(),x.denominator.bit_length())<=16384 for x in vals),
            "coefficient budget")
    result=canonical((vals,row["strict"]))
    require(encode(result)==row,"noncanonical row")
    return result

def support(row):
    return sum(bool(x) for x in row[0][:-1])

def combine(left,right,i):
    a,s=left;b,t=right
    require(a[i]*b[i]<0,"elimination sign")
    return canonical((tuple(abs(b[i])*x+abs(a[i])*y for x,y in zip(a,b)),s or t))

def abduct(claim,premise,i):
    # If t>0, premise A>=0 and H=C-t*A>=0 imply C>=0.
    # H must be proved separately. The strict target retains strict H.
    a,s=claim;b,_=premise
    require(a[i]*b[i]>0,"abduction sign")
    t=a[i]/b[i]
    return canonical((tuple(x-t*y for x,y in zip(a,b)),s))

def safe(row):
    return support(row)>0 and all(max(x.numerator.bit_length(),x.denominator.bit_length())<=16384
                                 for x in row[0])

class Context:
    def __init__(self,label,scope,semantic,source,rows,goals):
        require(bool(rows) and all(type(s) is bool for a,s in rows),"empty/invalid context")
        self.label=label;self.scope=scope;self.semantic=semantic;self.source=source
        self.base=list(dict.fromkeys(canonical(r) for r in rows))
        self.goals=list(dict.fromkeys(canonical(r) for r in goals))
        used={g.NAMES[i] for row in self.base+self.goals for i in range(N) if row[0][i]}
        require(used<=set(semantic),"untyped variable")
        self.identity=dict(label=label,scope=scope,semantics=semantic,source=source,
            premises=pc.canonical_rows(self.base))
        self.id=fingerprint(self.identity)
        self.active={g.NAMES.index(n) for n in used}

    def query(self,claim,conditions=()):
        claim=canonical(claim);conditions=tuple(sorted(set(map(canonical,conditions)),key=lambda r:fingerprint(encode(r))))
        require(safe(claim) and len(conditions)<=2 and all(safe(r) for r in conditions),
                "invalid proposed relation")
        require(all(not r[0][i] for r in (claim,)+conditions for i in range(N) if i not in self.active),
                "foreign variable")
        return dict(context_id=self.id,claim=encode(claim),conditions=[encode(r) for r in conditions])

    def parse(self,q):
        require(set(q)=={"context_id","claim","conditions"} and q["context_id"]==self.id,
                "foreign query context")
        claim=decode(q["claim"]);conditions=tuple(decode(r) for r in q["conditions"])
        require(self.query(claim,conditions)==q,"query identity drift")
        return claim,list(conditions)

def periodic_contexts():
    results=[]
    for scope in (g.POS,g.NEG,g.INTERVAL):
        facts=g.facts_for(scope);rows=g.collect(scope,facts)
        semantic=({"s":"nonzero scale","h":"normalized high-band energy derivative",
                   "z":"normalized enstrophy derivative","e":"normalized total energy derivative"}
                  if scope!=g.INTERVAL else
                  {"I":"integral of energy","V":"absolute transfer integral",
                   "P":"positive transfer integral","N":"negative transfer integral",
                   "net":"signed transfer integral","DH":"high-band dissipation",
                   "DL":"low-band dissipation","EHT":"terminal high-band energy",
                   "ELT":"terminal low-band energy"})
        goals=[R(True,**{v:sign}) for v in semantic for sign in (-1,1)]
        source=dict(adapter="ORCH05_EXACT_FACTS",revision=lg.sha(Path(g.__file__)),
                    facts=[f.source for f in facts])
        results.append(Context("periodic_"+scope,scope,semantic,source,rows,goals))
    return results

def live_context(engine,entry):
    task=entry["task"];res=engine.evaluate(task)
    require(engine.compact(res)==entry["result"],"live arithmetic drift")
    source=dict(adapter="ORCH23_RECOMPUTED",task_id=res["task_id"],
        descriptor_sha256=task["descriptor_sha256"],operator_sha256=engine.operator_sha,
        evaluation_fingerprint=fingerprint(res),descriptor_scope=res["descriptor_scope"])
    if res["admitted"]:
        I,V,L=map(Q,(res["error_clock"],res["reference_clock"],res["clock"]))
        require(I+V==L,"clock identity")
        rows=[R(I=1),R(V=1),R(P=1),R(DH=1),R(I=-1,constant=I),R(V=-1,constant=V),
              R(I=1,V=1,P=-1),R(P=2,DH=-1)]
        semantic={"I":"time-integrated perturbation X1","V":"time-integrated reference X1",
                  "P":"time-integrated true gradient X1","DH":"positive log-enstrophy growth budget"}
        goals=[R(DH=-1,constant=2*L),R(True,DH=-1,constant=2*L),
               R(P=-1,constant=L),R(True,P=-1,constant=L)]
        return Context(task["case"]+"_clock",res["descriptor_scope"]+"_CONDITIONAL_CLOCK",
                       semantic,source,rows,goals)
    stage=res["records"][res["failure_stage"]]["stage"]
    if stage["B"] is None:return None
    eps,F,b,B=map(Q,(stage["epsilon"],stage["F"],stage["b"],stage["B"]))
    require(B>=1 and b>0 and eps>=0 and F>=0 and B*(eps+F)>=b,"failed stage drift")
    # s,h represent hypothetical nonnegative certified budgets not exceeding
    # the current caps. They are NOT asserted true error or defect values.
    # A conditional admission may identify a new bound to be proved.
    rows=[R(s=1),R(h=1),R(s=-1,constant=eps),R(h=-1,constant=F)]
    rows+=g.eq(z=1,s=B,h=B,constant=-b)
    semantic={"s":"hypothetical incoming-error bound",
              "h":"hypothetical complete defect bound",
              "z":"strict margin computed for those bounds"}
    goals=[R(True,z=1),R(True,s=-1,h=-1,constant=b/B),R(z=-1)]
    source.update(failed_stage=res["failure_stage"],failure_reason=res["reason"],
                  current_error_cap=str(eps),current_defect_cap=str(F),growth_cap=str(B),
                  bootstrap_cap=str(b))
    return Context(task["case"]+"_failed_stage",res["descriptor_scope"]+"_BUDGET_ABDUCTION",
                   semantic,source,rows,goals)

def gate(out,ctx,query,seconds):
    out.mkdir();claim,conditions=ctx.parse(query);rows=ctx.base+conditions
    msg=dict(schema=SCHEMA,context=ctx.identity,context_id=ctx.id,query=query,
             premise_class="SOURCE_ROWS_PLUS_EXPLICIT_CONJECTURE_CONDITIONS",
             universal_regularity="UNKNOWN")
    base=g.decide(out,"base",rows,seconds)
    yes=no={"status":"UNKNOWN"}
    if base["status"]=="SAT":
        yes=g.decide(out,"claim",rows+[claim],seconds)
        no=g.decide(out,"negated",rows+[g.negate(claim)],seconds)
    verdict=pc.verdict(base["status"],yes["status"],no["status"])
    rec=dict(message=msg,base=base,claim_test=yes,negation_test=no,verdict=verdict,
        local_export=verdict=="ENTAILED_SCOPED",unconditional_export=verdict=="ENTAILED_SCOPED" and not conditions,
        registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    g.dump(out/"candidate.json",rec)
    replay(out,ctx,query,rec)
    g.dump(out/"receipt.json",rec)
    return rec

def replay(out,ctx,query,rec):
    claim,conditions=ctx.parse(query);rows=ctx.base+conditions
    msg=dict(schema=SCHEMA,context=ctx.identity,context_id=ctx.id,query=query,
             premise_class="SOURCE_ROWS_PLUS_EXPLICIT_CONJECTURE_CONDITIONS",
             universal_regularity="UNKNOWN")
    require(rec["message"]==msg,"context/source/condition mismatch")
    actual={}
    for name,key,inputs in (("base","base",rows),("claim","claim_test",rows+[claim]),
                            ("negated","negation_test",rows+[g.negate(claim)])):
        result=rec[key]
        actual[name]=(pc.replay_decision(out,name,inputs,result)
                      if result["status"] in ("SAT","UNSAT") else "UNKNOWN")
    v=pc.verdict(actual["base"],actual["claim"],actual["negated"])
    require(v==rec["verdict"] and rec["local_export"] is (v=="ENTAILED_SCOPED")
            and rec["unconditional_export"] is (v=="ENTAILED_SCOPED" and not conditions)
            and rec["universal_regularity"]=="UNKNOWN" and not rec["registered_nhc_certificate"],
            "invalid verdict or export")
    return v

def mathematical_recheck(ctx,query):
    # Restored conclusions influence planning only. Recompute the exact
    # arithmetic classification independently of the archived label.
    claim,conditions=ctx.parse(query);rows=ctx.base+conditions
    def status(rs):
        x,p=g.fm(rs)
        if p is not None:
            a,s,w=p
            g.separate_audit(rs,dict(kind="UNSAT",weights=list(map(str,w)),result=list(map(str,a)),strict=s))
            return "UNSAT"
        g.separate_audit(rs,dict(kind="SAT",model=list(map(str,x))))
        return "SAT"
    base=status(rows)
    if base!="SAT":return pc.verdict(base,"UNKNOWN","UNKNOWN")
    return pc.verdict(base,status(rows+[claim]),status(rows+[g.negate(claim)]))

class Discovery:
    def __init__(self,memory):
        self.engine=auto.Engine();self.engine.restore(memory)
        self.contexts={c.id:c for c in periodic_contexts()}
        self.live_ids=[]
        # Every historical task is reconstructed by Engine.restore;
        # relation contexts are rebuilt for exact target/source identity.
        for entry in self.engine.history:
            c=live_context(self.engine,entry)
            if c is not None:
                self.contexts[c.id]=c;self.live_ids.append(c.id)
        self.history=[];self.seen=set()
        self.version=fingerprint([lg.sha(Path(__file__)),self.engine.operator_sha,
                                  lg.sha(Path(g.__file__)),lg.sha(Path(pc.__file__)),
                                  lg.sha(Path(lg.__file__))])

    def restore(self,path):
        m=lg.read(path)
        require(m["schema"]==SCHEMA and m["operator_sha256"]==self.version and
                m["role"]=="RESEARCH_SCHEDULING_ONLY","lemma memory version mismatch")
        require(len(m["history"])<=MAX_HISTORY,"lemma memory budget")
        by={}
        for h in m["history"]:
            query=h["query"];ctx=self.contexts.get(query["context_id"])
            require(ctx is not None,"missing original source context")
            ctx.parse(query);qid=fingerprint(query)
            require(h["id"]==qid and qid not in self.seen and h["verdict"] in VERDICTS,
                    "invalid memory query")
            require(type(h["depth"]) is int and 0<=h["depth"]<=MAX_DEPTH,"memory depth")
            if h["parent"] is not None:
                require(h["parent"] in by and by[h["parent"]]["query"]["context_id"]==ctx.id
                    and h["depth"]==by[h["parent"]]["depth"]+1,"foreign lemma parent")
            if h["verdict"]!="UNKNOWN":
                require(mathematical_recheck(ctx,query)==h["verdict"],"restored arithmetic verdict drift")
            require(h["local_export"] is (h["verdict"]=="ENTAILED_SCOPED")
                and h["unconditional_export"] is (h["verdict"]=="ENTAILED_SCOPED" and not query["conditions"]),
                "restored export flags drift")
            require(any(p["id"]==qid and p["rule"]==h["rule"] and p["parent"]==h["parent"]
                        and p["depth"]==h["depth"] for p in self.proposals(ctx)),
                    "restored query not generated by approved operator")
            self.history.append(h);self.seen.add(qid);by[qid]=h

    def save(self,path):
        g.dump(path,dict(schema=SCHEMA,operator_sha256=self.version,role="RESEARCH_SCHEDULING_ONLY",
            history=self.history,universal_regularity="UNKNOWN"))

    def proposals(self,ctx):
        history=[h for h in self.history if h["query"]["context_id"]==ctx.id]
        proposals={}
        def add(claim,conditions,rule,parent=None,depth=0,priority=4):
            if depth>MAX_DEPTH or not safe(claim) or any(not safe(r) for r in conditions):return
            q=ctx.query(claim,conditions);key=fingerprint(q)
            if key in self.seen or key in proposals:return
            if not conditions and canonical(claim) in ctx.base:return
            if canonical(claim) in map(canonical,conditions):return
            proposals[key]=dict(id=key,query=q,rule=rule,parent=parent,depth=depth,priority=priority)
        for goal in ctx.goals:add(goal,(),"TARGET_CONJECTURE",priority=1)
        # Entailed unconditional rows may guide proposal construction, but the
        # next gate always reconstructs its premises from the ORIGINAL source.
        rows=[(r,None,0) for r in ctx.base]
        accepted=[h for h in history if h["verdict"]=="ENTAILED_SCOPED" and not h["query"]["conditions"]]
        for h in accepted[-MAX_DERIVED:]:
            claim,_=ctx.parse(h["query"]);rows.append((claim,h["id"],h["depth"]+1))
        for (a,pa,da),(b,pb,db) in itertools.combinations(rows,2):
            for i in ctx.active:
                if a[0][i]*b[0][i]<0:
                    r=combine(a,b,i)
                    parent,depth=(pa,da) if da>=db else (pb,db)
                    add(r,(),"ELIMINATE_INTERMEDIATE_VARIABLE",parent,depth,
                        priority=2 if parent else 3)
        for h in history[-MAX_DERIVED:]:
            claim,conditions=ctx.parse(h["query"]);depth=h["depth"]+1
            if h["verdict"]=="UNKNOWN_NOT_ENTAILED" and not conditions:
                for base in ctx.base:
                    for i in ctx.active:
                        if claim[0][i]*base[0][i]>0:
                            H=abduct(claim,base,i)
                            if safe(H) and support(H)<=max(2,support(claim)+1):
                                add(claim,(H,),"SYNTHESIZE_SUFFICIENT_LEMMA",h["id"],depth,0)
                                add(H,(),"TEST_AUXILIARY_LEMMA",h["id"],depth,1)
            elif h["verdict"]=="ENTAILED_SCOPED" and not conditions:
                # A stricter constant tests whether the derived bound is sharp.
                a,s=claim;delta=max(Q(1,1024),abs(a[-1])/8)
                add((a[:-1]+(a[-1]-delta,),s),(),"TIGHTEN_DERIVED_BOUND",h["id"],depth,3)
            elif h["verdict"]=="REFUTED_SCOPED" and not conditions:
                add(g.negate(claim),(),"TEST_NEGATED_CONJECTURE",h["id"],depth,2)
            elif h["verdict"]=="ENTAILED_SCOPED" and conditions:
                for cond in conditions:add(cond,(),"DISCHARGE_OPEN_PREMISE",h["id"],depth,1)
        return sorted(proposals.values(),key=lambda z:(z["priority"],support(decode(z["query"]["claim"])),
                      z["depth"],z["id"]))[:32]

    def pool(self):
        counts=collections.Counter(h["query"]["context_id"] for h in self.history)
        # Recent live frontier plus periodic exploration. Keep older active
        # contexts reachable without allowing the periodic catalog to dominate.
        live=list(dict.fromkeys(self.live_ids))
        eligible=sorted(live,key=lambda k:(counts[k],-live.index(k)))[:MAX_CONTEXTS_PER_BATCH]
        periodic=[k for k in self.contexts if k not in live]
        turn=len(self.history)
        # Interleave three different goals: novel source coverage, actual
        # follow-up of a tested relation, and symbolic elimination. Selection
        # is still made by native SAT within the eligible priority tier.
        if turn%4==1:
            recent=list(dict.fromkeys(h["query"]["context_id"] for h in self.history[-64:]))
            child=[p for k in recent for p in self.proposals(self.contexts[k]) if p["parent"] is not None]
            if child:
                best=min(p["priority"] for p in child)
                return sorted((p for p in child if p["priority"]==best),
                              key=lambda p:(p["depth"],p["id"]))[:16]
        active=(periodic if turn%4==3 or not eligible else eligible)
        if turn%4==2:
            derived=[p for k in active for p in self.proposals(self.contexts[k])
                     if p["rule"]=="ELIMINATE_INTERMEDIATE_VARIABLE"]
            if derived:return sorted(derived,key=lambda p:(counts[p["query"]["context_id"]],p["depth"],p["id"]))[:16]
        ranked=[]
        for k in active:
            p=self.proposals(self.contexts[k])
            if p:ranked.append((counts[k],p[0]["priority"],k,p))
        if not ranked:
            for k,c in self.contexts.items():
                p=self.proposals(c)
                if p:ranked.append((counts[k],p[0]["priority"],k,p))
        if not ranked:return []
        min_count,min_priority=min((a,b) for a,b,k,p in ranked)
        pool=[]
        for a,b,k,p in ranked:
            if (a,b)==(min_count,min_priority):
                pool.extend(z for z in p if z["priority"]==b)
        return pool[:16]

    def obligations(self):
        # A conditional theorem does not prove its condition. Preserve a
        # machine-readable agenda of hypotheses still needing discharge.
        by={h["id"]:h for h in self.history};result=[]
        for h in self.history:
            if h["verdict"]!="ENTAILED_SCOPED" or not h["query"]["conditions"]:continue
            ctx=self.contexts[h["query"]["context_id"]]
            for condition in h["query"]["conditions"]:
                q=ctx.query(decode(condition));known=by.get(fingerprint(q))
                result.append(dict(context_id=ctx.id,source=ctx.source,conditional_relation=h["id"],
                    required_lemma=q,verdict="UNTESTED" if known is None else known["verdict"],
                    obligation_status="DISCHARGED_SCOPED" if known and known["unconditional_export"]
                        else "OPEN",production_import="BLOCKED"))
        return result

def controls(out,seconds):
    out.mkdir()
    ctx=periodic_contexts()[0];results=[]
    for name,claim,want in (("known_negative_energy",R(True,e=-1),"ENTAILED_SCOPED"),
                            ("impossible_positive_energy",R(True,e=1),"REFUTED_SCOPED"),
                            ("underdetermined_high_growth",R(True,h=1),"UNKNOWN_NOT_ENTAILED")):
        q=ctx.query(claim);p=out/name;rec=gate(p,ctx,q,seconds)
        require(rec["verdict"]==want,"three-way control failed")
        bad=dict(rec,message=dict(rec["message"],context_id="foreign"))
        try:replay(p,ctx,q,bad)
        except ValueError:pass
        else:raise ValueError("foreign context accepted")
        results.append(dict(name=name,verdict=rec["verdict"],foreign_rejected=True))
    # Construct a missing sufficient premise from the actual unknown
    # relation rather than supplying a prewritten threshold.
    goal=R(True,h=1);j=g.NAMES.index("h")
    hypotheses=[abduct(canonical(goal),r,j) for r in ctx.base
                if canonical(goal)[0][j]*r[0][j]>0]
    hypotheses=[r for r in hypotheses if safe(r)]
    require(bool(hypotheses),"missing abductive hypothesis")
    H=min(hypotheses,key=lambda r:(support(r),fingerprint(encode(r))))
    q=ctx.query(goal,(H,));rec=gate(out/"synthesized_condition",ctx,q,seconds)
    require(rec["verdict"]=="ENTAILED_SCOPED" and not rec["unconditional_export"],
            "synthesized lemma must remain conditional")
    needed=gate(out/"condition_itself",ctx,ctx.query(H),seconds)
    require(needed["verdict"]=="UNKNOWN_NOT_ENTAILED","missing condition silently proved")
    results.extend([dict(name="synthesized_condition",verdict=rec["verdict"],condition=encode(H),
                         unconditional_export=False),
                    dict(name="condition_itself",verdict=needed["verdict"])])
    other=periodic_contexts()[1]
    try:other.parse(ctx.query(R(True,h=1)))
    except ValueError:pass
    else:raise ValueError("cross-domain query accepted")
    g.dump(out/"summary.json",results);return results

def iterate(engine,out,seconds):
    pool=engine.pool()
    if not pool:return None
    out.mkdir();g.dump(out/"candidates.json",pool);pool=lg.read(out/"candidates.json")
    decisions=[]
    old.native(out,"contradictory_empty_frontier",pool,set(),decisions)
    pick=old.native(out,"select_lemma",pool,set(range(1,len(pool)+1)),decisions)
    require(pick is not None,"selection absent")
    selected=pool[pick-1];query=selected["query"];qid=fingerprint(query)
    ctx=engine.contexts[query["context_id"]];ctx.parse(query)
    require(qid==selected["id"] and qid not in engine.seen,"duplicate or foreign lemma")
    # Bind the actual candidate set, selected native proof and source rows.
    g.dump(out/"selection_decisions.json",decisions)
    g.dump(out/"context.json",ctx.identity)
    rec=gate(out/"theory",ctx,query,seconds)
    record=dict(id=qid,query=query,rule=selected["rule"],parent=selected["parent"],
                depth=selected["depth"],verdict=rec["verdict"],
                local_export=rec["local_export"],unconditional_export=rec["unconditional_export"],
                receipt_sha256=lg.sha(out/"theory"/"receipt.json"))
    engine.history.append(record);engine.seen.add(qid)
    g.dump(out/"result.json",record)
    print("NS_ORCH24_LEMMA",json.dumps(dict(iteration=len(engine.history),case=ctx.label,
          scope=ctx.scope,rule=record["rule"],verdict=record["verdict"],
          condition_count=len(query["conditions"]),parent=record["parent"])),flush=True)
    return record

def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--research-memory",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True);p.add_argument("--prior",type=Path)
    p.add_argument("--steps",type=int,default=12);p.add_argument("--seconds",type=float,default=10)
    p.add_argument("--controls",action="store_true");a=p.parse_args()
    require(1<=a.steps<=48,"lemma iteration budget")
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    engine=Discovery(a.research_memory)
    if a.prior:engine.restore(a.prior)
    control_results=controls(out/"controls",a.seconds) if a.controls else []
    before=len(engine.history);added=[]
    for _ in range(a.steps):
        if len(engine.history)>=MAX_HISTORY:break
        row=iterate(engine,out/("lemma_%05d"%(len(engine.history)+1)),a.seconds)
        if row is None:break
        added.append(row);engine.save(out/"memory.json")
    engine.save(out/"memory.json")
    obligations=engine.obligations()
    g.dump(out/"obligations.json",obligations)
    summary=dict(scope="TYPED_AFFINE_DISCOVERY_CONDITIONAL_ONLY",contexts=len(engine.contexts),
        live_contexts=len(set(engine.live_ids)),history_before=before,iterations=len(added),
        history_after=len(engine.history),resumed=bool(a.prior),
        verdicts=dict(collections.Counter(r["verdict"] for r in added)),
        operators=dict(collections.Counter(r["rule"] for r in added)),
        conditional_lemmas=sum(r["local_export"] and not r["unconditional_export"] for r in added),
        unconditional_scoped_relations=sum(r["unconditional_export"] for r in added),
        feedback_generated=sum(r["parent"] is not None for r in added),
        control_results=control_results,distinct_queries=len(engine.seen),
        open_auxiliary_lemmas=sum(r["obligation_status"]=="OPEN" for r in obligations),
        memory_sha256=lg.sha(out/"memory.json"),memory_role="SCHEDULING_ONLY",
        registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    require(len(engine.seen)==len(engine.history),"duplicate query")
    g.dump(out/"summary.json",summary);print("NS_ORCH24_SUMMARY",json.dumps(summary),flush=True)

if __name__=="__main__":main()
