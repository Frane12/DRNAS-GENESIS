"""MULTIVORTEX02: exact finite signed-balance controls, NOT Navier-Stokes trajectories.
Uses native DRNAS CORE with independent wrapper certificate verification.
Source j contributes to target i. Dissipation allocations are fixed nonnegative
in this finite abstraction; real masked diffusion may have either sign."""
import itertools,json,pathlib,subprocess,sys,hashlib
out=pathlib.Path("multivortex-native-output");out.mkdir(exist_ok=True)
vals=(-1,0,1,3)
data=list(itertools.product(vals,repeat=4))
def stats(p):
    aa,ad,da,dd=p
    A=aa+ad-1; D=da+dd-1
    return A,D,A+D,ad,ad+dd
def cond(p,kind):
    A,D,G,ad,col=stats(p)
    if kind=="declining_source_feeds_rising_target_global_decay":return D<0 and A>0 and ad>0 and G<0
    if kind=="declining_source_feeds_rising_target_global_growth":return D<0 and A>0 and ad>0 and G>0
    if kind=="declining_source_does_not_always_feed":return D<0 and A>0 and ad<0
    if kind=="declining_source_positive_net_column":return D<0 and A>0 and col>0
    if kind=="both_declining_but_total_growing":return A<0 and D<0 and G>0
    if kind=="global_growth_without_positive_target":return A<=0 and D<=0 and G>0
    raise ValueError(kind)
queries=[(n,data,lambda p,n=n:cond(p,n)) for n in (
"declining_source_feeds_rising_target_global_decay",
"declining_source_feeds_rising_target_global_growth",
"declining_source_does_not_always_feed",
"declining_source_positive_net_column",
"both_declining_but_total_growing",
"global_growth_without_positive_target")]
# Two-time-block integer net budgets, to test whether negative terminal balance
# alone excludes positive excursions; the sequence is not asserted to solve NS.
time_data=list(itertools.product(vals,repeat=4))
queries.extend([
("negative_terminal_balance_with_positive_prefix",time_data,lambda p:p[0]+p[1]>0 and sum(p)<0),
("no_positive_prefix_when_each_increment_nonpositive",time_data,lambda p:all(x<=0 for x in p) and any(sum(p[:i])>0 for i in range(1,5))),
])
summary=[]
for name,domain,predicate in queries:
    assert len(domain)==256
    allowed=[i for i,p in enumerate(domain) if predicate(p)]
    # Forbid exactly the invalid binary assignments; independent exhaustive
    # enumeration supplies expected result and actual witness checks.
    clauses=[" ".join(str(-(j+1) if (i>>j)&1 else j+1) for j in range(8))+" 0" for i in range(256) if i not in allowed]
    src=out/(name+".cnf");cert=out/(name+".cert")
    src.write_text("p cnf 8 "+str(len(clauses))+"\n"+"\n".join(clauses)+"\n")
    raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(src),str(cert),"--seconds","20","--audit-seconds","20"],text=True)
    (out/(name+".json")).write_text(raw);result=json.loads(raw)
    expected="SAT" if allowed else "UNSAT"
    assert result["status"]==expected and cert.is_file(),result
    row=dict(query=name,expected=expected,allowed=len(allowed),example=domain[allowed[0]] if allowed else None,result=result,cnf_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),certificate_sha256=hashlib.sha256(cert.read_bytes()).hexdigest())
    summary.append(row)
    print(json.dumps(row),flush=True)
(out/"summary.json").write_text(json.dumps(summary,indent=2))
print("NATIVE_CORE_VERIFIED",len(summary),flush=True)
