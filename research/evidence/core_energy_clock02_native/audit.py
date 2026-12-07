"""Finite exact arithmetic controls for ENERGY-CLOCK02, NOT continuum NS.
Normalized geometric cost b = C²/(4ν ln 2) * integral K_eff² ds.
Each abstract interval satisfies log2 gain g <= b. Integer/rational controls
test consequences and countermodels; no claim that witnesses solve NS.
"""
import itertools,json,pathlib,subprocess,sys,hashlib
from fractions import Fraction as F
out=pathlib.Path("energy-clock-native-output"); out.mkdir(exist_ok=True)
queries=[]
def add(name,domain,pred,expected):
    queries.append((name,list(domain),pred,expected))
# two intervals: gains g1,g2 and geometric costs b1,b2.
d= list(itertools.product((-2,-1,0,1,2,3,4,5),repeat=2))
# each domain 256 assignments, g in [-1,0,1,2], b in [0,1,2,3].
d=list(itertools.product((-1,0,1,2),(-1,0,1,2),(0,1,2,3),(0,1,2,3)))
valid=lambda p:p[0]<=p[2] and p[1]<=p[3]
add("doubling_without_unit_geometry",d,lambda p:valid(p) and p[0]+p[1]>=1 and p[2]+p[3]<1,"UNSAT")
add("two_doublings_below_two_geometry",d,lambda p:valid(p) and p[0]+p[1]>=2 and p[2]+p[3]<2,"UNSAT")
add("terminal_decay_with_positive_prefix",d,lambda p:valid(p) and p[0]>0 and p[0]+p[1]<=0,"SAT")
add("geometry_cost_not_sufficient_for_growth",d,lambda p:valid(p) and p[2]+p[3]>=2 and p[0]+p[1]<0,"SAT")
add("positive_geometry_with_zero_net_growth",d,lambda p:valid(p) and p[2]+p[3]>0 and p[0]+p[1]==0,"SAT")
add("negative_excursion_requires_more_geometry",d,lambda p:valid(p) and p[0]==-1 and p[0]+p[1]>=1 and p[2]+p[3]<2,"UNSAT")
add("all_prefixes_bounded_by_total_geometry",d,lambda p:valid(p) and max(p[0],p[0]+p[1])>p[2]+p[3],"UNSAT")
add("zero_geometry_allows_no_positive_prefix",d,lambda p:valid(p) and p[2]+p[3]==0 and max(p[0],p[0]+p[1])>0,"UNSAT")
# a = energy clock duration; h = normalized squared coherence coefficient.
d=list(itertools.product((F(1,8),F(1,4),F(1,2),F(1)),(F(1,8),F(1,4),F(1,2),F(1)),(1,2,4,8),(1,2,4,8)))
b=lambda p:p[0]*p[2]+p[1]*p[3]
a=lambda p:p[0]+p[1]
add("finite_energy_small_cost_allows_two_units_if_coherence_large",d,lambda p:a(p)<=F(1,4) and b(p)>=2,"SAT")
add("bounded_coherence_precludes_two_units_at_small_cost",d,lambda p:a(p)<=F(1,4) and max(p[2:])<=4 and b(p)>=2,"UNSAT")
add("bounded_coherence_energy_clock_estimate",d,lambda p:b(p)>max(p[2:])*a(p),"UNSAT")
add("two_doublings_without_half_energy_at_cap_four",d,lambda p:max(p[2:])<=4 and b(p)>=2 and a(p)<F(1,2),"UNSAT")
add("small_energy_does_not_bound_coherence_average_by_two",d,lambda p:a(p)<=F(1,2) and b(p)>2*a(p),"SAT")
add("large_coherence_can_have_small_geometry_cost",d,lambda p:max(p[2:])>=8 and b(p)<=F(3,2),"SAT")
add("weighted_average_outside_coherence_range",d,lambda p:b(p)<min(p[2:])*a(p) or b(p)>max(p[2:])*a(p),"UNSAT")
# 4 consecutive dyadic episodes, each duration can be 2^-j.
d=list(itertools.product(range(4),repeat=4))
cost=lambda p:sum(F(1,2**j) for j in p)
add("four_unit_growth_episodes_finite_clock_countermodel",d,lambda p:cost(p)<=1 and all(p[i]<p[i+1] for i in range(3)),"UNSAT") # 1+1/2+1/4+1/8>1
add("four_unit_growth_episodes_clock_below_two",d,lambda p:cost(p)<2 and all(p[i]<p[i+1] for i in range(3)),"SAT")
add("all_four_cost_at_least_quarter_but_sum_below_one",d,lambda p:all(j<=2 for j in p) and cost(p)<1,"UNSAT")
add("fixed_energy_clock_does_not_enforce_each_cost_half",d,lambda p:cost(p)<=2 and any(j>1 for j in p),"SAT")
add("four_episodes_with_sum_below_half",d,lambda p:cost(p)<F(1,2),"UNSAT")
# Exact scalar blow-up control (not an NS solution): Z=(1-t)^(-1/2).
# First doubling times t_n=1-4^-n; a_n=2^-n; normalized h_n=2^n.
for n in range(128):
    a_n=F(1,2**n); h_n=2**n
    assert a_n*h_n==1
    assert sum(F(1,2**j) for j in range(n+1))==2-F(1,2**n)
summary=[]
for name,domain,predicate,expected in queries:
    assert len(domain)==256
    allowed=[i for i,p in enumerate(domain) if predicate(p)]
    assert ("SAT" if allowed else "UNSAT")==expected,(name,allowed)
    clauses=[" ".join(str(-(j+1) if (i>>j)&1 else j+1) for j in range(8))+" 0" for i in range(256) if i not in allowed]
    src=out/(name+".cnf");cert=out/(name+".cert")
    src.write_text("p cnf 8 "+str(len(clauses))+"\n"+"\n".join(clauses)+"\n")
    raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(src),str(cert),"--seconds","20","--audit-seconds","20"],text=True)
    (out/(name+".json")).write_text(raw); result=json.loads(raw)
    assert result["status"]==expected and cert.is_file(),result
    row=dict(query=name,expected=expected,allowed=len(allowed),example=[str(x) for x in domain[allowed[0]]] if allowed else None,result=result,cnf_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),certificate_sha256=hashlib.sha256(cert.read_bytes()).hexdigest())
    summary.append(row);print(json.dumps(row),flush=True)
(out/"summary.json").write_text(json.dumps(summary,indent=2))
print("NATIVE_CORE_ENERGY_CLOCK_VERIFIED",len(summary),flush=True)
