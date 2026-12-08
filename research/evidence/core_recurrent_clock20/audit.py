"""CLOCK19 finite recurrent-feeding controls; no claim of PDE realizability."""
from fractions import Fraction as F
import itertools, json, pathlib, hashlib, subprocess, sys
out=pathlib.Path("recurrent-clock20-output");out.mkdir(exist_ok=True)
# scalar Z=(1-t)^(-1/2), windows t_n=1-4^-n.
# integral Z dt = 2^-n per window, integral Z^2 dt = log(4).
# a,b are integer decay exponents of alpha and high-band fraction.
# c/4 is positive-gate duty in log time, d is number of rotating labels.
# active fraction f_H=2^-bn/d; other labels are not simultaneous active sources.
# signed comparison assumes equal negative amplitude on remaining duty,
# NOT an identity of full Navier-Stokes.
domain=list(itertools.product(range(4),range(4),range(4),range(1,5)))
def exponent(x): return 4*x[0]+3*x[1]
def positive(x): return F(x[2],4*x[3]**3)
def signed(x): return F(2*x[2]-4,4*x[3]**3)
def divergent(x): return exponent(x)==0 and positive(x)>0
def prefix(x,N):
    return sum((positive(x)*F(1,2**(exponent(x)*n)) for n in range(N)),F(0))
for x in domain:
    k=exponent(x); p=positive(x)
    for N in (1,2,8,16,32):
        assert sum((F(1,2**n) for n in range(N)),F(0))==2-F(1,2**(N-1))
        if k:
            assert prefix(x,N)==p*(1-F(1,2**(k*N)))/(1-F(1,2**k))
            assert prefix(x,N)<=p/(1-F(1,2**k))
        else:
            assert prefix(x,N)==N*p
    assert divergent(x)==(x[0]==x[1]==0 and x[2]>0)
queries=[
 ("finite_energy_allows_recurrent_clock_divergence",lambda x:divergent(x),"SAT"),
 ("two_rotating_labels_allow_divergence",lambda x:x[3]==2 and divergent(x),"SAT"),
 ("four_rotating_labels_allow_divergence",lambda x:x[3]==4 and divergent(x),"SAT"),
 ("positive_geometric_alpha_decay_and_divergence",lambda x:x[0]>0 and divergent(x),"UNSAT"),
 ("positive_geometric_high_fraction_decay_and_divergence",lambda x:x[1]>0 and divergent(x),"UNSAT"),
 ("closed_gate_and_divergence",lambda x:x[2]==0 and divergent(x),"UNSAT"),
 ("divergent_positive_budget_with_nonpositive_signed_budget",lambda x:divergent(x) and signed(x)<=0,"SAT"),
 ("divergent_positive_budget_with_positive_signed_budget",lambda x:divergent(x) and signed(x)>0,"SAT"),
 ("half_duty_positive_signed_budget",lambda x:x[2]==2 and signed(x)>0,"UNSAT"),
 ("two_labels_16_windows_exceed_unit_clock",lambda x:x[3]==2 and prefix(x,16)>1,"SAT"),
 ("geometric_decay_16_windows_exceed_unit_clock",lambda x:exponent(x)>0 and prefix(x,16)>1,"UNSAT"),
 ("rotating_labels_alone_force_convergence_counterexample",lambda x:x[3]>1 and divergent(x),"SAT"),
]
rows=[]
for name,pred,expected in queries:
    allowed=[i for i,x in enumerate(domain) if pred(x)]
    assert ("SAT" if allowed else "UNSAT")==expected
    clauses=[" ".join(str(-(j+1) if i>>j&1 else j+1) for j in range(8))+" 0" for i in range(256) if i not in allowed]
    src=out/(name+".cnf"); cert=out/(name+".cert")
    src.write_text("p cnf 8 "+str(len(clauses))+"\n"+"\n".join(clauses)+"\n")
    raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(src),str(cert),"--seconds","20","--audit-seconds","20"],text=True)
    (out/(name+".json")).write_text(raw); result=json.loads(raw)
    assert result["status"]==expected and cert.is_file(),result
    row=dict(name=name,status=result["status"],allowed=len(allowed),example=domain[allowed[0]] if allowed else None,
             result=result,cnf_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),cert_sha256=hashlib.sha256(cert.read_bytes()).hexdigest())
    rows.append(row); print(name,result["status"],len(allowed),row["example"],flush=True)
(out/"summary.json").write_text(json.dumps(dict(scope="scalar geometric windows, exhaustive truth-table CNF, not actual NS trajectories or a global proof",
 energy_integral="2",clock_units="log(4)",domain_variables=["alpha_decay","fraction_decay","positive_duty_quarters","rotating_labels"],native=rows),indent=2))
print("NATIVE_RECURRENT_CLOCK20_VERIFIED",len(rows),flush=True)
