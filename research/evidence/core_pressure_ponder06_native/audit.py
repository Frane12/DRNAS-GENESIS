"""Finite pressure/perturbation controls. Arithmetic abstractions, not NS trajectories."""
from fractions import Fraction as F
import itertools,json,pathlib,subprocess,sys,hashlib
out=pathlib.Path("pressure-ponder-output");out.mkdir(exist_ok=True)
d=list(itertools.product((0,1,2,3),(-2,-1,0,2),(-2,-1,0,2),(-2,-1,0,2)))
# a=|Sω|², h=ωᵀ Hess(p) ω, v=viscous contribution, q=ν Q' (global toy budget)
P=lambda x:x[0]-x[1]+x[2]
G=lambda x:P(x)-x[3]
queries=[
("pressure_can_reverse_positive_strain",d,lambda x:x[0]>0 and x[2]==0 and P(x)<0,"SAT"),
("pressure_can_reinforce_strain",d,lambda x:x[0]>0 and x[1]<0 and x[2]==0 and P(x)>x[0],"SAT"),
("viscous_stretch_contribution_can_be_positive_in_budget",d,lambda x:x[2]>0 and P(x)>0,"SAT"),
("all_damping_no_positive_derivative",d,lambda x:x[1]>=x[0] and x[2]<=0 and P(x)>0,"UNSAT"),
("negative_stretch_derivative_positive_net_derivative",d,lambda x:P(x)<0 and G(x)>0,"SAT"),
("positive_stretch_derivative_negative_net_derivative",d,lambda x:P(x)>0 and G(x)<0,"SAT"),
("net_growth_derivative_without_positive_budget",d,lambda x:x[0]<=x[1] and x[2]<=0 and x[3]>=0 and G(x)>0,"UNSAT"),
("zero_pressure_not_sufficient_for_positive_net",d,lambda x:x[1]==0 and x[0]>0 and G(x)<0,"SAT")]
# Baseline signed derivative b; small signed correction eps; weight w; bound m.
d=list(itertools.product((F(-1,8),F(-1,64),F(1,64),F(1,8)),(F(-1,256),F(-1,1024),F(1,1024),F(1,256)),(1,4,16,64),(F(1,64),F(1,16),F(1,4),F(1))))
B=lambda x:x[0]+x[1]*x[2]
queries += [
("small_weighted_perturbation_reverses_growth",d,lambda x:x[0]>0 and B(x)<0,"SAT"),
("small_weighted_perturbation_reverses_decay",d,lambda x:x[0]<0 and B(x)>0,"SAT"),
("margin_protects_sign",d,lambda x:abs(x[0])>abs(x[1]*x[2]) and x[0]*B(x)<=0,"UNSAT"),
("uniform_error_bound_precludes_sign_flip",d,lambda x:abs(x[1]*x[2])<=x[3] and abs(x[0])>x[3] and x[0]*B(x)<=0,"UNSAT"),
("small_unweighted_term_not_enough",d,lambda x:abs(x[1])<abs(x[0]) and x[0]*B(x)<0,"SAT"),
("weight_without_margin_not_necessarily_flip",d,lambda x:x[2]>=16 and x[0]*B(x)>0,"SAT")]
# Hessian trace constraint, pointwise algebra only, h3 determined by trace.
d=list(itertools.product((-2,-1,0,1),(-2,-1,0,1),(-2,-1,0,1),(-2,-1,0,1)))
trace=lambda x:F(1,2)-(x[0]**2+x[1]**2+(x[0]+x[1])**2)
h3=lambda x:trace(x)-x[2]-x[3]
queries += [
("negative_trace_allows_positive_axial_hessian",d,lambda x:trace(x)<0 and h3(x)>0,"SAT"),
("negative_trace_allows_negative_axial_hessian",d,lambda x:trace(x)<0 and h3(x)<0,"SAT"),
("negative_trace_and_all_positive_diagonals",d,lambda x:trace(x)<0 and min(x[2],x[3],h3(x))>=0,"UNSAT"),
("pressure_trace_split_identity_violation",d,lambda x:x[2]+x[3]+h3(x)!=trace(x),"UNSAT")]
rows=[]
for name,domain,pred,expected in queries:
    assert len(domain)==256
    allowed=[i for i,x in enumerate(domain) if pred(x)]
    assert ("SAT" if allowed else "UNSAT")==expected,(name,allowed)
    clauses=[" ".join(str(-(j+1) if i>>j&1 else j+1) for j in range(8))+" 0" for i in range(256) if i not in allowed]
    src=out/(name+".cnf");cert=out/(name+".cert")
    src.write_text("p cnf 8 "+str(len(clauses))+"\n"+"\n".join(clauses)+"\n")
    raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(src),str(cert),"--seconds","20","--audit-seconds","20"],text=True)
    (out/(name+".json")).write_text(raw);res=json.loads(raw)
    assert res["status"]==expected and cert.is_file(),res
    row=dict(query=name,status=res["status"],allowed=len(allowed),witness=[str(v) for v in domain[allowed[0]]] if allowed else None,result=res,cnf_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),certificate_sha256=hashlib.sha256(cert.read_bytes()).hexdigest())
    rows.append(row);print(json.dumps(row),flush=True)
(out/"summary.json").write_text(json.dumps(rows,indent=2))
print("NATIVE_CORE_PRESSURE_PONDER_VERIFIED",len(rows),flush=True)
