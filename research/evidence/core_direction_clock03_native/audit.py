"""Exact finite geometric controls. Not NS trajectories."""
import itertools,json,pathlib,subprocess,sys,hashlib
out=pathlib.Path("direction-clock-output");out.mkdir(exist_ok=True)
d=list(itertools.product((-2,-1,0,1),repeat=4))
# ξ=e3: a,d are transverse diagonal derivatives; e,f are curvature.
N=lambda p:sum(x*x for x in p)
L=lambda p:(p[0]+p[1])**2+p[2]**2+p[3]**2
queries=[
("violate_direction_factor_two",d,lambda p:L(p)>2*N(p),"UNSAT"),
("factor_two_sharp",d,lambda p:N(p)>0 and L(p)==2*N(p),"SAT"),
("factor_one_insufficient",d,lambda p:L(p)>N(p),"SAT"),
("zero_curvature_nonzero_divergence",d,lambda p:p[2:]==(0,0) and p[0]+p[1]!=0,"SAT"),
("zero_divergence_nonzero_curvature",d,lambda p:p[0]+p[1]==0 and p[2]**2+p[3]**2>0,"SAT"),
("equality_factor_two_nonzero_curvature",d,lambda p:L(p)==2*N(p) and p[2]**2+p[3]**2>0,"UNSAT"),
("zero_geometry_with_nonzero_gradient",d,lambda p:L(p)==0 and N(p)>0,"SAT"),
("identity_sum_of_squares_failure",d,lambda p:2*N(p)-L(p)!=(p[0]-p[1])**2+p[2]**2+p[3]**2,"UNSAT")]
# u,r,x,v represent velocity, alignment numerator, sqrt directional cost,
# viscosity, all nonnegative; r/3 in [0,1]. Set Z=1 for normalized control.
d=list(itertools.product((0,1,2,3),(0,1,2,3),(0,1,2,3),(1,2,3,4)))
F=lambda p:6*p[3]*p[0]*p[1]*p[2]-9*p[3]**2*p[2]**2
B=lambda p:p[0]**2*p[1]**2
queries += [
("violate_optimized_directional_young_bound",d,lambda p:F(p)>B(p),"UNSAT"),
("young_bound_sharp_nonzero",d,lambda p:F(p)==B(p) and B(p)>0,"SAT"),
("zero_alignment_positive_net_stretch",d,lambda p:p[1]==0 and F(p)>0,"UNSAT"),
("nonzero_alignment_with_net_decay",d,lambda p:p[1]>0 and F(p)<0,"SAT"),
("small_alignment_can_allow_growth",d,lambda p:p[1]==1 and F(p)>0,"SAT"),
("direction_cost_large_but_net_decay",d,lambda p:p[2]==3 and F(p)<0,"SAT")]
rows=[]
for name,domain,pred,expected in queries:
    assert len(domain)==256
    allowed=[i for i,p in enumerate(domain) if pred(p)]
    assert ("SAT" if allowed else "UNSAT")==expected,(name,allowed)
    clauses=[" ".join(str(-(j+1) if i>>j&1 else j+1) for j in range(8))+" 0" for i in range(256) if i not in allowed]
    src=out/(name+".cnf");cert=out/(name+".cert")
    src.write_text("p cnf 8 "+str(len(clauses))+"\n"+"\n".join(clauses)+"\n")
    raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(src),str(cert),"--seconds","20","--audit-seconds","20"],text=True)
    (out/(name+".json")).write_text(raw);res=json.loads(raw)
    assert res["status"]==expected and cert.is_file(),res
    row=dict(query=name,status=res["status"],allowed=len(allowed),witness=domain[allowed[0]] if allowed else None,result=res,cnf_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),certificate_sha256=hashlib.sha256(cert.read_bytes()).hexdigest())
    rows.append(row);print(json.dumps(row),flush=True)
(out/"summary.json").write_text(json.dumps(rows,indent=2))
print("NATIVE_CORE_DIRECTION_CLOCK_VERIFIED",len(rows),flush=True)
