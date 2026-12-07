"""Finite rational scalar growth-clock controls; not PDE solutions."""
from fractions import Fraction as F
import itertools, json, pathlib, subprocess, sys
out=pathlib.Path("growth-clock-output");out.mkdir(exist_ok=True)
params=list(itertools.product([F(1,4),F(1,2),F(3,4),F(1)],[F(1,2),F(1),F(2),F(4)],[F(1),F(3,2),F(2),F(3)]))
def finite(a,b,c): return 0<a<1
def compatible(a,b,c):
    if not finite(a,b,c):return False
    r=1+a*b/2; rho=1+(a+1)*b/(2*c)
    if 2*(r-1)-2*c*(rho-1)!=-b:return False
    for m in (1,2,4,8):
        tau=F(1,m**4);z=F(m)**int(4*a);L=b*tau;Q=2*z/L;J=c*Q*Q/(2*z)
        E=1+2*F(m)**(-int(4*(1-a)))/(1-a)
        if not (E*Q>=2*z*z and J*2*z>=Q*Q and r*Q-Q==a*z/tau and 2*J*(rho-1)==(a+1)*Q/tau):return False
    return True
queries={
 "finite_energy_divergent_scalar":lambda a,b,c:compatible(a,b,c),
 "finite_energy_typeI_compatible_scalar":lambda a,b,c:compatible(a,b,c) and a>=F(1,2),
 "finite_energy_divergent_with_polynomial_osgood":lambda a,b,c:compatible(a,b,c) and 1/a<=1,
 "finite_energy_divergent_without_positive_net_growth":lambda a,b,c:compatible(a,b,c) and 1+a*b/2<=1,
}
summary=[]
for name,fn in queries.items():
    allowed=[i for i,p in enumerate(params) if fn(*p)]
    clauses=[]
    for i in range(64):
        if i not in allowed: clauses.append(" ".join(str(-(j+1) if (i>>j)&1 else j+1) for j in range(6))+" 0")
    src=out/(name+".cnf"); cert=out/(name+".cert")
    src.write_text("p cnf 6 "+str(len(clauses))+"\n"+"\n".join(clauses)+"\n")
    raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(src),str(cert),"--seconds","20","--audit-seconds","20"],text=True)
    (out/(name+".json")).write_text(raw); result=json.loads(raw)
    expected="SAT" if allowed else "UNSAT"
    assert result["status"]==expected and cert.is_file(),result
    summary.append(dict(query=name,expected=expected,allowed=len(allowed),result=result))
print(json.dumps(summary,indent=2))
(out/"summary.json").write_text(json.dumps(summary,indent=2))
