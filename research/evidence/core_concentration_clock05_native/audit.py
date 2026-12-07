"""CONCENTRATION-CLOCK05: finite rational scale controls; not NS trajectories."""
import itertools,json,pathlib,subprocess,sys,hashlib
from fractions import Fraction as F
out=pathlib.Path("concentration-clock-output");out.mkdir(exist_ok=True)
# Exact periodic trigonometric moments without floating point.
# Polynomial representation in sx,cx,sy,cy,sz,cz.
from math import factorial
from collections import defaultdict
def const(x):return {(0,)*6:F(x)}
def var(i):return {tuple(int(j==i) for j in range(6)):F(1)}
def add(*ps):
    r=defaultdict(F)
    for p in ps:
        for e,c in p.items():r[e]+=c
    return dict(r)
def mul(*ps):
    r=const(1)
    for p in ps:
        t=defaultdict(F)
        for e,c in r.items():
            for f,d in p.items():t[tuple(a+b for a,b in zip(e,f))]+=c*d
        r=dict(t)
    return r
def neg(p):return mul(const(-1),p)
def scale(a,p):return mul(const(a),p)
def dot(a,b):return add(*(mul(x,y) for x,y in zip(a,b)))
def moment(i,j):
    if i%2 or j%2:return F(0)
    return F(factorial(i)*factorial(j),4**((i+j)//2)*factorial(i//2)*factorial(j//2)*factorial((i+j)//2))
def mean(p):return sum(c*moment(*e[:2])*moment(*e[2:4])*moment(*e[4:]) for e,c in p.items())
sx,cx,sy,cy,sz,cz=[var(i) for i in range(6)]
a,b=F(6,5),4
sxy=add(mul(sx,cy),mul(cx,sy));cxy=add(mul(cx,cy),neg(mul(sx,sy)))
u=[scale(-a,sz),scale(-b,sx),scale(-b,add(sy,sxy))]
w=[scale(-b,add(cy,cxy)),add(scale(-a,cz),scale(b,cxy)),scale(-b,cx)]
du=[[const(0),const(0),scale(-a,cz)],[scale(-b,cx),const(0),const(0)],[scale(-b,cxy),scale(-b,add(cy,cxy)),const(0)]]
dw=[[scale(b,sxy),scale(b,add(sy,sxy)),const(0)],[scale(-b,sxy),scale(-b,sxy),scale(a,sz)],[scale(b,sx),const(0),const(0)]]
w2=dot(w,w);u2=dot(u,u)
E=mean(u2)/2;Z=mean(w2)/2;Q=sum(mean(dot(row,row)) for row in dw)
P=mean(dot(w,[dot(row,w) for row in du]))
assert all(mean(mul(w2,x))==0 for x in u)
V=mean(mul(w2,u2))/mean(w2)
lower=P**2/(4*Z*V*Q)
assert (E,Z,Q,P,V)==(F(309,25),F(409,25),F(1218,25),F(16),F(212681,10225))
assert lower==F(500000,129522729)>F(1,400)
print("EXACT_PERIODIC_MOMENTS",*[str(x) for x in (E,Z,Q,P,V,lower)],flush=True)
# lambda=k^2. Fixed energy compression of initial data.
domain=list(itertools.product(range(1,5),repeat=4)) # k,p,z,q; V=3,D=q, nu=1 in abstraction
def vals(x):
    k,p,z,q=x
    p,z,q=map(F,(p,z,q));v=F(3);d=q
    return (p,z,q,v,d,k**9*p,k**4*z,k**8*q,k**6*v,k**8*d)
def r0(x):
    p,z,q,v,d,*_=vals(x);return p*p/(4*z*v*d)
def r1(x):
    *_,p,z,q,v,d=vals(x);return p*p/(4*z*v*d)
def f0(x):
    p,z,q,*_=vals(x);return p-q
def f1(x):
    *_,p,z,q,v,d=vals(x);return p-q
def c0(x):
    p,z,q,v,d,*_=vals(x);return p*p/(4*z*d)
def c1(x):
    *_,p,z,q,v,d=vals(x);return p*p/(4*z*d)
queries=[
("compression_reduces_rho",lambda x:x[0]>1 and r1(x)<r0(x),"UNSAT"),
("compression_increases_rho",lambda x:x[0]>1 and r1(x)>r0(x),"UNSAT"),
("positive_rho_persists_under_compression",lambda x:x[0]>1 and 0<r0(x)==r1(x)<=1,"SAT"),
("negative_net_can_become_positive",lambda x:f0(x)<0<f1(x),"SAT"),
("positive_net_can_become_negative",lambda x:f0(x)>0>f1(x),"UNSAT"),
("compression_increases_signed_bound_coefficient",lambda x:x[0]>1 and c1(x)>c0(x),"SAT"),
("coefficient_scaling_violation",lambda x:c1(x)!=x[0]**6*c0(x),"UNSAT"),
("rho_cap_not_enforced_by_compression",lambda x:x[0]>1 and F(1,400)<r1(x)<=1,"SAT"),
("base_and_scaled_both_declining",lambda x:x[0]>1 and f0(x)<0 and f1(x)<0,"SAT"),
("arbitrarily_selected_scale_forces_growth",lambda x:x[0]>1 and f1(x)<=0,"SAT"),
("large_scale_dominates_bounded_ratio",lambda x:x[0]==4 and f1(x)<0,"UNSAT"),
("actual_NS_scaling_clock_invariance_failure",lambda x: (x[0]**4*c0(x))*F(1,x[0]**4)!=c0(x),"UNSAT"),
]
rows=[]
for name,pred,expected in queries:
    allowed=[i for i,x in enumerate(domain) if pred(x)]
    assert len(domain)==256 and ("SAT" if allowed else "UNSAT")==expected,(name,allowed)
    clauses=[" ".join(str(-(j+1) if i>>j&1 else j+1) for j in range(8))+" 0" for i in range(256) if i not in allowed]
    src=out/(name+".cnf");cert=out/(name+".cert")
    src.write_text("p cnf 8 "+str(len(clauses))+"\n"+"\n".join(clauses)+"\n")
    raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(src),str(cert),"--seconds","20","--audit-seconds","20"],text=True)
    (out/(name+".json")).write_text(raw);res=json.loads(raw)
    assert res["status"]==expected and cert.is_file(),res
    row=dict(query=name,status=res["status"],allowed=len(allowed),witness=domain[allowed[0]] if allowed else None,result=res,cnf_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),certificate_sha256=hashlib.sha256(cert.read_bytes()).hexdigest())
    rows.append(row);print(json.dumps(row),flush=True)
(out/"summary.json").write_text(json.dumps(rows,indent=2))
print("NATIVE_CORE_CONCENTRATION_CLOCK_VERIFIED",len(rows),flush=True)
