"""Exact R3 initial-field counterexample; native finite controls, not PDE trajectories."""
import itertools, json, pathlib, hashlib, subprocess, sys
from fractions import Fraction as F
import sympy as s
out=pathlib.Path("fixed-energy-compression-output");out.mkdir(exist_ok=True)
x,y,z=s.symbols("x y z",real=True); X=(x,y,z)
# v=exp(-|x|^2)*p. All integrals computed on R3.
p=s.Matrix([(1-2*z*z)*x,(1-2*z*z)*y,-2*z*(1-x*x-y*y)])
def D(f,j):return s.diff(f,X[j])-2*X[j]*f
G=s.Matrix(3,3,lambda i,j:D(p[i],j))
w=s.Matrix([G[2,1]-G[1,2],G[0,2]-G[2,0],G[1,0]-G[0,1]])
assert s.expand(s.trace(G))==0
def moment(f,k):
    total=0
    for exps,c in s.Poly(s.expand(f),*X).terms():
        if any(n%2 for n in exps):continue
        total+=c*s.prod(s.factorial2(n-1)/(s.Integer(2)*k)**(n//2) if n else 1 for n in exps)
    return s.factor(total)
# moments divided by (pi/k)^(3/2), k=2 for E,Z,Q; k=3 for P.
moments=dict(E=moment(p.dot(p)/2,2),Z=moment(w.dot(w)/2,2),
 Q=moment(sum(D(w[i],j)**2 for i in range(3) for j in range(3)),2),
 P=moment(w.dot(G*w),3))
assert moments==dict(E=s.Rational(7,16),Z=s.Rational(63,16),Q=s.Rational(693,8),P=s.Rational(32,27))
# Scale initial amplitude so P0=2*nu*Q0, then apply lambda=m^2, fixed E.
# Normalize P,D by nu*Q0, Z by Z0; normalize F/Z^2 by nu*Q0/Z0^2.
def values(m):
    return 2*m**9,m**8,m**4
for m in range(1,129):
    P,D,Z=values(m)
    assert F(P,D)==2*m and F(P-D,Z*Z)==2*m-1
# Each dyadic first-doubling window with M=sup(F_+/Z^2)
# consumes at least ln(2)/M units of energy-clock. Scalar control only:
# Z=(1-t)^(-1/2), endpoints t_n=1-4^-n, window clock=2^-n.
for n in range(128):
    assert sum(F(1,2**j) for j in range(n+1))==2-F(1,2**n)
# 256^3 user-supplied diagnostic samples near crossing; no continuum certificate.
p0=F("78.08843919921063");p1=F("78.01112266267948")
q0=F("956.4189990554473");q1=F("975.6120790551073")
d=F(2,25)*(q1-q0); fdrop=p0-p1+d
assert d>0 and p0>p1 and fdrop>0
queries=[]
domain=list(itertools.product(range(1,17),repeat=2))
def ratio(m):
    P,D,Z=values(m);return F(P-D,Z**2)
queries.append(("compression_ratio_increases",lambda m,c:c>m and ratio(c)<=ratio(m),"UNSAT"))
queries.append(("compression_beats_cap",lambda m,c:ratio(m)>c,"SAT"))
queries.append(("all_caps_through_16_have_counterexample",lambda m,c:m==16 and ratio(m)<=c,"UNSAT"))
queries.append(("positive_production_without_dominance",lambda m,c:values(m)[0]<=values(m)[1],"UNSAT"))
queries.append(("fixed_energy_can_have_growth_above_16",lambda m,c:ratio(m)>16,"SAT"))
queries.append(("fixed_energy_can_have_growth_below_4",lambda m,c:ratio(m)<4,"SAT"))
queries.append(("ratio_not_bounded_by_compression_index",lambda m,c:ratio(m)>m,"SAT"))
queries.append(("ratio_cannot_exceed_twice_index",lambda m,c:ratio(m)>=2*m,"UNSAT"))
summary=[]
for name,pred,expected in queries:
    allowed=[i for i,(m,c) in enumerate(domain) if pred(m,c)]
    assert ("SAT" if allowed else "UNSAT")==expected
    clauses=[" ".join(str(-(j+1) if i>>j&1 else j+1) for j in range(8))+" 0" for i in range(256) if i not in allowed]
    src=out/(name+".cnf");cert=out/(name+".cert")
    src.write_text("p cnf 8 "+str(len(clauses))+"\n"+"\n".join(clauses)+"\n")
    raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(src),str(cert),"--seconds","20","--audit-seconds","20"],text=True)
    (out/(name+".json")).write_text(raw);result=json.loads(raw)
    assert result["status"]==expected and cert.is_file(),result
    summary.append(dict(name=name,status=expected,witness=domain[allowed[0]] if allowed else None,
        allowed=len(allowed),result=result,cnf_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),
        cert_sha256=hashlib.sha256(cert.read_bytes()).hexdigest()))
    print(name,expected,len(allowed),flush=True)
(out/"summary.json").write_text(json.dumps(dict(scope="exact initial fields and finite controls; not NS evolution; global regularity UNKNOWN",
    gaussian_moments={k:str(v) for k,v in moments.items()},scalings={"E":"m^0","Z":"m^4","Q":"m^8","P":"m^9"},
    normalized_F_over_Z_squared="2m-1",sample_crossing={"P_decrease":str(p0-p1),"D_increase":str(d),"fraction_due_to_D":float(d/fdrop)},
    native=summary),indent=2))
print("NATIVE_FIXED_ENERGY_COMPRESSION_VERIFIED",len(summary),flush=True)
