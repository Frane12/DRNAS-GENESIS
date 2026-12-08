"""Exact Fourier initial-data obstruction and strain-gradient commutator audit.
No continuum evolution or global regularity claim. All archived quantities are finite diagnostics."""
from fractions import Fraction as F
from itertools import product
import csv,io,json,hashlib,zipfile,subprocess,sys
from pathlib import Path
out=Path("strain-commutator-output");out.mkdir(exist_ok=True)
def add(*ps):
    out={}
    for p in ps:
        for k,v in p.items():out[k]=out.get(k,F(0))+v
    return {k:v for k,v in out.items() if v}
def scale(p,c):return {k:c*v for k,v in p.items() if c*v}
# u has imaginary sine coefficients; S and omega real; grad omega imaginary.
def sin_im(k,a):return {k:-F(a)/2,tuple(-v for v in k):F(a)/2}
def deriv_im_to_re(p,j):return {k:-k[j]*v for k,v in p.items() if k[j]}
def deriv_re_to_im(p,j):return {k:k[j]*v for k,v in p.items() if k[j]}
def mean2(a,b):return sum((v*b.get(tuple(-x for x in k),0) for k,v in a.items()),F(0))
def mean3(a,b,c):return sum((v*w*c.get(tuple(-x-y for x,y in zip(k,l)),0) for k,v in a.items() for l,w in b.items()),F(0))
def fields(n,a,b,c):return [{},sin_im((n,0,0),a),add(sin_im((0,n,0),b),sin_im((n,n,0),c))]
def metrics(u):
    d=[[deriv_im_to_re(u[i],j) for j in range(3)] for i in range(3)]
    assert not add(*(d[i][i] for i in range(3)))
    S=[[scale(add(d[i][j],d[j][i]),F(1,2)) for j in range(3)] for i in range(3)]
    w=[add(d[(i+2)%3][(i+1)%3],scale(d[(i+1)%3][(i+2)%3],-1)) for i in range(3)]
    M=[[deriv_re_to_im(w[i],j) for j in range(3)] for i in range(3)]
    E=-sum(mean2(p,p) for p in u)/2;Z=sum(mean2(p,p) for p in w)/2
    Q=-sum(mean2(p,p) for row in M for p in row)
    lap=[{k:-sum(x*x for x in k)*v for k,v in p.items()} for p in w];L=sum(mean2(p,p) for p in lap)
    P=sum(mean3(w[i],S[i][j],w[j]) for i,j in product(range(3),repeat=2))
    A=-2*sum(mean3(S[i][j],M[i][k],M[j][k]) for i,j,k in product(range(3),repeat=3))
    B=2*sum(mean3(S[i][j],M[k][i],M[k][j]) for i,j,k in product(range(3),repeat=3))
    Aold=-2*sum(mean3(lap[i],S[i][j],w[j]) for i,j in product(range(3),repeat=2))
    assert Aold==A
    return dict(E=E,Z=Z,Q=Q,L=L,P=P,A=A,B=B,Qnl=A+B)
def combine(r):return [add(x,y) for x,y in zip(fields(1,-1,1,1),fields(4,r,r,r))]
def closed(r):
    return dict(E=F(3,4)*(1+r*r),Z=1+16*r*r,Q=3*(1+256*r*r),L=5*(1+4096*r*r),
       P=(1-64*r**3)/4,A=1-1024*r**3,B=(1-1024*r**3)/2,Qnl=F(3,2)*(1-1024*r**3))
def ser(d):return {k:str(v) for k,v in d.items()}
for n in range(1,17):
    r=F(n,64)
    assert metrics(combine(r))==closed(r)
base=metrics(combine(F(1,8)))
assert base==dict(E=F(195,256),Z=F(5,4),Q=F(15),L=F(325),P=F(7,32),A=F(-1),B=F(-1,2),Qnl=F(-3,2))
nu=F(2,25);amp=F(10)
f=amp**3*base["P"]-nu*amp**2*base["Q"]
qd=amp**3*base["Qnl"]-2*nu*amp**2*base["L"]
assert f==F(395,4) and qd==-6700
counter=dict(base=ser(base),nu=str(nu),amplitude=str(amp),F=str(f),Qdot=str(qd))
print("EXACT_TWO_SCALE",json.dumps(counter),flush=True)

# Compare archived 128/256 diagnostics at the three critical snapshots.
digest="a7e0025aef78ef776822d8ef565a372b96fb37ae0dd9229d2c5271d297f44fdb"
with open("feedback34.zip","rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==digest
with zipfile.ZipFile("feedback34.zip") as a:
    matches=[n for n in a.namelist() if n=="checkpoints.csv" or n.endswith("/checkpoints.csv")]
    assert len(matches)==1,matches
    rows=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(io.StringIO(a.read(matches[0]).decode()))]
assert len(rows)==6
arch=[]
for r in rows:
    A=r["Qdot_stretch_gradient_alignment"];B=r["Qdot_transport_gradient"];D=-r["Qdot_viscosity"]
    defect=abs(A+B-D-r["Qdot"])/max(1,abs(r["Qdot"]))
    assert defect<1e-8
    arch.append(dict(t=r["t"],N=int(r["N"]),F=r["F"],Qdot=r["Qdot"],commutator=A+B,viscosity=D,
      alignment=A,transport=B,integrated_strain_gradient_cancellation=r["Qdot_stretch_strain_gradient"],
      closure=defect))
print("ARCHIVE_COMMUTATOR",json.dumps(arch),flush=True)

# Exact local matrix checks in a strain eigenframe.
# M is any trace-free matrix, not presumed realizable as a global NS field.
matrix_domain=list(product(range(-1,3),repeat=4))
for a,b,c,d in matrix_domain:
    lam=[F(a-2),F(b),F(2-a-b)]
    M=[[F(0),F(c),F(d)],[F(b),F(1),F(a)],[F(d),F(c),F(-1)]]
    left=2*sum(lam[i]*(M[i][j]**2-M[j][i]**2) for i,j in product(range(3),repeat=2))
    right=2*sum((lam[i]-lam[j])*M[i][j]**2 for i,j in product(range(3),repeat=2))
    assert left==right
    assert sum(lam)==sum(M[i][i] for i in range(3))==0

# Exact finite arithmetic of the explicit two-scale solenoidal Fourier family.
domain=list(product(range(1,17),repeat=2))
def v(n,M):
    r=F(n,64);x=closed(r);a=F(M)
    p=a**3*x["P"];q=a*a*x["Q"];z=a*a*x["Z"];e=a*a*x["E"]
    return p,q,z,e,a**3*x["Qnl"],p-nu*q,a**3*x["Qnl"]-2*nu*a*a*x["L"]
queries=[
 ("positive_F_negative_Qdot",lambda n,M:v(n,M)[5]>0 and v(n,M)[6]<0,"SAT"),
 ("positive_F_negative_nonlinear_Q",lambda n,M:v(n,M)[5]>0 and v(n,M)[4]<0,"SAT"),
 ("negative_nonlinear_Q_positive_Qdot",lambda n,M:v(n,M)[4]<0 and v(n,M)[6]>0,"UNSAT"),
 ("energy_cauchy_failure",lambda n,M:v(n,M)[1]*v(n,M)[3]<2*v(n,M)[2]**2,"UNSAT"),
 ("positive_F_positive_Qdot",lambda n,M:v(n,M)[5]>0 and v(n,M)[6]>0,"SAT"),
 ("positive_F_nonpositive_production",lambda n,M:v(n,M)[5]>0 and v(n,M)[0]<=0,"UNSAT"),
 ("positive_F_at_equal_triad_production",lambda n,M:n==16 and v(n,M)[5]>0,"UNSAT"),
 ("positive_F_negative_Qdot_within_exact_family",lambda n,M:n==8 and M==10 and v(n,M)[5]>0 and v(n,M)[6]<0,"SAT")]
native=[]
for name,pred,expected in queries:
    allowed=[i for i,x in enumerate(domain) if pred(*x)]
    assert ("SAT" if allowed else "UNSAT")==expected,(name,len(allowed))
    clauses=[" ".join(str(-(j+1) if i>>j&1 else j+1) for j in range(8))+" 0" for i in range(256) if i not in allowed]
    cnf=out/(name+".cnf");cert=out/(name+".cert")
    cnf.write_text(f"p cnf 8 {len(clauses)}\n"+"\n".join(clauses)+"\n")
    raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(cnf),str(cert),"--seconds","20","--audit-seconds","20"],text=True)
    (out/(name+".json")).write_text(raw);r=json.loads(raw)
    assert r["status"]==expected and cert.is_file()
    native.append(dict(name=name,status=expected,witness=domain[allowed[0]] if allowed else None,
      allowed=len(allowed),cnf_sha256=hashlib.sha256(cnf.read_bytes()).hexdigest(),
      cert_sha256=hashlib.sha256(cert.read_bytes()).hexdigest()))
    print("NATIVE",json.dumps(native[-1]),flush=True)
(out/"summary.json").write_text(json.dumps(dict(scope="exact periodic initial fields, analytic whole-space localization argument in PR, archived finite diagnostics; no singular trajectory, no global proof",
    counterexample=counter,archived=arch,native=native),indent=2))
print("STRAIN_COMMUTATOR35_VERIFIED",len(native),flush=True)
