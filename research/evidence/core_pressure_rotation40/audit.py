"""Exact Fourier pressure+rotation sign obstructions on actual smooth periodic initial data.
No claim of a singular trajectory or of whole-space pressure localization.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json,zipfile,hashlib,subprocess,sys
out=Path("pressure-rotation-output");out.mkdir(exist_ok=True)
Z0=(F(0),F(0))
def ca(a,b):return (a[0]+b[0],a[1]+b[1])
def cm(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def cs(a,c):return(a[0]*c,a[1]*c)
def add(*ps):
    d={}
    for p in ps:
        for k,v in p.items():d[k]=ca(d.get(k,Z0),v)
    return {k:v for k,v in d.items() if v!=Z0}
def scale(p,c):return{k:cs(v,c) for k,v in p.items() if cs(v,c)!=Z0}
def mul(a,b):
    d={}
    for k,v in a.items():
        for l,w in b.items():
            t=tuple(x+y for x,y in zip(k,l));d[t]=ca(d.get(t,Z0),cm(v,w))
    return{k:v for k,v in d.items() if v!=Z0}
def der(a,j):return{k:(-k[j]*v[1],k[j]*v[0]) for k,v in a.items() if k[j]}
def mean(a,b):
    s=Z0
    for k,v in a.items():s=ca(s,cm(v,b.get(tuple(-x for x in k),Z0)))
    assert s[1]==0,s
    return s[0]
def mm(a,b):return [[add(*(mul(a[i][k],b[k][j]) for k in range(3))) for j in range(3)] for i in range(3)]
def tr(a):return [list(x) for x in zip(*a)]
def madd(a,b,c=1):return [[add(a[i][j],scale(b[i][j],c)) for j in range(3)] for i in range(3)]
def dot(a,b):return sum(mean(a[i][j],b[i][j]) for i,j in product(range(3),repeat=2))
def field(modes):
    u=[{} for _ in range(3)]
    for k,a,typ in modes:
        assert sum(x*y for x,y in zip(k,a))==0
        k=tuple(k);l=tuple(-x for x in k)
        for i in range(3):
            c=F(a[i],2);p={k:(F(0),-c),l:(F(0),c)} if typ==0 else {k:(c,F(0)),l:(c,F(0))}
            u[i]=add(u[i],p)
    return u
def evaluate(modes):
    u=field(modes);A=[[der(u[i],j) for j in range(3)] for i in range(3)]
    assert not add(*(A[i][i] for i in range(3)))
    S=[[scale(add(A[i][j],A[j][i]),F(1,2)) for j in range(3)] for i in range(3)]
    O=[[scale(add(A[i][j],scale(A[j][i],-1)),F(1,2)) for j in range(3)] for i in range(3)]
    w=[add(A[(i+2)%3][(i+1)%3],scale(A[(i+1)%3][(i+2)%3],-1)) for i in range(3)]
    M=[[der(w[i],j) for j in range(3)] for i in range(3)];Mt=tr(M)
    C=madd(mm(M,Mt),mm(Mt,M),-1);G=madd(mm(S,M),mm(M,S),-1);R=madd(mm(O,M),mm(M,O),-1)
    source=add(*(mul(A[i][j],A[j][i]) for i,j in product(range(3),repeat=2)))
    assert source.get((0,0,0),Z0)==Z0
    ph={k:cs(v,F(1,sum(x*x for x in k))) for k,v in source.items() if any(k)}
    H=[[der(der(ph,i),j) for j in range(3)] for i in range(3)]
    assert add(*(H[i][i] for i in range(3)))==scale(source,-1)
    p=-dot(H,C);rot=2*dot(G,R);o=-dot(mm(O,O),C);j=dot(S,C)
    assert rot==dot(madd(mm(S,O),mm(O,S),-1),C)
    assert not add(*(C[i][i] for i in range(3)))
    Q=sum(mean(M[i][j],M[i][j]) for i,j in product(range(3),repeat=2))
    L=sum(mean(p,p) for p in [add(*(der(der(w[i],l),l) for l in range(3))) for i in range(3)])
    P=sum(mean(w[i],mul(S[i][j],w[j])) for i,j in product(range(3),repeat=2))
    return dict(J=j,P=P,Q=Q,L=L,pressure=p,rotation=rot,omega_squared=o,total=p+rot+o)
POS=[([1,0,1],[1,0,-1],0),([1,1,1],[1,1,-2],1),([0,1,0],[-2,0,0],1),([1,-1,0],[-2,-2,0],1)]
NEG=[([1,1,1],[-2,2,0],1),([1,1,0],[1,-1,1],1),([0,0,1],[2,1,0],0),([1,0,1],[-1,0,1],1)]
results=[evaluate(POS),evaluate(NEG)]
assert results[0]==dict(J=F(9),P=F(2),Q=F(49),L=F(123),pressure=F(-148,15),rotation=F(145,4),omega_squared=F(51,8),total=F(3931,120))
assert results[1]==dict(J=F(19),P=F(4),Q=F(97,2),L=F(261,2),pressure=F(-202,15),rotation=F(-3363,16),omega_squared=F(-1939,32),total=F(-136439,480))
for label,m,r in zip(("positive","negative"),(POS,NEG),results):
    print("EXACT_PRESSURE_ROTATION",json.dumps(dict(label=label,modes=m,**{k:str(v) for k,v in r.items()})),flush=True)
# Scale both genuine periodic initial data by amplitude 4 to get active Z and Q growth at nu=2/25.
nu=F(2,25);amp=F(4)
for r in results:
    assert amp**3*r["P"]-nu*amp**2*r["Q"]>0
    assert amp**3*r["J"]-nu*amp**2*r["L"]>0
# Verify reference ledgers against pinned evidence, using exact stored input bytes.
for path,digest in (("material39.zip","917402387a80070e7a249b6d81c80e46840f5fd2a9a562b78ff0cb726f8dddee"),("alignment38.zip","335219614f27348fa9c7af742e42c86e0ca7b889604c2d503bfb5e1151ec1b92")):
    with open(path,"rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==digest
def load(path):
    with zipfile.ZipFile(path) as a:
        n=[n for n in a.namelist() if n=="summary.json" or n.endswith("/summary.json")]
        assert len(n)==1,n
        return json.loads(a.read(n[0]))
a=next(r for r in load("alignment38.zip")["snapshots"] if r["N"]==256 and abs(r["t"]-.759)<1e-10)
b=next(r for r in load("material39.zip")["results"] if r["N"]==256)
pressure=a["Ylog_pressure"];rotation=b["terms"]["rotation"]["logY_contribution"];omega=a["Ylog_rotation_squared"]
ref=dict(t=a["t"],N=256,pressure=pressure,rotation=rotation,omega_squared=omega,combined=pressure+rotation+omega,
    total=b["logY_total"],other=b["logY_total"]-pressure-rotation-omega)
print("REFERENCE_LEDGER",json.dumps(ref),flush=True)
# SAT checks enumerate exact amplitude-scaled initial fields, not independent unconstrained pressure matrices.
domain=list(product(range(2),range(1,129)))
def v(label,m):
    r=results[label];a=F(m,8)
    return (a**3*r["P"]-nu*a*a*r["Q"],2*(a**3*r["J"]-nu*a*a*r["L"]),a**4*r["total"],a**4*r["pressure"],a**4*r["rotation"],a**4*r["omega_squared"])
queries=[
 ("actual_active_both_positive_pressure_rotation",lambda l,m:v(l,m)[0]>0 and v(l,m)[1]>0 and v(l,m)[2]>0,"SAT"),
 ("actual_active_both_negative_pressure_rotation",lambda l,m:v(l,m)[0]>0 and v(l,m)[1]>0 and v(l,m)[2]<0,"SAT"),
 ("positive_family_rotation_combined_nonpositive",lambda l,m:l==0 and v(l,m)[2]<=0,"UNSAT"),
 ("negative_family_rotation_combined_nonnegative",lambda l,m:l==1 and v(l,m)[2]>=0,"UNSAT"),
 ("pressure_rotation_decomposition_failure",lambda l,m:v(l,m)[2]!=sum(v(l,m)[3:]),"UNSAT"),
 ("pressure_negative_but_combined_positive",lambda l,m:v(l,m)[3]<0 and v(l,m)[2]>0,"SAT")]
native=[]
for name,pred,expected in queries:
    allowed=[i for i,x in enumerate(domain) if pred(*x)]
    assert ("SAT" if allowed else "UNSAT")==expected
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
(out/"summary.json").write_text(json.dumps(dict(scope="exact smooth periodic initial fields, archived instantaneous reference; no whole-space pressure localization or global proof",fields=[{k:str(v) for k,v in r.items()} for r in results],modes=[POS,NEG],reference=ref,native=native),indent=2))
print("PRESSURE_ROTATION40_VERIFIED",len(native),flush=True)
