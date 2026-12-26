
"""Common full weighted Fourier transfer entering WJ, on fresh actual P4 center.
N5=3 Z GA−5 A P. Actual polynomial residual contraction norm²=9 Z² B−5 Z A².
Combine all triads before absolute, then inherited H¹/H²/H³ perturbation.
Neither individual triad sign nor true temporal derivative is asserted.
"""
import json,sys,math
from fractions import Fraction as Q
from pathlib import Path
sys.set_int_max_str_digits(0);S=10**14
def read(p,n):return json.loads(next(Path(p).rglob(n)).read_text())
def dec(x):
 if isinstance(x,str):return Q(x)
 if isinstance(x,list):return [dec(v) for v in x]
 return x
def enc(x):
 if isinstance(x,Q):return str(x)
 if isinstance(x,(tuple,list)):return [enc(v) for v in x]
 if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
 return x
def up(x):
 assert x>=0
 y=-(-x.numerator*S*S//x.denominator);r=math.isqrt(y);r+=r*r<y
 return Q(r,S)
def ceil(x):return Q(-(-x.numerator*S//x.denominator),S)
def floor(x):return Q(x.numerator*S//x.denominator,S)
def add(a,b):return [floor(a[0]+b[0]),ceil(a[1]+b[1])]
def mul(a,b):
 z=[x*y for x in a for y in b];return [floor(min(z)),ceil(max(z))]
def sc(a,c):return mul(a,[Q(c),Q(c)])
def sub(a,b):return add(a,[-b[1],-b[0]])
def div(a,b):assert b[0]>0;return mul(a,[1/b[1],1/b[0]])
def inter(a,b):
 c=[max(a[0],b[0]),min(a[1],b[1])];assert c[0]<=c[1];return c
def pmul(a,b):
 r=[Q(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):r[i+j]+=x*y
 return r
def padd(a,b,c=1):
 r=[Q(0)]*max(len(a),len(b))
 for i,x in enumerate(a):r[i]+=x
 for i,x in enumerate(b):r[i]+=c*x
 return r
def psc(a,c):return [c*x for x in a]
def iv(a,l,h):
 z=[(x*l**i,x*h**i) for i,x in enumerate(a)]
 return [sum(min(t) for t in z),sum(max(t) for t in z)]
new=read("chain","p4_new10_2100_stored_signed.json");led=json.loads(Path("p4_signed_append2100.json").read_text())
assert len(new["proofs"])==1 and len(new["intervals"])==len(led["appended_rows"])==10 and new["chain_terminal"]==led["chain_terminal"]
pr=new["proofs"][0];U,Z,A,B,P0,GA0=(dec(pr["polynomial"][k]) for k in ("U","Z","A","B","P0","GA0"))
N0=padd(psc(pmul(Z,GA0),3),psc(pmul(A,P0),5),-1)
C=padd(psc(pmul(pmul(Z,Z),B),9),psc(pmul(Z,pmul(A,A)),5),-1)
start=Q(pr["start"]);rows=[];total=[Q(0),Q(0)];total_X=[Q(0),Q(0)]
for j,(r,lr) in enumerate(zip(new["intervals"],led["appended_rows"])):
 assert r["index"]==lr["index"]==2090+j and r["dependency"]==lr["dependency"]
 l,h=Q(r["start"])-start,Q(r["end"])-start
 Niv=iv(N0,l,h);Civ=iv(C,l,h);assert Civ[1]>=0
 residual=Q(r["polynomial_residual_H1_upper"])*up(Civ[1]);Nv=[Niv[0]-residual,Niv[1]+residual]
 _,Zv,Av,_=dec(r["center_moments"]);_,dz,da,_=dec(r["delta_moments"])
 Piv,GAiv=dec(r["center_P"]),dec(r["center_GA"]);dP,dGA=Q(r["delta_P"]),Q(r["delta_GA"])
 defect=3*((Zv[1]+dz)*dGA+dz*max(map(abs,GAiv)))+5*((Av[1]+da)*dP+da*max(map(abs,Piv)))
 Nt=[Nv[0]-defect,Nv[1]+defect]
 _,Zt,At,Bt=dec(r["true_moments"]);P,GA=dec(r["true_P"]),dec(r["true_GA"])
 Nt=inter(Nt,sub(sc(mul(Zt,GA),3),sc(mul(At,P),5)))
 # Transfer per A, normalized as entering WJ/2; and existing record-weight X.
 N5_AZ=div(Nt,sc(mul(At,Zt),3))
 X=[Q(x["exact"]) for x in lr["X"]]
 total=add(total,sc(N5_AZ,h-l));total_X=add(total_X,sc(div(N5_AZ,X),h-l))
 rows.append(dict(index=r["index"],dependency=r["dependency"],start=l+start,end=h+start,N5_poly=Niv,common_residual_normsquare=Civ,residual_error=residual,N5_center=Nv,true_error=defect,N5_true=Nt,transfer_N5_over3AZ=N5_AZ,record_X=X,sign="positive" if Nt[0]>0 else "negative" if Nt[1]<0 else "undecided"))
out=dict(scope="all weighted triads same actual periodic center; no individual triad sign/no true slopes/no C4",chain_terminal=new["chain_terminal"],rows=rows,polynomial_N5=N0,polynomial_common_residual_square=C,range_N5=[min(r["N5_true"][0] for r in rows),max(r["N5_true"][1] for r in rows)],integral_N5_over3AZ=total,integral_N5_over3AZX=total_X,signs={k:sum(r["sign"]==k for r in rows) for k in ("positive","negative","undecided")})
Path("p4_full_weighted_triad_N5_2100.json").write_text(json.dumps(enc(out),indent=2))
print("N5_WEIGHTED_TRIAD_SUMMARY",json.dumps(enc({k:v for k,v in out.items() if k not in ("rows","polynomial_N5","polynomial_common_residual_square")})),flush=True)
