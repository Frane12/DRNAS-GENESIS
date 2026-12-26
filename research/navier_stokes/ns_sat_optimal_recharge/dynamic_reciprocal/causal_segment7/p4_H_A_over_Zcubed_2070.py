
"""Actual periodic P4 H=A/Z³ and D=(log H)' intervals, no PDE replay.
All original row dependencies verified; no D' inferred from H³.
"""
import json,sys,hashlib
from fractions import Fraction as F
from pathlib import Path
from original_axial_highorder_h1_exact import initial,verify,l2square
from original_axial_adaptive_h1_recenter import hash_map
sys.set_int_max_str_digits(0);S=10**14
def dec(x):
 if isinstance(x,dict):
  if set(x)=={"exact","preview"}:return F(x["exact"])
  return {k:dec(v) for k,v in x.items()}
 if isinstance(x,list):return [dec(v) for v in x]
 return x
def enc(x):
 if isinstance(x,F):return {"exact":str(x),"preview":float(x)}
 if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
 if isinstance(x,(tuple,list)):return [enc(v) for v in x]
 return x
def up(x):return F(-(-x.numerator*S//x.denominator),S)
def dn(x):return F(x.numerator*S//x.denominator,S)
def mul(a,b):
 z=[x*y for x in a for y in b];return dn(min(z)),up(max(z))
def div(a,b):assert b[0]>0;return mul(a,(1/b[1],1/b[0]))
def add(a,b):return dn(a[0]+b[0]),up(a[1]+b[1])
def sub(a,b):return add(a,(-b[1],-b[0]))
def scale(a,c):return mul(a,(F(c),F(c)))
def inter(a,b):
 c=(max(a[0],b[0]),min(a[1],b[1]));assert c[0]<=c[1],(a,b);return c
def sign(a):return "positive" if a[0]>0 else "negative" if a[1]<0 else "zero" if tuple(a)==(0,0) else "undecided"
def read(path,name):return dec(json.loads(next(Path(path).rglob(name)).read_text()))
old=read("old","p4_signed_chunk_reducer.json")
mid=read("mid","p4_signed_append2048.json")
prev=read("prev","p4_signed_append2059.json")
latest=read("latest","p4_signed_append2070.json")
chain=read("chain","p4_interval_chain_2070.json")
bar=read("chain","p4_moment_barriers_46.json")
state=json.loads(next(Path("state").rglob("*.checkpoint.json")).read_text());payload=state.pop("payload_sha256")
assert hashlib.sha256(json.dumps(state,sort_keys=True,separators=(',',':')).encode()).hexdigest()==payload==chain["checkpoint_payload"]==bar["payload_sha256"]==latest["checkpoint_payload"]
assert chain["terminal_hash"]==latest["chain_terminal"]=="e0398d393dcca422f5d48b6f8f0ae6d94fffdd5d2a32f2f2a3edaaacb02f4a6c"
for r,k in [(mid,1884),(prev,2048),(latest,2059)]:assert r["verified_prefix_rows"]==k and r["chain_terminal"]==chain["rows"][k+len(r["appended_rows"])-1]["row_hash"]
rows0=old["slabs"]+mid["appended_rows"]+prev["appended_rows"]+latest["appended_rows"]
assert len(rows0)==len(chain["rows"])==2070
u0=initial();verify(u0);assert hash_map(u0)==state["initial_hash"]
U0,Z0,A0,B0=[l2square(u0,j) for j in range(4)]
assert U0==F(99,16) and Z0==F(137,16)
H0=A0/Z0**3
nu=F(1,1000);rows=[];Dtotal=(F(0),F(0));positive=(F(0),F(0));negative=(F(0),F(0))
for i,(r,ch) in enumerate(zip(rows0,chain["rows"])):
 t0,t1=F(r["start"]),F(r["end"])
 assert t0==F(i,10000) and t1==F(i+1,10000) and r["dependency"]==ch["row_hash"] and r["segment"]==ch["segment"]
 U,Z,A,B,P,GA=[tuple(map(F,r[k])) for k in ("U","Z","A","B","P","GA")]
 assert Z[0]>0 and A[0]>0
 H=div(A,(Z[0]**3,Z[1]**3))
 # Two independently valid interval formulations, including common numerator.
 D=scale(sub(sub(div(GA,A),scale(div(P,Z),3)),scale(sub(div(B,A),scale(div(A,Z),3)),nu)),2)
 N=scale(sub(sub(mul(Z,GA),scale(mul(A,P),3)),scale(sub(mul(Z,B),scale((A[0]**2,A[1]**2),3)),nu)),2)
 D=inter(D,div(N,mul(A,Z)))
 # If C_N=GA/A−P/Z or m,V is already enclosed, leverage it without changing ownership.
 if r.get("C_N") is not None:
  D=inter(D,scale(sub(sub(tuple(map(F,r["C_N"])),scale(div(P,Z),2)),scale(sub(tuple(map(F,r["V"])),scale(div(A,Z),2)),nu)),2))
 h=t1-t0;Dtotal=add(Dtotal,scale(D,h));positive=add(positive,scale(tuple(max(F(0),v) for v in D),h));negative=add(negative,scale((max(F(0),-D[1]),max(F(0),-D[0])),h))
 rows.append(dict(index=i,start=t0,end=t1,segment=r["segment"],dependency=ch["row_hash"],H=H,D=D,Dsign=sign(D),Hprime=mul(H,D),prefix_integral_D=Dtotal))
# Exact initial center and final carried H² endpoint enclosure.
_,Ze,Ae,_=bar["moment_intervals"];Hend=div(tuple(Ae),(Ze[0]**3,Ze[1]**3))
Hend=inter(Hend,rows[-1]["H"])
ratio=(Hend[0]/H0,Hend[1]/H0)
# Rational log(x) via atanh expansion with strict remainder, valid all x>0.
def logiv(x):
 assert x>0
 z=(x-1)/(x+1);q=abs(z);term=z;v=F(0)
 for n in range(128):
  v+=2*term/(2*n+1);term*=z*z
 rem=2*q**257/(257*(1-q*q))
 return dn(v-rem),up(v+rem)
Dlog=(logiv(ratio[0])[0],logiv(ratio[1])[1])
Dintegral=inter(Dtotal,Dlog)
result=dict(scope="same periodic exact P4 path; Dprime not certified; no R3 inference",rows=rows,initial_moments=[U0,Z0,A0,B0],H0=H0,Hend=Hend,log_ratio=Dlog,integral_D_direct=Dtotal,integral_D=Dintegral,positive_variation=positive,negative_magnitude=negative,signs={z:sum(r["Dsign"]==z for r in rows) for z in ("positive","negative","zero","undecided")},range_H=[min(x["H"][0] for x in rows),max(x["H"][1] for x in rows)],range_D=[min(x["D"][0] for x in rows),max(x["D"][1] for x in rows)],chain_terminal=chain["terminal_hash"],checkpoint_payload=payload)
Path("p4_H_A_over_Zcubed_2070.json").write_text(json.dumps(enc(result),indent=2))
print("H_A_Z3_SUMMARY",json.dumps(enc({k:v for k,v in result.items() if k!="rows"})),flush=True)
