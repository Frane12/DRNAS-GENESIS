
"""Actual periodic P4 Q=A/Z^(5/3) and signed log rate intervals, no PDE replay.
All original row dependencies verified; no D' inferred from H³.
"""
import json,sys,hashlib,math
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
fresh=read("fresh","p4_signed_append2080.json")
newest=read("newest","p4_signed_append2090.json")
last=read("last","p4_signed_append2100.json")
final9=read("final9","p4_signed_append2109.json")
next9=read("next9","p4_signed_append2192.json")
prevlatest=read("priorchain","p4_signed_append2127.json")
prev9=read("oldappend","p4_signed_append2118.json")
priornew=read("prior2136","p4_signed_append2136.json")
prior2145=read("prior2145","p4_signed_append2145.json")
prior2153=read("prior2153","p4_signed_append2153.json")
prior2161=read("prior2161","p4_signed_append2161.json")
prior2169=read("prior2169","p4_signed_append2169.json")
prior2177=read("prior2177","p4_signed_append2177.json")
prior2185=read("prior2185","p4_signed_append2185.json")
oldq=read("prior2185","p4_Q_A_over_Z5third_2185.json")
triad=json.loads(next(Path("final9").rglob("p4_full_weighted_triad_N5_2109.json")).read_text())
oldtriad=json.loads(next(Path("last").rglob("p4_full_weighted_triad_N5_2100.json")).read_text())
prevtriad=json.loads(next(Path("oldappend").rglob("p4_full_weighted_triad_N5_2118.json")).read_text())
nexttriad=json.loads(next(Path("next9").rglob("p4_full_weighted_triad_N5_2192.json")).read_text())
prevlatesttriad=json.loads(next(Path("priorchain").rglob("p4_full_weighted_triad_N5_2127.json")).read_text())
priornewtriad=json.loads(next(Path("prior2136").rglob("p4_full_weighted_triad_N5_2136.json")).read_text())
prior2145triad=json.loads(next(Path("prior2145").rglob("p4_full_weighted_triad_N5_2145.json")).read_text())
prior2153triad=json.loads(next(Path("prior2153").rglob("p4_full_weighted_triad_N5_2153.json")).read_text())
prior2161triad=json.loads(next(Path("prior2161").rglob("p4_full_weighted_triad_N5_2161.json")).read_text())
prior2169triad=json.loads(next(Path("prior2169").rglob("p4_full_weighted_triad_N5_2169.json")).read_text())
prior2177triad=json.loads(next(Path("prior2177").rglob("p4_full_weighted_triad_N5_2177.json")).read_text())
prior2185triad=json.loads(next(Path("prior2185").rglob("p4_full_weighted_triad_N5_2185.json")).read_text())
triadmap={r["index"]:r for r in oldtriad["rows"]+triad["rows"]+prevtriad["rows"]+prevlatesttriad["rows"]+priornewtriad["rows"]+prior2145triad["rows"]+prior2153triad["rows"]+prior2161triad["rows"]+prior2169triad["rows"]+prior2177triad["rows"]+prior2185triad["rows"]+nexttriad["rows"]}
chain=read("chain","p4_interval_chain_2192.json")
bar=read("chain","p4_moment_barriers_60.json")
state=json.loads(next(Path("state").rglob("*.checkpoint.json")).read_text());payload=state.pop("payload_sha256")
assert hashlib.sha256(json.dumps(state,sort_keys=True,separators=(',',':')).encode()).hexdigest()==payload==chain["checkpoint_payload"]==bar["payload_sha256"]==next9["checkpoint_payload"]
assert chain["terminal_hash"]==next9["chain_terminal"]==nexttriad["chain_terminal"]
for r,k in [(mid,1884),(prev,2048),(latest,2059),(fresh,2070),(newest,2080),(last,2090),(final9,2100),(prev9,2109),(prevlatest,2118),(priornew,2127),(prior2145,2136),(prior2153,2145),(prior2161,2153),(prior2169,2161),(prior2177,2169),(prior2185,2177),(next9,2185)]:assert r["verified_prefix_rows"]==k and r["chain_terminal"]==chain["rows"][k+len(r["appended_rows"])-1]["row_hash"]
rows0=old["slabs"]+mid["appended_rows"]+prev["appended_rows"]+latest["appended_rows"]+fresh["appended_rows"]+newest["appended_rows"]+last["appended_rows"]+final9["appended_rows"]+prev9["appended_rows"]+prevlatest["appended_rows"]+priornew["appended_rows"]+prior2145["appended_rows"]+prior2153["appended_rows"]+prior2161["appended_rows"]+prior2169["appended_rows"]+prior2177["appended_rows"]+prior2185["appended_rows"]+next9["appended_rows"]
assert len(rows0)==len(chain["rows"])==2192 and len(oldq['rows'])==2185
u0=initial();verify(u0);assert hash_map(u0)==state["initial_hash"]
U0,Z0,A0,B0=[l2square(u0,j) for j in range(4)]
assert U0==F(99,16) and Z0==F(137,16) and A0==F(219,16) and B0==F(401,16)
initial_exact_moments=[U0,Z0,A0,B0]


# All-slab coarse actual bounds and first 100 exact projected refinements.
# Unit mean-zero torus: ||grad e||_inf, ||e||_inf <= 8 ||L^(3/2)e||_2:
# count maxnorm lattice shells 24m^2+2, sum <=24*2+2*(4/3)<64.
# For curl the Fourier multiplier norm <= |k|, same bound. No R3 transfer.
nu=F(1,1000);segs=dec(state["accepted_state"])["segments"]
dyn=read("chain","p4_dynamic_h23_affine_2192.json")
scalar=read("scalar","p4_scalar_projected_commutator_first_segment_2177.json")
tensor=read("tensor","p4_projected_common_tensor_first_segment_2177.json")
assert dyn["checkpoint_payload"]==payload and dyn["chain_terminal"]==chain["terminal_hash"]
assert len(dyn["rows"])==2192 and len(scalar["rows"])==len(tensor["rows"])==100
def iv(x):return (F(x),F(x))
def neg(a):return (-a[1],-a[0])
def sq(a):
 if a[0]>=0:return (a[0]**2,a[1]**2)
 if a[1]<=0:return (a[1]**2,a[0]**2)
 return (F(0),max(a[0]**2,a[1]**2))
def sqrtiv(a):
 assert a[0]>=0
 lo=math.isqrt(a[0].numerator*S*S//a[0].denominator)
 hi=math.isqrt(a[1].numerator*S*S//a[1].denominator)
 if F(hi*hi,S*S)<a[1]:hi+=1
 return (F(lo,S),F(hi,S))
def nonneg(a):
 assert a[1]>=0;return (max(F(0),a[0]),a[1])
def symmetric(a):return (-a[1],a[1])
def positivepart(a):return (max(F(0),a[0]),max(F(0),a[1]))
def powi(a,k):
 r=iv(1)
 for _ in range(k):r=mul(r,a)
 return r
def pol(a,h):return sum(x*h**i for i,x in enumerate(a))
def hull(a,b):return (min(a[0],b[0]),max(a[1],b[1]))
def reaction(K,chi,x,eta,zeta):
 pi=add(K,chi);vals=[]
 if x[1]>=0:
  xx=(max(F(0),x[0]),x[1])
  vals.append(add(add(mul(add(iv(3),xx),eta),zeta),scale(sq(sub(xx,pi)),F(1,2))))
 if x[0]<0:
  yy=positivepart(neg(x))
  vals.append(sub(add(add(add(mul(add(iv(3),yy),eta),zeta),scale(sq(sub(pi,yy)),F(1,2))),scale(sq(yy),2)),powi(yy,3)))
 return vals[0] if len(vals)==1 else hull(*vals)
rows=[]
for i,(r,ch,dr) in enumerate(zip(rows0,chain["rows"],dyn["rows"])):
 t0,t1=F(r["start"]),F(r["end"])
 assert t0==F(i,10000) and t1==F(i+1,10000)
 assert r["dependency"]==ch["row_hash"]==dr["dependency"] and r["segment"]==ch["segment"]==dr["segment"] and dr["index"]==i
 seg=segs[r["segment"]];d=seg["data"];h=t1-seg["start"]
 U,Z,A,P=[tuple(map(F,r[k])) for k in ("U","Z","A","P")]
 assert min(U[0],Z[0],A[0])>0
 # Fourier l1 radius of center polynomial plus valid full polynomial H3 error radius.
 # d.M0l1 bounds each coefficient's derivative moment sum.
 E3=F(dr["poly_radii"][3]);Uinf=pol(d["M0l1"][0],h)+8*E3;Ginf=pol(d["M0l1"][1],h)+8*E3
 p=div(P,Z);c=div(Z,U);K=div(mul(U,A),sq(Z));chi=div(mul(U,sub(P,scale(A,nu))),scale(sq(Z),nu))
 pi=add(K,chi);d0=div(sq(U),scale(powi(Z,3),2*nu**2));dH=mul(c,d0)
 # q=S omega, div(omega tensor u). q has mean zero. ||L^-1/2 q|| <= min(||q||,||u tensor omega||).
 q2=scale(Z,Ginf**2);Wq2=scale(Z,min(Ginf,Uinf)**2)
 V=nonneg(sub((F(0),q2[1]),div(sq(P),Z)))
 # Centering in H^-1 yields H²<=V and <=Wq²-C²/U.
 C=symmetric(sqrtiv(mul(U,Wq2)))
 # C=pU+<L^-1 omega-(U/Z)omega,v>, norm² <= U-U²/Z (k_min=1).
 C=inter(C,add(mul(p,U),symmetric(sqrtiv(mul(nonneg(sub(U,div(sq(U),Z))),V)))))
 H2=nonneg(sub((F(0),Wq2[1]),div(sq(C),U)));H2=inter(H2,(F(0),V[1]))
 x=div(C,scale(Z,nu));eta=mul(dH,H2);zeta=mul(d0,V)
 if i<100:
  sr,tr=scalar["rows"][i],tensor["rows"][i]
  assert sr["dependency"]==tr["dependency"]==ch["row_hash"] and sr["index"]==tr["index"]==i
  C=inter(C,sr["C"]);x=inter(div(C,scale(Z,nu)),sr["Ctilde"])
  K=inter(K,sr["K"]);chi=inter(chi,sr["chi"]);pi=add(K,chi)
  V=inter(V,sr["V"]);H2=inter(inter(H2,sr["Vminus1"]),tr["H2"])
  d0=inter(d0,sr["d0"]);dH=mul(d0,c);eta=mul(dH,H2);zeta=inter(mul(d0,V),sr["zeta"])
 # Retain exact covariance inequality, no division unless positive denominator.
 gap=nonneg(sub(K,iv(1)));cov=scale(mul(gap,eta),2)
 delta=inter(sub(x,pi),symmetric(sqrtiv(cov)))
 x=inter(x,add(pi,delta))
 if gap[0]>0:eta=inter(eta,(div(sq(delta),scale(gap,2))[0],eta[1]))
 y=positivepart(neg(x));yeta=mul(y,eta);y3=powi(y,3);eta_minus_y2=sub(eta,sq(y))
 R2=reaction(K,chi,x,eta,zeta);rad=scale(mul(U,Z),1/nu**4);rad2=sq(rad)
 # F=(grad pressure tensor omega)+2nu sum(grad u tensor grad omega).
 # ||grad pressure||2 <= ||u||inf sqrt(Z), ||omega||inf <= Ginf.
 # G=grad L^-1 omega, ||G||²=U, G perpendicular H exactly.
 Fbound=Uinf*sqrtiv(Z)[1]*Ginf+2*nu*Ginf*sqrtiv(A)[1]
 if i<100:
  FG=scalar["rows"][i]["F_G"];HF=tensor["rows"][i]["HF"]
  first=sub(HF,scale(mul(mul(c,y),FG),2*nu));first_method="exact_affine_HF_FG_with_error"
 else:
  norm2=add(H2,scale(mul(mul(sq(c),sq(y)),U),4*nu**2))
  first=symmetric(scale(sqrtiv(norm2),Fbound));first_method="orthogonal_norm_Cauchy"
 # No signed HS,H or GS,H full contractions in inherited moment data.
 # Enclose source jointly but do not infer sign beyond these rigorous intervals.
 second=symmetric(scale(H2,Ginf))
 third=symmetric(scale(sqrtiv(mul(U,H2)),Ginf))
 source1=mul(div(d0,iv(nu)),first);source2=mul(div(d0,iv(nu)),second)
 source3=scale(mul(mul(y,dH),third),-4)
 rhs=mul(rad2,add(add(source1,source2),source3))
 row=dict(index=i,start=t0,end=t1,dependency=ch["row_hash"],C=C,x=x,y=y,eta=eta,zeta=zeta,pi=pi,delta=delta,yeta=yeta,y3=y3,eta_minus_y2=eta_minus_y2,R2=R2,r2eta=mul(rad2,eta),r2R2=mul(rad2,R2),rhs=rhs,source1=source1,source2=source2,source3=source3,first_method=first_method,refined=i<100,Uinf_upper=Uinf,Ginf_upper=Ginf,H2=H2)
 rows.append(row)
keys=("C","x","y","eta","zeta","pi","delta","yeta","y3","eta_minus_y2","R2","r2eta","r2R2","rhs","source1","source2","source3")
def counts(rs):return {k:{s:sum(sign(r[k])==s for r in rs) for s in ("positive","negative","zero","undecided")} for k in keys}
summary=dict(counts=counts(rows),refined100=counts(rows[:100]),coarse2092=counts(rows[100:]),range={k:[min(r[k][0] for r in rows),max(r[k][1] for r in rows)] for k in keys})
print("R2_HMINUS1_2192_SUMMARY",json.dumps(enc(summary)),flush=True)
json.dump(enc(dict(scope="actual 2192 periodic slabs: first 100 refined projected enclosures, remaining 2092 rigorous coarse norm screen; no signed HS or GS contractions, no uniform R3 conclusions",checkpoint_payload=payload,chain_terminal=chain["terminal_hash"],summary=summary,rows=rows)),open("p4_r2_Hminus1_screen_2192.json","w"),sort_keys=True)
