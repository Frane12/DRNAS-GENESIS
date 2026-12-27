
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
next9=read("next9","p4_signed_append2199.json")
prevlatest=read("priorchain","p4_signed_append2127.json")
prev9=read("oldappend","p4_signed_append2118.json")
priornew=read("prior2136","p4_signed_append2136.json")
prior2145=read("prior2145","p4_signed_append2145.json")
prior2153=read("prior2153","p4_signed_append2153.json")
prior2161=read("prior2161","p4_signed_append2161.json")
prior2169=read("prior2169","p4_signed_append2169.json")
prior2177=read("prior2177","p4_signed_append2177.json")
prior2185=read("prior2185","p4_signed_append2185.json")
prior2192=read("prior2192","p4_signed_append2192.json")
oldq=read("prior2192","p4_Q_A_over_Z5third_2192.json")
triad=json.loads(next(Path("final9").rglob("p4_full_weighted_triad_N5_2109.json")).read_text())
oldtriad=json.loads(next(Path("last").rglob("p4_full_weighted_triad_N5_2100.json")).read_text())
prevtriad=json.loads(next(Path("oldappend").rglob("p4_full_weighted_triad_N5_2118.json")).read_text())
nexttriad=json.loads(next(Path("next9").rglob("p4_full_weighted_triad_N5_2199.json")).read_text())
prevlatesttriad=json.loads(next(Path("priorchain").rglob("p4_full_weighted_triad_N5_2127.json")).read_text())
priornewtriad=json.loads(next(Path("prior2136").rglob("p4_full_weighted_triad_N5_2136.json")).read_text())
prior2145triad=json.loads(next(Path("prior2145").rglob("p4_full_weighted_triad_N5_2145.json")).read_text())
prior2153triad=json.loads(next(Path("prior2153").rglob("p4_full_weighted_triad_N5_2153.json")).read_text())
prior2161triad=json.loads(next(Path("prior2161").rglob("p4_full_weighted_triad_N5_2161.json")).read_text())
prior2169triad=json.loads(next(Path("prior2169").rglob("p4_full_weighted_triad_N5_2169.json")).read_text())
prior2177triad=json.loads(next(Path("prior2177").rglob("p4_full_weighted_triad_N5_2177.json")).read_text())
prior2185triad=json.loads(next(Path("prior2185").rglob("p4_full_weighted_triad_N5_2185.json")).read_text())
prior2192triad=json.loads(next(Path("prior2192").rglob("p4_full_weighted_triad_N5_2192.json")).read_text())
triadmap={r["index"]:r for r in oldtriad["rows"]+triad["rows"]+prevtriad["rows"]+prevlatesttriad["rows"]+priornewtriad["rows"]+prior2145triad["rows"]+prior2153triad["rows"]+prior2161triad["rows"]+prior2169triad["rows"]+prior2177triad["rows"]+prior2185triad["rows"]+prior2192triad["rows"]+nexttriad["rows"]}
chain=read("chain","p4_interval_chain_2199.json")
bar=read("chain","p4_moment_barriers_61.json")
state=json.loads(next(Path("state").rglob("*.checkpoint.json")).read_text());payload=state.pop("payload_sha256")
assert hashlib.sha256(json.dumps(state,sort_keys=True,separators=(',',':')).encode()).hexdigest()==payload==chain["checkpoint_payload"]==bar["payload_sha256"]==next9["checkpoint_payload"]
assert chain["terminal_hash"]==next9["chain_terminal"]==nexttriad["chain_terminal"]
for r,k in [(mid,1884),(prev,2048),(latest,2059),(fresh,2070),(newest,2080),(last,2090),(final9,2100),(prev9,2109),(prevlatest,2118),(priornew,2127),(prior2145,2136),(prior2153,2145),(prior2161,2153),(prior2169,2161),(prior2177,2169),(prior2185,2177),(prior2192,2185),(next9,2192)]:assert r["verified_prefix_rows"]==k and r["chain_terminal"]==chain["rows"][k+len(r["appended_rows"])-1]["row_hash"]
rows0=old["slabs"]+mid["appended_rows"]+prev["appended_rows"]+latest["appended_rows"]+fresh["appended_rows"]+newest["appended_rows"]+last["appended_rows"]+final9["appended_rows"]+prev9["appended_rows"]+prevlatest["appended_rows"]+priornew["appended_rows"]+prior2145["appended_rows"]+prior2153["appended_rows"]+prior2161["appended_rows"]+prior2169["appended_rows"]+prior2177["appended_rows"]+prior2185["appended_rows"]+prior2192["appended_rows"]+next9["appended_rows"]
assert len(rows0)==len(chain["rows"])==2199 and len(oldq['rows'])==2192
u0=initial();verify(u0);assert hash_map(u0)==state["initial_hash"]
U0,Z0,A0,B0=[l2square(u0,j) for j in range(4)]
assert U0==F(99,16) and Z0==F(137,16) and A0==F(219,16) and B0==F(401,16)
initial_exact_moments=[U0,Z0,A0,B0]


# Actual density entropy at true records, mean-normalized periodic measure and rho*=1.
# All 2199 rows are proven continuously growing records by independently signed Q audit.
# Pointwise Fourier bound ||grad e||inf,||omega_e||inf <=8||e||dotH3,
# since maxnorm integer lattice shells contain 24m²+2 points and sum (24m²+2)/m⁴<64.
nu=F(1,1000);segs=dec(state["accepted_state"])["segments"]
dyn=read("chain","p4_dynamic_h23_affine_2199.json")
fullq=read("signed2199","p4_Q_A_over_Z5third_2199.json")
assert dyn["checkpoint_payload"]==fullq["checkpoint_payload"]==payload
assert dyn["chain_terminal"]==fullq["chain_terminal"]==chain["terminal_hash"]
assert len(dyn["rows"])==len(fullq["rows"])==2199
def iv(x):return (F(x),F(x))
def sqrtiv(a):
 assert a[0]>=0
 lo=math.isqrt(a[0].numerator*S*S//a[0].denominator)
 hi=math.isqrt(a[1].numerator*S*S//a[1].denominator)
 if F(hi*hi,S*S)<a[1]:hi+=1
 return F(lo,S),F(hi,S)
def sq(a):
 if a[0]>=0:return (a[0]**2,a[1]**2)
 if a[1]<=0:return (a[1]**2,a[0]**2)
 return (F(0),max(a[0]**2,a[1]**2))
def powi(a,k):
 r=iv(1)
 for _ in range(k):r=mul(r,a)
 return r
def logsmall(x,N=20):
 # x in [1,2], exact atanh expansion; geometric rigorous positive remainder.
 assert 1<=x<=2
 a=(x-1)/(x+1);v=sum(2*a**(2*j+1)/F(2*j+1) for j in range(N));tail=2*a**(2*N+1)/(F(2*N+1)*(1-a*a))
 return v,v+tail
L2=logsmall(F(2))
def logpoint(x):
 assert x>=1
 k=0
 while x>2:x/=2;k+=1
 a,b=logsmall(x);return dn(a+k*L2[0]),up(b+k*L2[1])
def pol(a,h):return sum(x*h**i for i,x in enumerate(a))
def neg(a):return (-a[1],-a[0])
def nonneg(a):
 assert a[1]>=0;return max(F(0),a[0]),a[1]
def add_dt(total,a,dt):return add(total,scale(a,dt))
def cap_entropy(gmax):
 assert gmax>=1
 L=logpoint(1+gmax);H=(logpoint(F(2))[0],L[1])
 # T=∫g²/(1+g): Jensen convex, ∫g=1. Upper uses g/(1+g)<=gmax/(1+gmax).
 T=(F(1,2),up(gmax/(1+gmax)));J=add(H,T)
 w=up(L[1]+gmax/(1+gmax)) # sup h'
 return H,T,J,w
# t=0 exact Z0, initial Fourier coefficient gradient l1 bound; no propagated error.
G0=pol(segs[0]["data"]["M0l1"][1],F(0));H0,T0,J0,w0=cap_entropy(up(G0**2/Z0))
S0=div(H0,iv(Z0));MH0=scale(H0,Z0)
rows=[];direct=[iv(0) for _ in range(3)];diss=[iv(0) for _ in range(3)];drift=[iv(0) for _ in range(3)]
for i,(r,ch,dr,qr) in enumerate(zip(rows0,chain["rows"],dyn["rows"],fullq["rows"])):
 t0,t1=F(r["start"]),F(r["end"]);dt=t1-t0
 assert t0==F(i,10000) and t1==F(i+1,10000)
 assert r["dependency"]==ch["row_hash"]==dr["dependency"]==qr["dependency"] and dr["index"]==qr["index"]==i
 assert qr["record"]=="all" and qr["Zprime_sign"]=="positive"
 seg=segs[r["segment"]];d=seg["data"];h=t1-seg["start"]
 U,Z,A,P=[tuple(map(F,r[k])) for k in ("U","Z","A","P")]
 assert min(U[0],Z[0],A[0])>0
 # Physical omega inf and S operator inf bounded by same center full Fourier derivative l1 radius plus H3 error.
 Ginf=pol(d["M0l1"][1],h)+8*F(dr["poly_radii"][3])
 gmax=up(Ginf**2/Z[0]);H,T,J,w=cap_entropy(gmax);Siv=div(H,Z);MH=mul(Z,H)
 Mprime=inter(scale(sub(P,scale(A,nu)),2),tuple(map(F,qr["Zprime"])))
 assert Mprime[0]>0
 # D=nu/M∫h''(g)|grad g|², h''<=2, |grad g|²<=4 omega_inf² |grad omega|²/M².
 D=(F(0),div(scale(A,8*nu*Ginf**2),powi(Z,3))[1])
 # Weighted net source N=∫h'(g)(p_st-nu|grad omega|²). It is not signed by P.
 # Center weight w/2 gives signed mean P-nuA plus absolute error from |p_st|<=Ginf|omega|².
 mean=scale(sub(P,scale(A,nu)),w/2);err=scale(add(scale(Z,Ginf),scale(A,nu)),w/2)[1]
 N=add(mean,(-err,err))
 # Independent pointwise bound |∫h' p_st|<=Ginf*Z*J, and viscous term between -nu*w*A and 0.
 prodcap=scale(mul(Z,J),Ginf)[1];N=inter(N,(-up(prodcap+nu*w*A[1]),prodcap))
 B=div(scale(N,2),sq(Z))
 MB=inter(mul(Z,B),div(scale(N,2),Z))
 M2B=inter(mul(Z,MB),scale(N,2))
 # Exact whole-history three forms. All record terms retained, no debit of other reserves.
 Dterms=[D,mul(Z,D),mul(sq(Z),D)]
 Rterms=[mul(div(Mprime,sq(Z)),add(H,J)),mul(div(Mprime,Z),J),mul(Mprime,T)]
 Bterms=[B,MB,M2B]
 for k in range(3):
  direct[k]=add_dt(direct[k],Bterms[k],dt);diss[k]=add_dt(diss[k],Dterms[k],dt);drift[k]=add_dt(drift[k],Rterms[k],dt)
 # Jensen T>=1/2 gives exact additional cumulative bound ∫M' T>=.5(M(T)-M0); J>=log2+.5 similarly.
 zchange=nonneg(sub(Z,iv(Z0)))
 logratio=(logpoint(max(F(1),Z[0]/Z0))[0],logpoint(max(F(1),Z[1]/Z0))[1])
 drift1=(max(drift[1][0],scale(logratio,logpoint(F(2))[0]+F(1,2))[0]),drift[1][1])
 drift2=(max(drift[2][0],scale(zchange,F(1,2))[0]),drift[2][1])
 balances=[add(add(sub(Siv,S0),diss[0]),drift[0]),add(add(sub(H,H0),diss[1]),drift1),add(add(sub(MH,MH0),diss[2]),drift2)]
 tight=[inter(direct[k],balances[k]) for k in range(3)]
 rows.append(dict(index=i,start=t0,end=t1,dependency=ch["row_hash"],rho_star=1,M=Z,Mprime=Mprime,Ginf_upper=Ginf,gmax=gmax,H=H,S=Siv,MH=MH,T=T,J=J,D=D,B=B,MB=MB,M2B=M2B,record_drift=Rterms,prefix_direct=list(direct),prefix_diss=list(diss),prefix_drift=list(drift),prefix_signed_identity=balances,prefix_signed_intersection=tight))
keys=("H","S","MH","T","J","D","B","MB","M2B")
summary=dict(counts={k:{s:sum(sign(r[k])==s for r in rows) for s in ("positive","negative","zero","undecided")} for k in keys},
 initial=dict(H=H0,S=S0,MH=MH0,Ginf_upper=G0),final=rows[-1],
 ranges={k:[min(r[k][0] for r in rows),max(r[k][1] for r in rows)] for k in keys})
print("P4_RECORD_ENTROPY_2199_SUMMARY",json.dumps(enc(summary)),flush=True)
json.dump(enc(dict(scope="actual 2199 periodic true records; rigorous rho*=1 coarse spatial entropy bounds and signed unweighting, not exact spatial contraction, no R3 transfer",checkpoint_payload=payload,chain_terminal=chain["terminal_hash"],summary=summary,rows=rows)),open("p4_record_entropy_2199.json","w"),sort_keys=True)
