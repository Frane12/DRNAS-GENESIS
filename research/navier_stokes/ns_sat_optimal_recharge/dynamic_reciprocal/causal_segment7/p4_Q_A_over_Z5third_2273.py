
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
next9=read("next9","p4_signed_append2273.json")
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
prior2199=read("prior2199","p4_signed_append2199.json")
prior2206=read("prior2206","p4_signed_append2206.json")
prior2213=read("prior2213","p4_signed_append2213.json")
prior2220=read("prior2220","p4_signed_append2220.json")
prior2227=read("prior2227","p4_signed_append2227.json")
prior2234=read("prior2234","p4_signed_append2234.json")
prior2240=read("prior2240","p4_signed_append2240.json")
prior2246=read("prior2246","p4_signed_append2246.json")
prior2252=read("prior2252","p4_signed_append2252.json")
prior2258=read("prior2258","p4_signed_append2258.json")
prior2264=read("prior2264","p4_signed_append2264.json")
prior2270=read("prior2270","p4_signed_append2270.json")
oldq=read("prior2270","p4_Q_A_over_Z5third_2270.json")
triad=json.loads(next(Path("final9").rglob("p4_full_weighted_triad_N5_2109.json")).read_text())
oldtriad=json.loads(next(Path("last").rglob("p4_full_weighted_triad_N5_2100.json")).read_text())
prevtriad=json.loads(next(Path("oldappend").rglob("p4_full_weighted_triad_N5_2118.json")).read_text())
nexttriad=json.loads(next(Path("next9").rglob("p4_full_weighted_triad_N5_2273.json")).read_text())
prevlatesttriad=json.loads(next(Path("priorchain").rglob("p4_full_weighted_triad_N5_2127.json")).read_text())
priornewtriad=json.loads(next(Path("prior2136").rglob("p4_full_weighted_triad_N5_2136.json")).read_text())
prior2145triad=json.loads(next(Path("prior2145").rglob("p4_full_weighted_triad_N5_2145.json")).read_text())
prior2153triad=json.loads(next(Path("prior2153").rglob("p4_full_weighted_triad_N5_2153.json")).read_text())
prior2161triad=json.loads(next(Path("prior2161").rglob("p4_full_weighted_triad_N5_2161.json")).read_text())
prior2169triad=json.loads(next(Path("prior2169").rglob("p4_full_weighted_triad_N5_2169.json")).read_text())
prior2177triad=json.loads(next(Path("prior2177").rglob("p4_full_weighted_triad_N5_2177.json")).read_text())
prior2185triad=json.loads(next(Path("prior2185").rglob("p4_full_weighted_triad_N5_2185.json")).read_text())
prior2192triad=json.loads(next(Path("prior2192").rglob("p4_full_weighted_triad_N5_2192.json")).read_text())
prior2199triad=json.loads(next(Path("prior2199").rglob("p4_full_weighted_triad_N5_2199.json")).read_text())
prior2206triad=json.loads(next(Path("prior2206").rglob("p4_full_weighted_triad_N5_2206.json")).read_text())
prior2213triad=json.loads(next(Path("prior2213").rglob("p4_full_weighted_triad_N5_2213.json")).read_text())
prior2220triad=json.loads(next(Path("prior2220").rglob("p4_full_weighted_triad_N5_2220.json")).read_text())
prior2227triad=json.loads(next(Path("prior2227").rglob("p4_full_weighted_triad_N5_2227.json")).read_text())
prior2234triad=json.loads(next(Path("prior2234").rglob("p4_full_weighted_triad_N5_2234.json")).read_text())
prior2240triad=json.loads(next(Path("prior2240").rglob("p4_full_weighted_triad_N5_2240.json")).read_text())
prior2246triad=json.loads(next(Path("prior2246").rglob("p4_full_weighted_triad_N5_2246.json")).read_text())
prior2252triad=json.loads(next(Path("prior2252").rglob("p4_full_weighted_triad_N5_2252.json")).read_text())
prior2258triad=json.loads(next(Path("prior2258").rglob("p4_full_weighted_triad_N5_2258.json")).read_text())
prior2264triad=json.loads(next(Path("prior2264").rglob("p4_full_weighted_triad_N5_2264.json")).read_text())
prior2270triad=json.loads(next(Path("prior2270").rglob("p4_full_weighted_triad_N5_2270.json")).read_text())
triadmap={r["index"]:r for r in oldtriad["rows"]+triad["rows"]+prevtriad["rows"]+prevlatesttriad["rows"]+priornewtriad["rows"]+prior2145triad["rows"]+prior2153triad["rows"]+prior2161triad["rows"]+prior2169triad["rows"]+prior2177triad["rows"]+prior2185triad["rows"]+prior2192triad["rows"]+prior2199triad["rows"]+prior2206triad["rows"]+prior2213triad["rows"]+prior2220triad["rows"]+prior2227triad["rows"]+prior2234triad["rows"]+prior2240triad["rows"]+prior2246triad["rows"]+prior2252triad["rows"]+prior2258triad["rows"]+prior2264triad["rows"]+prior2270triad["rows"]+nexttriad["rows"]}
chain=read("chain","p4_interval_chain_2273.json")
bar=read("chain","p4_moment_barriers_73.json")
state=json.loads(next(Path("state").rglob("*.checkpoint.json")).read_text());payload=state.pop("payload_sha256")
assert hashlib.sha256(json.dumps(state,sort_keys=True,separators=(',',':')).encode()).hexdigest()==payload==chain["checkpoint_payload"]==bar["payload_sha256"]==next9["checkpoint_payload"]
assert chain["terminal_hash"]==next9["chain_terminal"]==nexttriad["chain_terminal"]
for r,k in [(mid,1884),(prev,2048),(latest,2059),(fresh,2070),(newest,2080),(last,2090),(final9,2100),(prev9,2109),(prevlatest,2118),(priornew,2127),(prior2145,2136),(prior2153,2145),(prior2161,2153),(prior2169,2161),(prior2177,2169),(prior2185,2177),(prior2192,2185),(prior2199,2192),(prior2206,2199),(prior2213,2206),(prior2220,2213),(prior2227,2220),(prior2234,2227),(prior2240,2234),(prior2246,2240),(prior2252,2246),(prior2258,2252),(prior2264,2258),(prior2270,2264),(next9,2270)]:assert r["verified_prefix_rows"]==k and r["chain_terminal"]==chain["rows"][k+len(r["appended_rows"])-1]["row_hash"]
rows0=old["slabs"]+mid["appended_rows"]+prev["appended_rows"]+latest["appended_rows"]+fresh["appended_rows"]+newest["appended_rows"]+last["appended_rows"]+final9["appended_rows"]+prev9["appended_rows"]+prevlatest["appended_rows"]+priornew["appended_rows"]+prior2145["appended_rows"]+prior2153["appended_rows"]+prior2161["appended_rows"]+prior2169["appended_rows"]+prior2177["appended_rows"]+prior2185["appended_rows"]+prior2192["appended_rows"]+prior2199["appended_rows"]+prior2206["appended_rows"]+prior2213["appended_rows"]+prior2220["appended_rows"]+prior2227["appended_rows"]+prior2234["appended_rows"]+prior2240["appended_rows"]+prior2246["appended_rows"]+prior2252["appended_rows"]+prior2258["appended_rows"]+prior2264["appended_rows"]+prior2270["appended_rows"]+next9["appended_rows"]
assert len(rows0)==len(chain["rows"])==2273 and len(oldq['rows'])==2270
u0=initial();verify(u0);assert hash_map(u0)==state["initial_hash"]
U0,Z0,A0,B0=[l2square(u0,j) for j in range(4)]
assert U0==F(99,16) and Z0==F(137,16) and A0==F(219,16) and B0==F(401,16)
initial_exact_moments=[U0,Z0,A0,B0]

Q30=A0**3/Z0**5
nu=F(1,1000);rows=[];Qtotal=(F(0),F(0));positive=(F(0),F(0));negative=(F(0),F(0));record_total=(F(0),F(0));Mlo=Mhi=Z0;mono_prefix=True;clock=(F(0),F(0));WJtotal=(F(0),F(0));WJpos=(F(0),F(0));WJneg=(F(0),F(0));JEtotal=(F(0),F(0));logUQtotal=(F(0),F(0))
def rootfloor(x,n,d=S):
 assert x>=0
 y=x.numerator*d**n//x.denominator
 if n==4:r=math.isqrt(math.isqrt(y))
 else:
  assert n==3
  l,r=0,1<<(y.bit_length()//3+1)
  while l+1<r:
   m=(l+r)//2
   if m**3<=y:l=m
   else:r=m
  r=l
 assert r**n<=y<(r+1)**n
 return F(r,d)
def rootiv(a,n):
 return rootfloor(a[0],n),rootfloor(a[1],n)+F(1,S)
for i,(r,ch) in enumerate(zip(rows0,chain["rows"])):
 t0,t1=F(r["start"]),F(r["end"])
 assert t0==F(i,10000) and t1==F(i+1,10000) and r["dependency"]==ch["row_hash"] and r["segment"]==ch["segment"]
 U,Z,A,B,P,GA,ell,ellP=[tuple(map(F,r[k])) for k in ("U","Z","A","B","P","GA","ell","ellP")]
 assert Z[0]>0 and A[0]>0
 zprime=scale(sub(P,scale(A,nu)),2);zlog=div(zprime,Z)
 m=div(A,Z);b=div(B,A);p=div(P,Z)
 Q3=div((A[0]**3,A[1]**3),(Z[0]**5,Z[1]**5));Q= rootiv(Q3,3)
 D=scale(sub(sub(div(GA,A),scale(p,3)),scale(sub(b,scale(m,3)),nu)),2)
 # direct logarithmic derivative, common numerator and exact D bridge
 qlog=scale(sub(sub(div(GA,A),scale(p,F(5,3))),scale(sub(b,scale(m,F(5,3))),nu)),2)
 N=scale(sub(sub(scale(mul(Z,GA),3),scale(mul(A,P),5)),scale(sub(scale(mul(Z,B),3),scale((A[0]**2,A[1]**2),5)),nu)),2)
 qlog=inter(qlog,div(N,scale(mul(A,Z),3)))
 qlog=inter(qlog,add(D,scale(zlog,F(4,3))))
 # r=1−GA/(ellP); r* threshold. Only define when strict denominators.
 rr=rrstar=gap=None
 if P[0]>0 and ell[0]>0 and ellP[0]>0 and p[0]>0:
  rr=sub((F(1),F(1)),div(GA,ellP))
  rrstar=sub((F(1),F(1)),mul(div(m,ell),add((F(5,3),F(5,3)),div(scale(sub(b,scale(m,F(5,3))),nu),p))))
  gap=inter(sub(rrstar,rr),div(qlog,scale(div(ellP,A),2)))
 # continuous record status, not K gate. Positive Z' all previous and present
 # ⇒ M(t)=Z(t) on entire slab; otherwise compare to prior M bounds.
 oldMlo,oldMhi=Mlo,Mhi
 if zprime[0]>0 and (mono_prefix or Z[0]>=oldMhi):record="all"
 elif Z[1]<oldMlo:record="none"
 else:record="undecided"
 mono_prefix=mono_prefix and zprime[0]>0
 Mlo=max(Mlo,Z[0]);Mhi=max(Mhi,Z[1]);assert Mlo<=Mhi
 if record=="all":Miv=inter((Mlo,Mhi),Z)
 else:Miv=(Mlo,Mhi)
 rec_rate=rootiv(div((A[0]**3,A[1]**3),Z),4) # Q^(3/4) Z
 if record=="none":rec_rate=(F(0),F(0))
 elif record=="undecided":rec_rate=(F(0),rec_rate[1])
 h=t1-t0;Qtotal=add(Qtotal,scale(qlog,h));record_total=add(record_total,scale(rec_rate,h))
 positive=add(positive,scale(tuple(max(F(0),v) for v in qlog),h));negative=add(negative,scale((max(F(0),-qlog[1]),max(F(0),-qlog[0])),h))
 clock_start=clock;clock=add(clock,scale(Z,h));W=div(qlog,Z)
 c=div(Z,U);delta=sub(m,c);delta=(max(F(0),delta[0]),delta[1]);assert delta[1]>=0
 j=add(sub(b,m),div((delta[0]**2,delta[1]**2),m));j=inter(j,add(sub(b,scale(c,2)),div((c[0]**2,c[1]**2),m)))
 j=(max(F(0),j[0]),j[1]);assert j[1]>=0
 # Keep JE on lhs, never debit again. Algebraically B/A cancels from WJ source.
 WJ_t=add(qlog,scale(sub(j,c),2*nu))
 WJ_t=inter(WJ_t,scale(add(sub(div(GA,A),scale(p,F(5,3))),scale(add(sub(scale(m,F(5,3)),scale(c,3)),div((c[0]**2,c[1]**2),m)),nu)),2))
 if i in triadmap:
  tr=triadmap[i];assert tr["dependency"]==ch["row_hash"]
  WJ_t=inter(WJ_t,scale(add(tuple(map(F,tr["transfer_N5_over3AZ"])),scale(add(sub(scale(m,F(5,3)),scale(c,3)),div((c[0]**2,c[1]**2),m)),nu)),2))
 WJ=div(WJ_t,Z);JE_t=scale(j,2*nu);logUQ_t=sub(qlog,scale(c,2*nu));logUQ_t=inter(logUQ_t,sub(WJ_t,JE_t))
 WJtotal=add(WJtotal,scale(WJ_t,h));WJpos=add(WJpos,scale(tuple(max(F(0),v) for v in WJ_t),h));WJneg=add(WJneg,scale((max(F(0),-WJ_t[1]),max(F(0),-WJ_t[0])),h));JEtotal=add(JEtotal,scale(JE_t,h));logUQtotal=add(logUQtotal,scale(logUQ_t,h))
 # Constant-free Bessel source coefficients on actual growing record only.
 bessel=None
 if record=="all" and zprime[0]>0:
  Krec=div(mul(U,A),(Z[0]**2,Z[1]**2))
  delta_b=inter(sub((F(1),F(1)),div(c,m)),sub((F(1),F(1)),div((F(1),F(1)),Krec)))
  assert delta_b[0]>0 and Krec[0]>1
  Kminus=sub(Krec,(F(1),F(1)))
  Ggeom=inter(div(mul(mul(m,(delta_b[0]**2,delta_b[1]**2)),(Krec[0]**2,Krec[1]**2)),(U[0]**2,U[1]**2)),div(mul(mul(Z,Krec),(Kminus[0]**2,Kminus[1]**2)),(U[0]**3,U[1]**3)))
  Bd0=rootiv(mul(mul((Z[0]**2,Z[1]**2),(m[0]**3,m[1]**3)),(delta_b[0]**2,delta_b[1]**2)),4)
  gquarter=rootiv(Ggeom,4);Bd0=inter(Bd0,mul(Z,gquarter))
  CB_eta=div(p,Bd0);CB_eta_nu=div(scale(m,nu),Bd0)
  hs=div(sub(P,scale(A,nu)),(Z[0]**2,Z[1]**2))
  CB_eps=inter(div(sub(p,scale(m,nu)),Bd0),div(hs,gquarter))
  CB_eps=inter(CB_eps,sub(CB_eta,CB_eta_nu));hs=inter(hs,mul(gquarter,CB_eps))
  ratio=inter(div(CB_eps,hs),div((F(1),F(1)),gquarter)) if hs[0]>0 else None
  mu=zlog
  fast0=sub(mu,scale(c,2*nu));fast_equiv=scale(sub(CB_eps,div(CB_eta_nu,Krec)),2)
  # sigma=0 is hardest; positivity implies adaptive sigma≥0 threshold.
  fast0=inter(fast0,mul(Bd0,fast_equiv))
  bessel=dict(Krec=Krec,delta=delta_b,Ggeom=Ggeom,Bd_over_CB=Bd0,CB_eta=CB_eta,CB_eta_nu=CB_eta_nu,CB_epsilon=CB_eps,h=hs,CB_epsilon_over_h=ratio,mu=mu,fast0_margin=fast0,fast0_sign=sign(fast0))
 rows.append(dict(index=i,start=t0,end=t1,segment=r["segment"],dependency=ch["row_hash"],Q3=Q3,Q=Q,logQprime=qlog,logQsign=sign(qlog),Zprime=zprime,Zprime_sign=sign(zprime),record=record,M=Miv,D=D,r=rr,rstar=rrstar,rstar_minus_r=gap,gap_sign=sign(gap) if gap is not None else "undefined",prefix_integral_logQ=Qtotal,prefix_record_cost=record_total,energy_clock_start=clock_start,energy_clock_end=clock,W=W,Wsign=sign(W),W_s_status='not_certified',WJ=WJ,WJ_sign=sign(WJ),j=j,JE_t=JE_t,logUQ_t=logUQ_t,prefix_WJ_ds=WJtotal,prefix_JE_cost=JEtotal,prefix_logUQ=logUQtotal,bessel=bessel))
 if i<2270:assert enc({k:v for k,v in rows[-1].items() if k in oldq['rows'][i]})==enc(oldq['rows'][i])
Ue,Ze,Ae,_=bar["moment_intervals"];clock_direct=clock;clock=inter(clock,((U0-Ue[1])/(2*nu),(U0-Ue[0])/(2*nu)));Q3end=inter(div((Ae[0]**3,Ae[1]**3),(Ze[0]**5,Ze[1]**5)),rows[-1]["Q3"])
ratio=(Q3end[0]/Q30,Q3end[1]/Q30)
def logiv(x):
 assert x>0
 z=(x-1)/(x+1);q=abs(z);term=z;v=F(0)
 for n in range(128):
  v+=2*term/(2*n+1);term*=z*z
 rem=2*q**257/(257*(1-q*q))
 return dn(v-rem),up(v+rem)
Qlog=scale((logiv(ratio[0])[0],logiv(ratio[1])[1]),F(1,3))
integral=inter(Qtotal,Qlog)
logU=(logiv(Ue[0]/U0)[0],logiv(Ue[1]/U0)[1]);logUQtotal=inter(logUQtotal,add(logU,integral));WJtotal=inter(WJtotal,add(logUQtotal,JEtotal))
brows=[r['bessel'] for r in rows if r['bessel'] is not None]
bsummary=dict(count=len(brows),fast0_counts={z:sum(r['fast0_sign']==z for r in brows) for z in ('positive','negative','zero','undecided')},ranges={k:[min(r[k][0] for r in brows),max(r[k][1] for r in brows)] for k in ('Krec','delta','Ggeom','Bd_over_CB','CB_eta','CB_eta_nu','CB_epsilon','h','CB_epsilon_over_h','mu','fast0_margin') if all(r[k] is not None for r in brows)})
result=dict(bessel=bsummary,scope="same periodic exact P4 path; finite horizon record integral only, no global R3 conclusion",rows=rows,initial_moments=initial_exact_moments,Q30=Q30,Q0=rootiv((Q30,Q30),3),Q3end=Q3end,Qend=rootiv(Q3end,3),log_ratio=Qlog,integral_logQ_direct=Qtotal,integral_logQ=integral,positive_variation=positive,negative_magnitude=negative,record_cost=record_total,signs={k:{z:sum(r[k]==z for r in rows) for z in ("positive","negative","zero","undecided","undefined")} for k in ("logQsign","Zprime_sign","gap_sign","Wsign","WJ_sign")},record_counts={z:sum(r["record"]==z for r in rows) for z in ("all","none","undecided")},energy_clock_final=clock,energy_clock_direct=clock_direct,range_WJ=[min(x['WJ'][0] for x in rows),max(x['WJ'][1] for x in rows)],integral_WJ_ds=WJtotal,WJ_positive_variation=WJpos,WJ_negative_magnitude=WJneg,integral_JE_cost=JEtotal,integral_logUQ=logUQtotal,WJ_s_status='not_certified; GAprime and Pprime absent; Bprime cancels',range_W=[min(x['W'][0] for x in rows),max(x['W'][1] for x in rows)],integral_W_ds=integral,W_s_status='not_certified; higher signed derivatives absent',range_Q=[min(x["Q"][0] for x in rows),max(x["Q"][1] for x in rows)],range_logQprime=[min(x["logQprime"][0] for x in rows),max(x["logQprime"][1] for x in rows)],range_rstar_minus_r=[min(x["rstar_minus_r"][0] for x in rows if x["rstar_minus_r"] is not None),max(x["rstar_minus_r"][1] for x in rows if x["rstar_minus_r"] is not None)],chain_terminal=chain["terminal_hash"],checkpoint_payload=payload)
Path("p4_Q_A_over_Z5third_2273.json").write_text(json.dumps(enc(result),indent=2))
print("Q_A_Z73_SUMMARY",json.dumps(enc({k:v for k,v in result.items() if k!="rows"})),flush=True)
