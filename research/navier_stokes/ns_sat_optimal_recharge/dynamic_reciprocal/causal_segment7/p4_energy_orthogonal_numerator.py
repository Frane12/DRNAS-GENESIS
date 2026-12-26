"""Shared positive pair F coefficient and energy-orthogonal P bound, intersect exact anchor numerator intervals."""
from fractions import Fraction as F
import json,sys,math
from pathlib import Path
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
def root(x):
 assert x>=0
 y=math.isqrt(x.numerator*S*S//x.denominator);lo=F(y,S);hi=lo if lo*lo==x else F(y+1,S);return lo,hi
def mul(a,b):
 z=[x*y for x in a for y in b];return dn(min(z)),up(max(z))
def div(a,b):assert b[0]>0;return mul(a,(1/b[1],1/b[0]))
def add(a,b):return dn(a[0]+b[0]),up(a[1]+b[1])
def sub(a,b):return add(a,(-b[1],-b[0]))
def inter(a,b):
 c=(max(a[0],b[0]),min(a[1],b[1]));assert c[0]<=c[1],(a,b);return c
def load(name,path):return dec(json.loads(next(Path(path).rglob(name)).read_text()))
gate=load("p4_tight_record_gate.json","gate");gr=load("p4_gram_delta_K_audit.json","gate");rat=load("p4_orthogonal_ratio_sharpen.json","ratio");com=load("p4_common_gram_numerator.json","common")
assert len(gate["slabs"])==len(gr["slabs"])==len(rat["slabs"])==len(com["slabs"])==1884
totals={str(k):{"lo":F(0),"hi":F(0),"weighted_lo":F(0),"weighted_hi":F(0),"prior_weighted_lo":F(0),"prior_weighted_hi":F(0)} for k in (F(1,2),F(1))}
rows=[]
for q,r,rt,c in zip(gate["slabs"],gr["slabs"],rat["slabs"],com["slabs"]):
 assert (q["start"],q["end"])==(r["start"],r["end"])==(rt["start"],rt["end"])==(c["start"],c["end"])
 Ulo,Uhi=2*q["Elo"],2*q["Ehi"];Zl,Zh=q["Zlo"],q["Zhi"];Blo,Bhi=q["Blo"],q["Bhi"];Ml,Mh=q["Mlo"],q["Mhi"];Xl,Xh=Ml/gate["Z0"],Mh/gate["Z0"];dt=q["end"]-q["start"]
 row=dict(start=q["start"],end=q["end"],segment=q["segment"],gates={})
 for k in (F(1,2),F(1)):
  key=str(k);kr=rt["gates"][key];cc=c["gates"][key];omega=kr["Omega"];prior=tuple(cc["J_over_A"])
  if omega=="inactive":row["gates"][key]=dict(Omega=omega,J_over_A=(0,0));continue
  Al=max(r["A"][0],(Zl**2+kr["Gram_conditional"])/Uhi,k*Ml**2/Uhi);Ah=r["A"][1]
  Glo=max(kr["Gram_conditional"],Ulo*Al-Zh**2);Ghi=Uhi*Ah-Zl**2
  Flo=max(F(0),Ulo*Blo-Zh*Ah,Glo*Al/Zh);Fhi=Uhi*Bhi-Zl*Al
  assert Glo>0 and Glo<=Ghi and 0<=Flo<=Fhi
  # F=positive pair sum w_i w_j (lambda_i-lambda_j)^2(lambda_i+lambda_j).
  # Use direct interval endpoint only in addition to shared exact Gram ratio.
  ell=(max(cc["ell"][0],Flo/Ghi),min(cc["ell"][1],Fhi/Glo));assert ell[0]<=ell[1]
  # E orthogonality <N,u>=0 and q_E norm²=G/U gives |P|<=||N||sqrt(G/U).
  Ncap=q["Uinf"]*root(Zh)[1]
  # Exact monotonicity on admissible bracket, evaluated on correlated variables.
  shared=(Uhi**2*Bhi/(Zl**2+Glo)-Zl)/root(Glo*Uhi)[0]
  assert shared>=0
  direct=Fhi/(Al*root(Glo*Ulo)[0])
  orthP=up(Ncap*min(shared,direct))
  GAoverA=min(max(abs(x) for x in q["GA"])/Al,3*q["Ginf"])
  orthcap=up(GAoverA+orthP)
  J=inter(prior,(-orthcap,orthcap));Q=inter(tuple(cc["Gram_numerator"]),mul(mul((Glo,Ghi),(Al,Ah)),J))
  best=None
  for a in c["anchors"]:
   base=sub((a["GA"],a["GA"]),mul(ell,(a["P"],a["P"])))
   error=up(a["EGA"]+ell[1]*a["EP"]);B=add(base,(-error,error))
   candidateJ=div(B,(Al,Ah));candidateQ=mul((Glo,Ghi),B)
   old=J;J=inter(J,candidateJ);Q=inter(Q,candidateQ)
   if J!=old:best=a["anchor"]
  Q=inter(Q,mul(mul((Glo,Ghi),(Al,Ah)),J))
  row["gates"][key]=dict(Omega=omega,prior_J_over_A=prior,J_over_A=J,Gram_numerator=Q,Gram=[Glo,Ghi],F=[Flo,Fhi],ell=ell,Ncap=Ncap,orthogonal_P_cap=orthP,energy_orthogonal_J_cap=orthcap,last_improving_anchor=best,sign="positive" if J[0]>0 else "negative" if J[1]<0 else "undecided")
  lo,hi=J;plo,phi=prior
  if omega!="active":lo=min(lo,F(0));hi=max(hi,F(0));plo=min(plo,F(0));phi=max(phi,F(0))
  wt=div((lo,hi),(Xl,Xh));pwt=div((plo,phi),(Xl,Xh));T=totals[key]
  T["lo"]+=dt*lo;T["hi"]+=dt*hi;T["weighted_lo"]+=dt*wt[0];T["weighted_hi"]+=dt*wt[1];T["prior_weighted_lo"]+=dt*pwt[0];T["prior_weighted_hi"]+=dt*pwt[1]
 rows.append(row)
out=dict(scope="Exact energy orthogonality and positive pair coefficient, actual periodic 1884 slabs; no R3 claim",totals=totals,slabs=rows,improved={str(k):sum(r["gates"][str(k)].get("prior_J_over_A")!=r["gates"][str(k)]["J_over_A"] for r in rows) for k in (F(1,2),F(1))},signs={str(k):{sg:sum(r["gates"][str(k)].get("sign")==sg for r in rows) for sg in ("negative","positive","undecided")} for k in (F(1,2),F(1))},first=[dict(start=r["start"],end=r["end"],gates=r["gates"]) for r in rows[:3]])
Path("p4_energy_orthogonal_numerator.json").write_text(json.dumps(enc(out),indent=2));print("P4_ENERGY_ORTHOGONAL_NUMERATOR_SUMMARY",json.dumps(enc({k:v for k,v in out.items() if k!="slabs"})),flush=True)
