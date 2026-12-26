"""Reusable artifact-only reducer for actual exact P4 signed center chunks.
Validate exact chain row hash for each supplied certificate interval. No PDE rerun,
no missing slab interpolation, thresholds .5 and1 are alternatives not additive.
"""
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
def mul(a,b):
 z=[x*y for x in a for y in b];return dn(min(z)),up(max(z))
def div(a,b):assert b[0]>0;return mul(a,(1/b[1],1/b[0]))
def add(a,b):return dn(a[0]+b[0]),up(a[1]+b[1])
def sub(a,b):return add(a,(-b[1],-b[0]))
def inter(a,b):
 c=(max(a[0],b[0]),min(a[1],b[1]));assert c[0]<=c[1],(a,b);return c
def load(name,path):return dec(json.loads(next(Path(path).rglob(name)).read_text()))
def status(a):return "positive" if a[0]>0 else "negative" if a[1]<0 else "zero" if a==[0,0] or a==(0,0) else "undecided"
gate=load("p4_tight_record_gate.json","gate");gr=load("p4_gram_delta_K_audit.json","gate");vp=load("p4_signed_VP_common_source.json","vp");chain=load("p4_interval_chain_1884.json","chain")
N=len(chain["rows"]);assert len(gate["slabs"])==len(gr["slabs"])==len(vp["slabs"])==N
# Multiple external proof chunks may overlap. Intersect only exact same time and
# original dependency hash; no use of claimed aggregate sign without each row.
certs={};chunk_sources=[]
chain_by={(F(x["start"]),F(x["end"])):x for x in chain["rows"]}
for p in sorted(Path("certs").rglob("*.json")):
 z=dec(json.loads(p.read_text()))
 if "intervals" not in z:continue
 n=0
 for r in z["intervals"]:
  t=(F(r["start"]),F(r["end"]))
  if t not in chain_by:continue # future interval outside this current prefix
  assert r["dependency"]==chain_by[t]["row_hash"],("dependency mismatch",str(p),t)
  actual=[(F(x[0])-F(d),F(x[1])+F(d)) for x,d in zip(r["center_moments"],r["delta_moments"])]
  P=(F(r["center_P"][0])-F(r["delta_P"]),F(r["center_P"][1])+F(r["delta_P"]))
  GA=(F(r["center_GA"][0])-F(r["delta_GA"]),F(r["center_GA"][1])+F(r["delta_GA"]))
  Gamma=tuple(F(x) for x in r["true_Gamma"])
  optional={k:tuple(F(x) for x in r[k]) for k in ("true_G","true_F","V","ell","ellP","S_o_over_A") if r.get(k) is not None}
  if r.get("true_moments") is not None:actual=[inter(a,tuple(F(x) for x in b)) for a,b in zip(actual,r["true_moments"])]
  if t in certs:
   cc=certs[t];actual=[inter(a,b) for a,b in zip(actual,cc["moments"])];P=inter(P,cc["P"]);GA=inter(GA,cc["GA"]);Gamma=inter(Gamma,cc["Gamma"])
   for k,x in cc.get("optional",{}).items():optional[k]=inter(optional[k],x) if k in optional else x
  certs[t]=dict(moments=actual,P=P,GA=GA,Gamma=Gamma,dependency=r["dependency"],optional=optional);n+=1
 chunk_sources.append(dict(path=str(p),accepted_matching_rows=n,checkpoint_payload=z.get("checkpoint_payload")))
assert len(certs)==N and set(certs)==set(chain_by)
assert sum(c['accepted_matching_rows'] for c in chunk_sources)==N # disjoint exact certificate coverage, no overlap/double owner
physical_metrics=("GA_over_A","ellP_over_A","S_over_A","nu_B_over_A_plus_c","nu_B_over_A_minus_c","JE_over_A","nu_JE_over_A","nu_slack")
metrics=("Gamma","J_over_A","J_over_AX")+physical_metrics+tuple(x+"_over_X" for x in physical_metrics)
def sqroot(x):
 assert x>=0
 y=math.isqrt(x.numerator*S*S//x.denominator);lo=F(y,S);hi=lo if lo*lo==x else F(y+1,S);return lo,hi
def width(a):return a[1]-a[0]
def hullmask(a,omega):return (F(0),F(0)) if omega=="inactive" else (min(F(0),a[0]),max(F(0),a[1])) if omega=="undecided" else a
def exdiv(a,b):
 assert b[0]>0
 v=[x/y for x in a for y in b];return min(v),max(v)
def new_tot():return {m:{"signed":[F(0),F(0)],"positive":[F(0),F(0)],"negative_magnitude":[F(0),F(0)]} for m in metrics}
totals={str(k):new_tot() for k in (F(1,2),F(1))};prefix_totals={str(k):new_tot() for k in (F(1,2),F(1))}
def addmetric(T,metric,a,omega,h):
 if omega=="inactive":a=(F(0),F(0))
 lo,hi=a;pos=(max(F(0),lo),max(F(0),hi));neg=(max(F(0),-hi),max(F(0),-lo))
 if omega=="undecided":lo,hi=min(F(0),lo),max(F(0),hi);pos=(F(0),pos[1]);neg=(F(0),neg[1])
 for k,v in (("signed",(lo,hi)),("positive",pos),("negative_magnitude",neg)):
  T[metric][k]=list(add(T[metric][k],mul(v,(h,h))))
rows=[];Mlo=Mhi=gate["Z0"]
for q,r,v,ch in zip(gate["slabs"],gr["slabs"],vp["slabs"],chain["rows"]):
 t=(q["start"],q["end"]);assert t==(r["start"],r["end"])==(v["start"],v["end"])==(F(ch["start"]),F(ch["end"]));dt=t[1]-t[0]
 U=(2*q["Elo"],2*q["Ehi"]);Z=(q["Zlo"],q["Zhi"]);A=tuple(r["A"]);B=(q["Blo"],q["Bhi"])
 P=tuple(v["P"]);GA=tuple(v["GA"]);C=certs.get(t);Gamma=None
 if C:
  U,Z,A,B=[inter(x,y) for x,y in zip((U,Z,A,B),C["moments"])]
  P=inter(P,C["P"]);GA=inter(GA,C["GA"]);Gamma=C["Gamma"]
 # Recompute rigorous continuous historical M from every true slab enclosure;
 # old independent bound only intersected, never replaced by sampled maxima.
 Mlo=max(Mlo,Z[0],q["Mlo"]);Mhi=min(max(Mhi,Z[1]),q["Mhi"]);assert Mlo<=Mhi
 X=(Mlo/gate["Z0"],Mhi/gate["Z0"])
 Glo=max(r["Gram_lower"],U[0]*A[0]-Z[1]**2);Ghi=U[1]*A[1]-Z[0]**2
 G=(Glo,Ghi);assert Glo>0
 if C and "true_G" in C["optional"]:G=inter(G,C["optional"]["true_G"]);Glo,Ghi=G
 # Weighted spectral pair variance for V: ZB−A² = positive pair sum
 # w_i w_j lambda_i lambda_j (lambda_i-lambda_j)^2.
 mass={int(k):x for k,x in r["mass"].items()}
 RV=sum(mass[l]*mass[m]*l*m*(l-m)**2 for l,m in ((1,2),(1,3),(2,3)))
 Vl=max(F(0),RV/(A[1]*Z[1]),B[0]/A[1]-A[1]/Z[0]);Vh=B[1]/A[0]-A[0]/Z[1]
 V=(Vl,Vh);assert 0<Vl<=Vh
 if C and "V" in C["optional"]:V=inter(V,C["optional"]["V"])
 Fpair=(max(F(0),U[0]*B[0]-Z[1]*A[1],Glo*A[0]/Z[1]),U[1]*B[1]-Z[0]*A[0])
 if C and "true_F" in C["optional"]:Fpair=inter(Fpair,C["optional"]["true_F"])
 ell=div(Fpair,G)
 if C and "ell" in C["optional"]:ell=inter(ell,C["optional"]["ell"])
 ellP=mul(ell,P)
 if C and "ellP" in C["optional"]:ellP=inter(ellP,C["optional"]["ellP"])
 # K exact positive owner gate; use same actual moments and M bracket.
 K=(max(U[0]*A[0],Z[0]**2+Glo)/Mhi**2,U[1]*A[1]/Mlo**2)
 QJ=(2*gate["E0"]**2*A[0]/(Mhi*(U[1]/2)*gate["Z0"]),2*gate["E0"]**2*A[1]/(Mlo*(U[0]/2)*gate["Z0"]))
 OmegaJ="active" if QJ[0]>F(1,2) else ("inactive" if QJ[1]<=F(1,2) else "undecided")
 c=div(Z,U);m=div(A,Z);Delta=div(G,mul(U,Z));nu=F(1,1000)
 # Distinct physical costs, not additive reserve debits.
 BoverA=div(B,A)
 costplus=mul(add(BoverA,c),(nu,nu))
 costminus=inter(mul(sub(BoverA,c),(nu,nu)),mul(add(V,Delta),(nu,nu)))
 JE=add(V,div((Delta[0]**2,Delta[1]**2),m));nuJE=mul(JE,(nu,nu));slack=mul(div(mul(c,Delta),m),(nu,nu))
 GA_A=inter(div(GA,A),(-3*q["Ginf"],3*q["Ginf"]))
 Ncap=q["Uinf"]*sqroot(Z[1])[1]
 paircap=Ncap*min(Fpair[1]/(A[0]*sqroot(G[0]*U[0])[0]),(U[1]**2*B[1]/(Z[0]**2+G[0])-Z[0])/sqroot(G[0]*U[1])[0])
 assert paircap>=0
 ellP_A=inter(div(ellP,A),(-up(paircap),up(paircap)))
 physical0=dict(GA_over_A=GA_A,ellP_over_A=ellP_A,nu_B_over_A_plus_c=costplus,nu_B_over_A_minus_c=costminus,JE_over_A=JE,nu_JE_over_A=nuJE,nu_slack=slack)
 row=dict(start=t[0],end=t[1],segment=q["segment"],dependency=ch["row_hash"],certified_center=C is not None,actual_Gamma=Gamma,actual_Gamma_sign=status(Gamma) if Gamma else "undecided",U=U,Z=Z,A=A,B=B,M=[Mlo,Mhi],G=G,V=V,Fpair=Fpair,P=P,ell=ell,ellP=ellP,GA=GA,K=K,QJ=QJ,OmegaJ=OmegaJ,
 signs=dict(G=status(G),V=status(V),P=status(P),ellP=status(ellP),GA=status(GA)),gates={})
 for k in (F(1,2),F(1)):
  key=str(k);old=v["gates"][key];omega="active" if K[0]>k or old["Omega"]=="active" else ("inactive" if K[1]<=k or old["Omega"]=="inactive" else "undecided")
  if omega=="active":row["OmegaJ"]="active" # exact subset relation, no double owner
  if omega=="inactive":
   J=(F(0),F(0));GammaK=(F(0),F(0))
  else:
   # Prior signed source valid on actual narrower gate, not outside it.
   J=tuple(old["J_over_A"]);GammaK=mul(tuple(old["Gram_numerator"]),(F(2),F(2)))
   if Gamma is not None:
    GammaK=inter(GammaK,Gamma)
    J=inter(J,div(GammaK,mul((F(2),F(2)),mul(G,A))))
    if C and "S_o_over_A" in C["optional"]:J=inter(J,C["optional"]["S_o_over_A"])
   # Joint Q normalizes on same actual G and A; preserve sign.
   J=inter(J,div(GammaK,mul((F(2),F(2)),mul(G,A))))
  if omega!="inactive":
   J=inter(J,sub(GA_A,ellP_A))
  W=div(J,X)
  phys=dict(physical0,S_over_A=J)
  # Exact diagnostic width attribution: allow numerator then G,A,X denominator
  # uncertainty in a fixed order; interval intersections save, not create, width.
  # This is not a physical attribution or a counterfactual solution.
  Q=tuple(x/2 for x in GammaK)
  stages=[exdiv(Q,(G[1]*A[1]*X[1],G[1]*A[1]*X[1])),
          exdiv(Q,(G[0]*A[1]*X[1],G[1]*A[1]*X[1])),
          exdiv(Q,(G[0]*A[0]*X[1],G[1]*A[1]*X[1])),
          exdiv(Q,(G[0]*A[0]*X[0],G[1]*A[1]*X[1]))]
  maskedraw=hullmask(stages[-1],omega);actual=hullmask(W,omega)
  components=dict(numerator=width(stages[0]),G=width(stages[1])-width(stages[0]),A=width(stages[2])-width(stages[1]),X=width(stages[3])-width(stages[2]),mask=width(maskedraw)-width(stages[3]))
  if omega=="inactive":components={k:F(0) for k in components}
  assert all(x>=0 for x in components.values())
  shares={k:up(dt*x) for k,x in components.items()} # outward diagnostic rounding only
  actual_width=dt*width(actual);raw_width=up(dt*width(maskedraw))
  row["gates"][key]=dict(Omega=omega,J_over_A=J,J_over_AX=W,Gamma=GammaK,conditional_sign=status(GammaK),physical=phys,
    width_contributions=shares,actual_width=actual_width,raw_width=raw_width,intersection_saving=raw_width-actual_width,dominant_raw=max(shares,key=shares.get))
  for metric,value in [("Gamma",GammaK),("J_over_A",J),("J_over_AX",W)]+list(phys.items())+[(m+"_over_X",div(x,X)) for m,x in phys.items()]:
   addmetric(totals[key],metric,value,omega,dt)
   if C:addmetric(prefix_totals[key],metric,value,omega,dt)
 assert not(row["gates"]["1"]["Omega"]=="active" and row["gates"]["1/2"]["Omega"]!="active"),"nested K owner mismatch"
 rows.append(row)
# No additive use of threshold alternatives. Signed direct is intersected with
# algebraic positive-minus-negative interval, retaining sharper direct sum.
for TT in (totals,prefix_totals):
 for key,m in TT.items():
  for metric,x in m.items():
   x["signed_from_variations"]=list(sub(x["positive"],x["negative_magnitude"]))
   x["signed_tight"]=list(inter(x["signed"],x["signed_from_variations"]))
# Signed source direct integral intersects component difference on same mask.
for TT in (totals,prefix_totals):
 for key,m in TT.items():
  for suffix in ("","_over_X"):
   x=m["S_over_A"+suffix]
   x["signed_component_difference"]=list(sub(m["GA_over_A"+suffix]["signed"],m["ellP_over_A"+suffix]["signed"]))
   x["signed_tight"]=list(inter(x["signed_tight"],x["signed_component_difference"]))
rankings={}
for key in ("1/2","1"):
 ranked=sorted(rows,key=lambda r:r["gates"][key]["actual_width"],reverse=True)
 total_width=sum(r["gates"][key]["actual_width"] for r in ranked)
 def top(n):
  a=ranked[:n]
  return dict(n=len(a),width=sum(r["gates"][key]["actual_width"] for r in a),fraction=sum(r["gates"][key]["actual_width"] for r in a)/total_width if total_width else 0,
    certified_center=sum(r["certified_center"] for r in a),mask_unknown=sum(r["gates"][key]["Omega"]=="undecided" for r in a))
 raw={x:sum(r["gates"][key]["width_contributions"][x] for r in ranked) for x in ("numerator","G","A","X","mask")}
 rankings[key]=dict(total_width=total_width,top10=top(10),top50=top(50),top100=top(100),raw_components=raw,
    known_center_width=sum(r["gates"][key]["actual_width"] for r in ranked if r["certified_center"]),
    missing_center_width=sum(r["gates"][key]["actual_width"] for r in ranked if not r["certified_center"]),
    unknown_mask_width=sum(r["gates"][key]["actual_width"] for r in ranked if r["gates"][key]["Omega"]=="undecided"),
    rank_top100=[dict(segment=r["segment"],start=r["start"],end=r["end"],certified_center=r["certified_center"],Omega=r["gates"][key]["Omega"],actual_width=r["gates"][key]["actual_width"],raw_components=r["gates"][key]["width_contributions"],intersection_saving=r["gates"][key]["intersection_saving"],dominant_raw=r["gates"][key]["dominant_raw"]) for r in ranked[:100]],
    by_segment={i:sum(r["gates"][key]["actual_width"] for r in ranked if r["segment"]==i) for i in sorted(set(r["segment"] for r in ranked))})
byseg=[]
for i in sorted(set(r["segment"] for r in rows)):
 a=[r for r in rows if r["segment"]==i];byseg.append(dict(segment=i,start=a[0]["start"],end=a[-1]["end"],certified_center=sum(r["certified_center"] for r in a),positive=sum(r["actual_Gamma_sign"]=="positive" for r in a),negative=sum(r["actual_Gamma_sign"]=="negative" for r in a),undecided=sum(r["actual_Gamma_sign"]=="undecided" for r in a),K_half_active=sum(r["gates"]["1/2"]["Omega"]=="active" for r in a),K_one_active=sum(r["gates"]["1"]["Omega"]=="active" for r in a)))
out=dict(scope="Exact actual periodic dependency-chain reducer; no PDE replay or R3 closure. Separate K thresholds are alternative owners.",chunks=chunk_sources,M=[Mlo,Mhi],slabs=rows,segments=byseg,totals=totals,rankings=rankings,certified_center_totals=prefix_totals,actual_Gamma_signs={sg:sum(r["actual_Gamma_sign"]==sg for r in rows) for sg in ("positive","negative","undecided")},source_signs={k:{sg:sum(r["signs"][k]==sg for r in rows) for sg in ("positive","negative","zero","undecided")} for k in ("G","V","P","ellP","GA")},K_active={str(k):sum(r["gates"][str(k)]["Omega"]=="active" for r in rows) for k in (F(1,2),F(1))},K_inactive={str(k):sum(r["gates"][str(k)]["Omega"]=="inactive" for r in rows) for k in (F(1,2),F(1))})
Path("p4_signed_chunk_reducer.json").write_text(json.dumps(enc(out),indent=2));summary={k:v for k,v in out.items() if k!="slabs"};summary["rankings"]={k:{**{j:x for j,x in v.items() if j!="rank_top100"},"rank_top10":v["rank_top100"][:10]} for k,v in rankings.items()};print("P4_SIGNED_CHUNK_REDUCER_SUMMARY",json.dumps(enc(summary)),flush=True)

# Admission: actual accepted gap21 .1635-.1665, 30 verified rows only.

# Admission: actual accepted lane22--26 .1665-.1767, 102 verified rows only.

# Admission: actual partial accepted segments26,27 and29,30; missing28,31 not claimed.

# Final full1884 admission: actual gap28 and31 accepted exact.

# Reuse full disjoint 1884 no-C4/affine refined artifact, itself exact intersection with all nine original chunks.
