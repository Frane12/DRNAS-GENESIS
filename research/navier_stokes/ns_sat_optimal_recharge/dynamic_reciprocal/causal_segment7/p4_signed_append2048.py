"""Append only certified new164 stored-center rows to exact original1884 reducer.
No old PDE/center reconstruction, no interpolation. Both nested K thresholds
separate. Continuous prefix record M from pointwise-in-time moment enclosures.
"""
import json,sys,hashlib,copy
from fractions import Fraction as F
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
def qiv(a):return tuple(F(x) for x in a)
def status(a):return "positive" if a[0]>0 else "negative" if a[1]<0 else "zero" if tuple(a)==(0,0) else "undecided"
def read(path,name):return json.loads(next(Path(path).rglob(name)).read_text())
old=read("old","p4_signed_chunk_reducer.json")
chain=read("chain","p4_interval_chain_2048.json")
new=read("new","p4_new164_stored_signed_compact.json")
g0=dec(read("gate","p4_tight_record_gate.json"));Z0=g0["Z0"];E0=g0["E0"]
assert len(old["slabs"])==1884 and len(chain["rows"])==2048 and len(new["intervals"])==164 and len(new["proofs"])==12
assert new["checkpoint_payload"]==chain["checkpoint_payload"] and new["chain_terminal"]==chain["terminal_hash"]
assert chain["rows"][1883]["row_hash"]==new["prior1884_chain_hash"]=="335d8d93d005acde8863f670a0375b25b3221eac982330847710a2bcabce36cd"
assert chain["rows"][1883]["end"]=="471/2500"
for i,r in enumerate(old["slabs"]):
 ch=chain["rows"][i]
 assert r["dependency"]==ch["row_hash"] and r["start"]["exact"]==ch["start"] and r["end"]["exact"]==ch["end"]
 assert r["certified_center"] and r["actual_Gamma_sign"]=="positive"
 assert all(r["gates"][k]["Omega"]=="active" for k in ("1/2","1"))
assert old["actual_Gamma_signs"]=={"positive":1884,"negative":0,"undecided":0}
prefix=dec(old["totals"]);metrics=tuple(prefix["1"]);nu=F(1,1000)
def newtot():return {m:{"signed":[F(0),F(0)],"positive":[F(0),F(0)],"negative_magnitude":[F(0),F(0)]} for m in metrics}
totals={k:newtot() for k in ("1/2","1")}
def addmetric(T,metric,a,omega,h):
 if omega=="inactive":a=(F(0),F(0))
 lo,hi=a;pos=(max(F(0),lo),max(F(0),hi));neg=(max(F(0),-hi),max(F(0),-lo))
 if omega=="undecided":lo,hi=min(F(0),lo),max(F(0),hi);pos=(F(0),pos[1]);neg=(F(0),neg[1])
 for k,v in (("signed",(lo,hi)),("positive",pos),("negative_magnitude",neg)):
  T[metric][k]=list(add(T[metric][k],mul(v,(h,h))))
def finish(T):
 for k,m in T.items():
  for metric,x in m.items():
   x["signed_from_variations"]=list(sub(x["positive"],x["negative_magnitude"]))
   x["signed_tight"]=list(inter(x["signed"],x["signed_from_variations"]))
  for suff in ("","_over_X"):
   x=m["S_over_A"+suff];x["signed_component_difference"]=list(sub(m["GA_over_A"+suff]["signed"],m["ellP_over_A"+suff]["signed"]))
   x["signed_tight"]=list(inter(x["signed_tight"],x["signed_component_difference"]))
proofs={r["segment"]:r for r in new["proofs"]};rows=[]
Mlo,Mhi=dec(old["M"]);M_initial=[Mlo,Mhi]
for ix,r in enumerate(new["intervals"],1884):
 ch=chain["rows"][ix];pr=proofs[r["segment"]]
 assert r["index"]==ix and r["dependency"]==ch["row_hash"] and r["segment"]==ch["segment"]
 assert r["start"]==ch["start"] and r["end"]==ch["end"] and r["center_hash"]==pr["center_hash"]
 assert chain["segment_proofs"][r["segment"]]["center_input"]==r["center_hash"]
 assert chain["segment_proofs"][r["segment"]]["center_output"]==pr["recentered_hash"]
 assert chain["segment_proofs"][r["segment"]]["residual_hashes"]==pr["residual_hashes"]
 a,b=F(r["start"]),F(r["end"]);assert a==F(ix,10000) and b==F(ix+1,10000);h=b-a
 U,Z,A,B=map(qiv,r["true_moments"]);P=qiv(r["true_P"]);GA=qiv(r["true_GA"]);Gamma=qiv(r["true_Gamma"])
 G=inter(qiv(r["true_G"]),sub(mul(U,A),mul(Z,Z)));assert G[0]>0
 Fpair=inter(qiv(r["true_F"]),sub(mul(U,B),mul(Z,A)))
 m=inter(qiv(r["m"]),div(A,Z));c=inter(qiv(r["c"]),div(Z,U));Delta=inter(qiv(r["Delta"]),div(G,mul(U,Z)))
 V=inter(qiv(r["V"]),sub(div(B,A),m));V=inter(V,(F(0),V[1]))
 ell=inter(qiv(r["ell"]),div(Fpair,G));ellP=inter(qiv(r["ellP"]),mul(ell,P))
 J=inter(qiv(r["S_o_over_A"]),div(Gamma,mul((F(2),F(2)),mul(G,A))))
 GA_A=div(GA,A);ellP_A=div(ellP,A);J=inter(J,sub(GA_A,ellP_A))
 assert all(status(x)=="positive" for x in (Gamma,P,GA,ellP,J)) and all(r["signs"][k]=="positive" for k in ("Gamma","P","GA","ellP"))
 # Mlo valid at every t in slab since Z(t)>=Zlo; Mhi bounds all prior times.
 Mlo=max(Mlo,Z[0]);Mhi=max(Mhi,Z[1]);assert Mlo<=Mhi
 X=(Mlo/Z0,Mhi/Z0)
 K=(max(U[0]*A[0],Z[0]**2+G[0])/Mhi**2,U[1]*A[1]/Mlo**2)
 QJ=(2*E0**2*A[0]/(Mhi*(U[1]/2)*Z0),2*E0**2*A[1]/(Mlo*(U[0]/2)*Z0))
 W=div(J,X);B_A=div(B,A)
 costplus=mul(add(B_A,c),(nu,nu))
 costminus=inter(mul(sub(B_A,c),(nu,nu)),mul(add(V,Delta),(nu,nu)))
 JE=add(V,div((Delta[0]**2,Delta[1]**2),m));nuJE=mul(JE,(nu,nu));slack=mul(div(mul(c,Delta),m),(nu,nu))
 phys=dict(GA_over_A=GA_A,ellP_over_A=ellP_A,S_over_A=J,nu_B_over_A_plus_c=costplus,nu_B_over_A_minus_c=costminus,JE_over_A=JE,nu_JE_over_A=nuJE,nu_slack=slack)
 row=dict(index=ix,segment=r["segment"],start=a,end=b,dependency=r["dependency"],center_hash=r["center_hash"],U=U,Z=Z,A=A,B=B,G=G,V=V,Fpair=Fpair,P=P,GA=GA,ell=ell,ellP=ellP,Gamma=Gamma,M=[Mlo,Mhi],X=X,K=K,QJ=QJ,signs={k:status(v) for k,v in dict(G=G,V=V,P=P,ellP=ellP,GA=GA,Gamma=Gamma).items()},gates={})
 for key in ("1/2","1"):
  k=F(key);omega="active" if K[0]>k else ("inactive" if K[1]<=k else "undecided")
  row["gates"][key]=dict(Omega=omega,J_over_A=J,J_over_AX=W,Gamma=Gamma,physical=phys)
  for m,v in [("Gamma",Gamma),("J_over_A",J),("J_over_AX",W)]+list(phys.items())+[(m+"_over_X",div(x,X)) for m,x in phys.items()]:
   addmetric(totals[key],m,v,omega,h)
 assert not(row["gates"]["1"]["Omega"]=="active" and row["gates"]["1/2"]["Omega"]!="active")
 rows.append(row)
assert len(rows)==164;finish(totals)
combined={k:newtot() for k in totals}
for k,T in combined.items():
 for m,x in T.items():
  for q in ("signed","positive","negative_magnitude"):x[q]=list(add(prefix[k][m][q],totals[k][m][q]))
finish(combined)
# Preserve prior already-certified tight signed range via independent addition.
for k,T in combined.items():
 for m,x in T.items():
  x["signed_tight"]=list(inter(x["signed_tight"],add(prefix[k][m]["signed_tight"],totals[k][m]["signed_tight"])))
gates={k:{s:sum(r["gates"][k]["Omega"]==s for r in rows) for s in ("active","inactive","undecided")} for k in totals}
allgates={k:dict(v,active=v["active"]+1884) for k,v in gates.items()}
signs={k:{s:old["source_signs"][k].get(s,0)+sum(r["signs"][k]==s for r in rows) for s in ("positive","negative","zero","undecided")} for k in ("G","V","P","ellP","GA")}
out=dict(scope="Exact appended stored-center signed periodic source; both K gates alternative owners, no new physical reserve, no R3 claim",old_prefix_sha="020e9249c96ffc8bb143e815bc75b6493f42130cab16290106ce2c9ef6e1ad18",new_proof_sha="8e7502345f3c76265965548ed3c33c96013a8f4f6c5874def3a17ea0910ec056",chain_sha="27e4c5427bc2df25f65aed010f79f302f7124a9bcdb962ae296501bf3a936c7a",verified_prefix_rows=1884,prior1884_chain_hash=new["prior1884_chain_hash"],chain_terminal=chain["terminal_hash"],checkpoint_payload=new["checkpoint_payload"],M_initial=M_initial,M_final=[Mlo,Mhi],new_K_range=[min(r["K"][0] for r in rows),max(r["K"][1] for r in rows)],new_gates=gates,combined_gates=allgates,all_Gamma_signs=dict(positive=2048,negative=0,undecided=0),all_source_signs=signs,old_prefix_totals=prefix,appended_totals=totals,combined_totals=combined,appended_rows=rows)
Path("p4_signed_append2048.json").write_text(json.dumps(enc(out),indent=2))
print("P4_SIGNED_APPEND2048_SUMMARY",json.dumps(enc({k:v for k,v in out.items() if k not in ("appended_rows","old_prefix_totals")})),flush=True)
