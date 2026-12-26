"""Read-only exact rational gate margins and signed interval integration on 1830 certified P4 slabs."""
from fractions import Fraction as F
import json,math,sys
from pathlib import Path
sys.set_int_max_str_digits(0)
S=10**24
nu=F(1,1000);KAP=F(1,2)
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
 y=math.isqrt(x.numerator*S*S//x.denominator)
 l=F(y,S);h=l if l*l==x else F(y+1,S)
 return l,h
def qroot(x):
 a,b=root(x);return root(a)[0],root(b)[1]
def pow34(x):
 a,b=root(x);c,d=qroot(x);return dn(a*c),up(b*d)
def iv(lo,hi):
 assert lo<=hi,(lo,hi)
 return [dn(lo),up(hi)]
def status(m):
 return "pass" if m[0]>=0 else ("fail" if m[1]<0 else "ambiguous")
def gate(m):return "pass" if all(status(x)=="pass" for x in m.values()) else ("fail" if any(status(x)=="fail" for x in m.values()) else "ambiguous")
def sumiv(a,b):return iv(a[0]+b[0],a[1]+b[1])
def scale(a,h):return iv(a[0]*h,a[1]*h)
def masked(a,omega):
 # no hidden sign premise: arbitrary measurable active subset is bounded
 if omega=="excluded":return [F(0),F(0)]
 if omega=="certified":return a
 return [min(F(0),a[0]),max(F(0),a[1])]
p=next(Path("parent").rglob("p4_tight_record_gate.json"));obj=dec(json.loads(p.read_text()))
assert len(obj["slabs"])==1830 and obj["slabs"][0]["start"]==0 and obj["slabs"][-1]["end"]==F(183,1000)
E0=obj["E0"];Z0=obj["Z0"]
rows=[];prev=0;total={"masked_GA_over_AX":[F(0),F(0)],"masked_common_net_over_X":[F(0),F(0)],"masked_D_over_X":[F(0),F(0)],"masked_J_over_AX_on_finite_Delta":[F(0),F(0)],"masked_J_over_A_on_finite_Delta":[F(0),F(0)]}
for q in obj["slabs"]:
 assert q["start"]==prev;prev=q["end"];h=q["end"]-q["start"]
 El,Eh=q["Elo"],q["Ehi"];Zl,Zh=q["Zlo"],q["Zhi"];Al,Ah=q["Alo"],q["Ahi"];Bl,Bh=q["Blo"],q["Bhi"];Ml,Mh=q["Mlo"],q["Mhi"]
 ml,mh=Al/Zh,Ah/Zl;cl,ch=Zl/(2*Eh),Zh/(2*El)
 # gamma and v are evaluated directly via shared original moments, not free independent factors.
 gl=max(F(0),Zl**2/(2*Eh*Ah));gh=min(F(1),Zh**2/(2*El*Al))
 assert gl<=gh
 dl,dh=1-gh,1-gl
 vl=max(F(0),Bl*Zl/Ah**2-1,q["v"][0]);vh=min(Bh*Zh/Al**2-1,q["v"][1]);assert vl<=vh
 Hl,Hh=nu**4*ml/Mh**2,nu**4*mh/Ml**2
 zl,zh=Zl/Mh,min(F(1),Zh/Ml);xl,xh=Ml/Z0,Mh/Z0
 # Omega with shared moments; lower can use Poincare/Cauchy direct lower A.
 Qlo=2*E0**2*Al/(Mh*Eh*Z0);Qhi=2*E0**2*Ah/(Ml*El*Z0)
 omega="certified" if Qlo>KAP else ("excluded" if Qhi<=KAP else "undecided")
 # sqrt and fourth-root rational outward rounding.
 Fl=dn(root(vl)[0]*(1+qroot(1+vl)[0])+root(dl)[0])
 Fh=up(root(vh)[1]*(1+qroot(1+vh)[1])+root(dh)[1])
 # M cancels exactly in the direct sufficient gate. Positive margin means pass.
 direct=iv(1+Hl-nu**3*pow34(mh)[1]*Fh/(Z0*root(Zl)[0]),1+Hh-nu**3*pow34(ml)[0]*Fl/(Z0*root(Zh)[1]))
 near={"z_ge_quarter":iv(zl-F(1,4),zh-F(1,4)),
       "H_le_1_over_X":iv(1-nu**4*mh/(Ml*Z0),1-nu**4*ml/(Mh*Z0)),
       "v_le_1_over_sqrtX":iv(1-vh**2*xh,1-vl**2*xl),
       "delta_le_1_over_sqrtX":iv(1-dh**2*xh,1-dl**2*xl)}
 low={"Z_le_Z0":iv(Z0-Zh,Z0-Zl),"H_le_z_over_X":iv(Zl*Z0-nu**4*mh,Zh*Z0-nu**4*ml),"v_le_one":iv(1-vh,1-vl)}
 high={"H_ge_X4_over_z2":iv(nu**4*ml*Z0**4*Zl**2-Mh**8,nu**4*mh*Z0**4*Zh**2-Ml**8),"v_le_one":iv(1-vh,1-vl)}
 gdl=min(dl*(1-dl),dh*(1-dh));gdh=F(1,4) if dl<=F(1,2)<=dh else max(dl*(1-dl),dh*(1-dh))
 slack={"gamma_ge_quarter":iv(gl-F(1,4),gh-F(1,4)),"v_le_gamma_delta":iv(gdl-vh,gdh-vl),
        "X_sqrtH_over_1plusH_le_one":iv(1+Hl-nu**2*root(mh)[1]/Z0,1+Hh-nu**2*root(ml)[0]/Z0)}
 margins={"near_energy":near,"direct":{"shared_M_cancelled":direct},"low_z":low,"high_H":high,"slack_only":slack}
 gates={k:gate(v) for k,v in margins.items()}
 cond_owner=next((k for k in ("near_energy","direct","low_z","high_H") if gates[k]=="pass"),"undecided")
 # Distinguish proven gate conditional on actual Ω from Ω membership itself.
 owner=("Omega inactive" if omega=="excluded" else cond_owner if omega=="certified" else "undecided")
 blockers={"Omega":"QJ lower below kappa; depends on A lower, E upper, historical M upper" if omega=="undecided" else None,
           "owners":{k:[x for x,v in m.items() if status(v)!="pass"] for k,m in margins.items()}}
 # Source intervals from actual H3 and projected nonlinear bound already certified.
 # No sign imposed: GA and P are enclosed symmetrically in previous audit.
 P=max(abs(x) for x in q["P"]);G=max(abs(x) for x in q["GA"])
 # Actual J/A=GA/A−(1+V/Delta)*P/Z, independent of fourth moment when Delta>0.
 # Delta=m*delta and shared ratio V/Delta=v/delta. No division at zero.
 J=None
 if dl>0:
  JA=G/Al+(1+vh/dl)*P/Zl
  J=iv(-JA,JA)
  total["masked_J_over_AX_on_finite_Delta"]=sumiv(total["masked_J_over_AX_on_finite_Delta"],scale(masked(iv(-JA/xl,JA/xl),omega),h))
  total["masked_J_over_A_on_finite_Delta"]=sumiv(total["masked_J_over_A_on_finite_Delta"],scale(masked(J,omega),h))
 # The non-singular signed common net D=C_N−νV, and common gate source
 # S=GA/A−ν(B/A−c), can be enclosed on all slabs.
 VVlo=ml*vl;VVhi=mh*vh;Deltalo=ml*dl;Deltahi=mh*dh
 Da=iv(-G/Al-P/Zl-nu*VVhi,G/Al+P/Zl-nu*VVlo)
 Ca=iv(-G/Al-nu*(VVhi+Deltahi),G/Al-nu*(VVlo+Deltalo))
 def weighted(a):return iv(min(a[0]/xl,a[0]/xh),max(a[1]/xl,a[1]/xh))
 for k,vv in [("masked_GA_over_AX",iv(-G/(Al*xl),G/(Al*xl))),("masked_common_net_over_X",weighted(Ca)),("masked_D_over_X",weighted(Da))]:
  total[k]=sumiv(total[k],scale(masked(vv,omega),h))
 rows.append(dict(segment=q["segment"],start=q["start"],end=q["end"],E=[El,Eh],Z=[Zl,Zh],A=[Al,Ah],B=[Bl,Bh],M=[Ml,Mh],
                  gamma=[gl,gh],delta=[dl,dh],v=[vl,vh],H=[Hl,Hh],m=[ml,mh],z=[zl,zh],X=[xl,xh],QJ=[Qlo,Qhi],Omega=omega,
                  gate_margins=margins,gate_status=gates,owner=owner,conditional_owner=cond_owner,blockers=blockers,
                  signed_J_over_A=J,signed_D=Da,signed_common_net=Ca,price_gate="unknown K6",
                  provenance="exact original 29-segment P4 ledger, support-correlated H2/H3, local record tent bound; whole-slab bounds not sampled centers"))
owners={k:sum(r["owner"]==k for r in rows) for k in ("near_energy","direct","low_z","high_H","undecided","Omega inactive")}
conditional={k:sum(r["conditional_owner"]==k for r in rows) for k in ("near_energy","direct","low_z","high_H","undecided")}
reason={}
for k in ("near_energy","direct","low_z","high_H","slack_only"):
 reason[k]={}
 for r in rows:
  for x in r["blockers"]["owners"][k]:reason[k][x]=reason[k].get(x,0)+1
byseg=[]
for i in range(29):
 a=[r for r in rows if r["segment"]==i]
 byseg.append(dict(segment=i,start=a[0]["start"],end=a[-1]["end"],direct_margin_min=min(r["gate_margins"]["direct"]["shared_M_cancelled"][0] for r in a),conditional_direct=sum(r["gate_status"]["direct"]=="pass" for r in a),Omega_certified=sum(r["Omega"]=="certified" for r in a),signed_J_bounded=sum(r["signed_J_over_A"] is not None for r in a),entry_enclosure={k:a[0][k] for k in ("E","Z","A","B","M","QJ")},exit_enclosure={k:a[-1][k] for k in ("E","Z","A","B","M","QJ")}))
out=dict(owners=owners,conditional_owners=conditional,blocker_count=reason,segments=byseg,M=obj["M"],signed_integrals=total,J_bounded=sum(r["signed_J_over_A"] is not None for r in rows),J_unknown=sum(r["signed_J_over_A"] is None for r in rows),scope="whole certified periodic path, 1830 intervals, no R³ or unweighted proof; conditional gate valid only on actual Omega and needs analytic owner compatibility",slabs=rows)
Path("p4_gate_margin_blockers.json").write_text(json.dumps(enc(out),indent=2));print("P4_GATE_MARGIN_SUMMARY",json.dumps(enc({k:v for k,v in out.items() if k!="slabs"})),flush=True)
