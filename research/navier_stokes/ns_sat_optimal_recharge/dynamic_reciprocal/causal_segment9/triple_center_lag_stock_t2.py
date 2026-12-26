"""Actual t1->2 causal lag stock and signed derivative decomposition, read-only.
No interpolation of event roots; exact sampled stock differences, discrete variation.
"""
import json,math
from fractions import Fraction
from pathlib import Path
src=json.loads(next(Path("gate").rglob("triple_center_matched_t2_post.json")).read_text());nu=float(Fraction(src["freeze"]["nu"]))
def calc(x):
 U=2*x["E"];Z,A,B,P,GA=x["Z"],x["A"],x["B"],x["P"],x["GA"];m=A/Z;c=Z/U;b=B/A;V=b-m;Delta=m-c;gamma=c/m;G=U*A-Z*Z;F=U*B-Z*A;ell=F/G;J=GA-ell*P;Zp=x["Zprime"];Ap=x["Aprime"];mu=Zp/Z;Hold=P-nu*A
 kv=2*nu*V/Z;kd=2*nu*Delta**2/(m*Z);kc=2*nu/U;w=x["W"];wj=x["W_J"]
 assert abs(wj-w-(kv+kd-kc))<1e-10
 terms=[2*ell*P/(A*Z),2*J/(A*Z),-(10/3)*Hold/Z**2,-2*nu*(3-gamma)/U];assert abs(sum(terms)-wj)<1e-10
 d=dict(t=x["t"],s=x["s_energy_clock_sampled"],K_V=kv,K_Delta=kd,K_c=kc,protected_stock_gap=kv+kd-kc,W=w,W_J=wj,WJ_signed_terms=terms,J=J,H_old=Hold,n=x["n"],j=x["j"],n_minus_nuj=x["n_minus_nuj"])
 if "Dprime_native" in x:
  Up=-2*nu*Z;Bp=x["Bprime"];Pp=x["Pprime"];GAp=x["GAprime"];mp=(Ap-m*Zp)/Z;cp=(Zp-c*Up)/U;gp=gamma*(cp/c-mp/m);Vp=(Bp-b*Ap)/A-mp;dp=mp-cp
  kvs=2*nu*(Vp-mu*V)/Z**2;kds=2*nu*(2*Delta*dp/m-Delta**2*mp/m**2-mu*Delta**2/m)/Z**2;kcs=4*nu**2/U**2
  assert abs(x["W_J_s_native"]-x["W_s_native"]-(kvs+kds-kcs))<1e-9
  Gp=Up*A+U*Ap-2*Z*Zp;Fp=Up*B+U*Bp-Zp*A-Z*Ap;ellp=(Fp-ell*Gp)/G;Jp=GAp-ellp*P-ell*Pp
  transfer=2*ellp*P/(A*Z**2);base_s=2*(ellp*P+ell*Pp-ell*P*(Ap/A+mu))/(A*Z**2);ortho_s=2*(Jp-J*(Ap/A+mu))/(A*Z**2)
  hold_s=-(10/3)*(Pp-nu*Ap-2*mu*Hold)/Z**3;rest_s=2*nu*gp/(U*Z)+2*nu*(3-gamma)*Up/(U**2*Z)
  st=[base_s,ortho_s,hold_s,rest_s];assert abs(sum(st)-x["W_J_s_native"])<1e-8
  d.update(K_V_s_native=kvs,K_Delta_s_native=kds,K_c_s_native=kcs,stock_gap_s_native=kvs+kds-kcs,W_s_native=x["W_s_native"],W_J_s_native=x["W_J_s_native"],WJ_s_signed_terms=st,ellprime_transfer_to_base=transfer,ellprime_transfer_to_ortho=-transfer,base_s_without_ellprime=base_s-transfer,ortho_s_without_ellprime=ortho_s+transfer)
 return d
keys=("K_V","K_Delta","K_c","protected_stock_gap","W","W_J")
def diff(a,b):
 d={k:b[k]-a[k] for k in keys};d["sum_delta_channels"]=d["K_V"]+d["K_Delta"]-d["K_c"];d["identity_error"]=d["protected_stock_gap"]-d["sum_delta_channels"];return d
def getrow(rr,t):return next((x for x in rr if abs(x["t"]-t)<1e-12),None)
out={}
for tag,v in src["data"].items():
 rr=[calc(x) for x in v["rows"]];ev=src["summary"][tag]["event_brackets"]
 events=[]
 for name in ("J_over_A","W_J_s_true_native_samples","W_s_true_native_samples","H_old"):
  assert len(ev[name])==1
  event=ev[name][0];l=getrow(rr,event["left"]);h=getrow(rr,event["right"]);assert l and h
  mid=getrow(rr,(event["left"]+event["right"])/2)
  events.append(dict(name=name,left=l,right=h,center_actual_only=mid,sampled_difference=diff(l,h)))
 lag=[]
 for a,b in zip(events,events[1:]):
  variants=[diff(x,y) for x in (a["left"],a["right"]) for y in (b["left"],b["right"])]
  rng={k:[min(v[k] for v in variants),max(v[k] for v in variants)] for k in variants[0]}
  middle=diff(a["center_actual_only"],b["center_actual_only"]) if a["center_actual_only"] is not None and b["center_actual_only"] is not None else None
  # Dense discrete stock variation over actual chosen bracket endpoints only.
  sub=[x for x in rr if a["right"]["t"]-1e-13<=x["t"]<=b["left"]["t"]+1e-13]
  var={k:dict(positive=sum(max(0.,y[k]-x[k]) for x,y in zip(sub,sub[1:])),negative_magnitude=sum(max(0.,x[k]-y[k]) for x,y in zip(sub,sub[1:]))) for k in keys}
  lag.append(dict(from_event=a["name"],to_event=b["name"],four_actual_bracket_endpoint_difference_range=rng,actual_center_difference=middle,interior_sample_variation=var))
 native=[x for x in rr if "K_V_s_native" in x]
 I={k:sum((b["s"]-a["s"])*(a[k]+b[k])/2 for a,b in zip(native,native[1:])) for k in ("K_V_s_native","K_Delta_s_native","K_c_s_native","stock_gap_s_native","W_s_native","W_J_s_native")}
 out[tag]=dict(events=events,lag=lag,first=rr[0],last=rr[-1],native_count=len(native),derivative_trapezoid=I,stock_endpoint_difference=diff(rr[0],rr[-1]),rows=rr)
result=dict(scope="Exact signed algebra evaluated floating on actual saved native t1→2 rows. Event brackets sampled, no exact event interpolation. Four endpoint ranges refer only sampled endpoint choices, not true event intervals. Discrete variations only; native derivative trapezoid not continuous certificate.",result=out)
Path("triple_center_lag_stock_t2.json").write_text(json.dumps(result,indent=2));print("TRIPLE_CENTER_LAG_STOCK_SUMMARY",json.dumps(dict(result,result={k:{a:b for a,b in v.items() if a!="rows"} for k,v in out.items()})),flush=True)
