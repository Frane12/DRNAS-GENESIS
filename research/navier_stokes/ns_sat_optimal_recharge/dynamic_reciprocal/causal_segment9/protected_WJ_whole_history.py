"""Read-only protected W_J whole available history: true native tangent, discrete variations.
Separate orthogonal J/(AZ), protected cost once, no solver rerun.
"""
import json,math
from pathlib import Path
from fractions import Fraction
def read(p,n):return json.loads(next(Path(p).rglob(n)).read_text())
def calc(x,nu,jet=None):
 U=2*x["E"];Z,A,B,P,GA=x["Z"],x["A"],x["B"],x["P"],x.get("GA",x.get("P2"));m=A/Z;c=Z/U;b=B/A;V=b-m;Delta=m-c;gamma=c/m;n=GA/A-nu*c*(3-gamma);j=V+Delta**2/m
 Zp=2*(P-nu*A);Ap=2*(GA-nu*B);mu=Zp/Z;Q=A/Z**(5/3);L=Ap/A-(5/3)*mu;W=L/Z;WJ=W+2*nu*(j-c)/Z
 assert abs(WJ-(2*n/Z-(5/3)*mu/Z))<1e-10
 G=U*A-Z*Z;F=U*B-Z*A;ell=F/G;J=GA-ell*P
 d=dict(t=x["t"],U=U,E=x["E"],Z=Z,A=A,B=B,P=P,GA=GA,Q=Q,W=W,W_J=WJ,n=n,j=j,nu_j=nu*j,protected_cost=2*nu*j/Z,net=n-nu*j,orthogonal_J_over_AZ=J/(A*Z))
 if jet is not None:
  Pp=jet["Pprime"];GAp=jet["GAprime"];Bp=jet["Bprime"] if "Bprime" in jet else jet["first_moments"][3]
  Up=-2*nu*Z;mp=(Ap-m*Zp)/Z;cp=(Zp-c*Up)/U;gp=gamma*(cp/c-mp/m)
  np=GAp/A-GA*Ap/A**2-nu*(cp*(3-gamma)-c*gp);Vp=(Bp-b*Ap)/A-mp;dp=mp-cp;jp=Vp+2*Delta*dp/m-Delta**2*mp/m**2
  muprime=2*(Pp-nu*Ap)/Z-mu**2;Dprime=2*GAp/A-2*GA*Ap/A**2-6*Pp/Z+6*P*Zp/Z**2-2*nu*(Bp/A-B*Ap/A**2-3*mp);Lpp=Dprime+4*muprime/3;Ws=(Lpp-mu*L)/Z**2
  terms=[2*np/Z**2,-(10/3)*(Pp-nu*Ap)/Z**3,-mu/Z*WJ,(5/3)*(mu/Z)**2];WJs=sum(terms);alt=Ws+2*nu*(jp-cp-mu*(j-c))/Z**2
  assert abs(WJs-alt)<1e-8*max(1.,abs(WJs))
  d.update(W_s_native=Ws,W_J_s_native=WJs,W_J_s_signed_terms=terms,W_J_s_alternate=alt,nprime_native=np,jprime_native=jp,cprime_native=cp)
 return d
def sumhist(rows,nu,E0):
 rr=[calc(x,nu,x if "Dprime_native" in x else None) for x in rows]
 s=(E0-rr[0]["E"])/nu;s0=s;I={k:0. for k in ("W","W_J","protected_cost","W_positive","W_negative","W_J_positive","W_J_negative")}
 var={k:dict(positive=0.,negative_magnitude=0.,positive_count=0,negative_count=0) for k in ("W","W_J","orthogonal_J_over_AZ")}
 for i,x in enumerate(rr):
  if i:
   a=rr[i-1];dt=x["t"]-a["t"];assert dt>0;ds=dt*(x["Z"]+a["Z"])/2;s+=ds
   for k in ("W","W_J","protected_cost"):I[k]+=ds*(a[k]+x[k])/2
   for k in ("W","W_J"):
    I[k+"_positive"]+=ds*(max(0.,a[k])+max(0.,x[k]))/2;I[k+"_negative"]+=ds*(max(0.,-a[k])+max(0.,-x[k]))/2
   for k,v in var.items():
    d=x[k]-a[k];v["positive"]+=max(d,0.);v["negative_magnitude"]+=max(-d,0.);v["positive_count"]+=d>0;v["negative_count"]+=d<0
  x["s_sampled"]=s;x["s_from_energy_numeric"]=(E0-x["E"])/nu
 I["log_UQ_endpoint"]=math.log(rr[-1]["U"]*rr[-1]["Q"]/(rr[0]["U"]*rr[0]["Q"]));I["protected_identity_gap"]=I["W_J"]-I["protected_cost"]-I["log_UQ_endpoint"];I["log_Q_endpoint"]=math.log(rr[-1]["Q"]/rr[0]["Q"]);I["W_identity_gap"]=I["W"]-I["log_Q_endpoint"]
 native=[x for x in rr if "W_J_s_native" in x];changes={k:[dict(left=a["t"],right=b["t"],left_value=a[k],right_value=b[k]) for a,b in zip(native,native[1:]) if (a[k]<0<b[k]) or(b[k]<0<a[k])] for k in ("W_s_native","W_J_s_native")}
 return rr,dict(count=len(rr),first=rr[0],last=rr[-1],clock_length=s-s0,integrals=I,discrete_variations=var,native_count=len(native),native_event_brackets=changes,W_J_min=min(x["W_J"] for x in rr),W_J_max=max(x["W_J"] for x in rr))
w=read("W","energy_clock_W_signed_history.json");t1=read("t1","triple_center_matched_post.json");t2=read("t2","triple_center_matched_t2_post.json");nt=read("native","extreme_Hratio_D_signed_history.json")
nu=float(Fraction(t1["freeze"]["nu"]));assert t1["freeze"]==t2["freeze"]
ex={};es={};tri={};ts={};native_ex=[]
for tag,rr in w["extreme"].items():ex[tag],es[tag]=sumhist(rr,1e-8,50.005008)
for x in nt["native_Dprime"]:native_ex.append(calc(x,1e-8,x["scales"][0]))
for tag,v in t1["data"].items():
 assert t1["summary"][tag]["terminal_sha"]==t2["summary"][tag]["source_sha"]
 a=v["rows"];b=t2["data"][tag]["rows"];assert abs(a[-1]["t"]-b[0]["t"])<1e-13
 for k in ("E","Z","A","B","P","GA"):assert abs(a[-1][k]-b[0][k])<1e-9*max(1.,abs(a[-1][k]))
 tri[tag],ts[tag]=sumhist(a+b[1:],nu,a[0]["E"])
out=dict(scope="Exact protected identities evaluated floating, native tangent only at actual sampled states, discrete regeneration not continuous variation, no R3 proof or PDE replay",extreme=ex,extreme_summary=es,extreme_native=native_ex,triple=tri,triple_summary=ts)
Path("protected_WJ_whole_history.json").write_text(json.dumps(out,indent=2));print("PROTECTED_WJ_WHOLE_HISTORY_SUMMARY",json.dumps({k:v for k,v in out.items() if k not in ("extreme","triple")}),flush=True)
