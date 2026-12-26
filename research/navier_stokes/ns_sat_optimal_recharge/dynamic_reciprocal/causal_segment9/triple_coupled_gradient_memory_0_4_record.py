"""Actual whole t0→4 matched center physical vs normalized coupled gradient memory.
Every accepted dense row uses actual native first moment jet; second derivatives
only genuine native tangent rows. No K_ss inferred, no time interpolation.
"""
import json,math
from pathlib import Path
from fractions import Fraction
def read(p,n):return json.loads(next(Path(p).rglob(n)).read_text())
def calc(x,nu):
 U,Z,A,B,P,GA=x["U"],x["Z"],x["A"],x["B"],x["P"],x["GA"];Zp,Ap,Bp=x["Zprime"],x["Aprime"],x["Bprime"];Up=-2*nu*Z
 m=A/Z;c=Z/U;b=B/A;V=b-m;Delta=m-c;gamma=c/m;a=Ap/A;mu=Zp/Z;mp=(Ap-m*Zp)/Z;cp=(Zp-c*Up)/U;Vp=(Bp-b*Ap)/A-mp;dp=mp-cp
 J1=A*V;J2=Z*Delta**2;J1p=Ap*V+A*Vp;J2p=Zp*Delta**2+2*Z*Delta*dp;j=(J1+J2)/A;source=GA/A-nu*c*(3-gamma);net=source-nu*j
 Q=A/Z**(5/3);lq=a-5*mu/3;terms=[2*net,-5*mu/3,2*nu*c];assert abs(sum(terms)-lq)<1e-9 and abs(terms[0]+terms[2]-a)<1e-9
 W=lq/Z;WA=a/Z;K=2*nu*(J1+J2)/(A*Z)-2*nu/U;WJ=W+K;K_V=2*nu*V/Z;K_D=2*nu*Delta**2/(m*Z);K_c=2*nu/U
 F_A=Ap+2*nu*(J1+J2);FA2=2*GA-4*nu*c*A+2*nu*c*c*Z;assert abs(F_A-FA2)<1e-8*max(1.,abs(F_A))
 kterms=[2*nu*J1p/(A*Z**2),2*nu*J2p/(A*Z**2),-2*nu*(a+mu)*J1/(A*Z**2),-2*nu*(a+mu)*J2/(A*Z**2),-4*nu**2/U**2];Ks=sum(kterms)
 kvs=2*nu*(Vp-mu*V)/Z**2;kds=2*nu*(2*Delta*dp/m-Delta**2*mp/m**2-mu*Delta**2/m)/Z**2;kcs=4*nu**2/U**2;assert abs(Ks-(kvs+kds-kcs))<1e-9
 out=dict(t=x["t"],E=x["E"],U=U,Z=Z,A=A,B=B,P=P,GA=GA,Zprime=Zp,Aprime=Ap,Bprime=Bp,a=a,mu=mu,J1=J1,J2=J2,J1prime_native=J1p,J2prime_native=J2p,n=source,j=j,net=net,H_old=P-nu*A,Q=Q,logQprime=lq,logQprime_signed=terms,A_log_growth_signed=[terms[0],terms[2]],W_A=WA,W=W,W_J=WJ,K=K,K_V=K_V,K_Delta=K_D,K_c=K_c,K_s_native_first_moments=Ks,K_s_signed_terms=kterms,K_V_s_native=kvs,K_Delta_s_native=kds,K_c_s_native=kcs,F_A=F_A)
 if "Dprime_native" in x:
  Zpp=x["second_moments"][1];App=x["second_moments"][2];GAp=x["GAprime"];mup=Zpp/Z-mu**2
  wphys=[App/(A*Z**2),-(a*a+mu*a)/Z**2,-(5/3)*(Zpp/Z-2*mu**2)/Z**2]
  FAp=2*GAp-4*nu*c*Ap+2*nu*c*c*Zp-4*nu*cp*Z*Delta
  protected=[FAp/(A*Z**2),-(a+mu)*F_A/(A*Z**2),-(5/3)*(mup-mu**2)/Z**2,-4*nu**2/U**2]
  Ws=sum(wphys);WJs=sum(protected);assert abs(WJs-Ws-Ks)<1e-8
  if "W_s_native" in x:assert abs(Ws-x["W_s_native"])<1e-8
  if "W_J_s_native" in x:assert abs(WJs-x["W_J_s_native"])<1e-8
  out.update(Zsecond_native=Zpp,Asecond_native=App,GAprime_native=GAp,muprime_native=mup,F_Aprime_native_no_Bprime=FAp,W_s_native=Ws,W_s_physical_normalization_terms=wphys,W_J_s_native=WJs,W_J_s_protected_no_Bprime_terms=protected,Ks_identity_error=WJs-Ws-Ks)
 return out
def sign_runs(rows,k):
 def sg(x):return "positive" if x[k]>0 else "negative" if x[k]<0 else "zero"
 out=[];beg=0
 for i in range(1,len(rows)+1):
  if i==len(rows) or sg(rows[i])!=sg(rows[beg]):
   out.append(dict(sign=sg(rows[beg]),first=rows[beg]["t"],last=rows[i-1]["t"],count=i-beg));beg=i
 return out
def events(rows,k):
 return [dict(left=a["t"],right=b["t"],left_value=a[k],right_value=b[k]) for a,b in zip(rows,rows[1:]) if (a[k]<0<b[k]) or(b[k]<0<a[k]) or (a[k]==0 and b[k]!=0) or (a[k]!=0 and b[k]==0)]
def variation(rows,k):
 pos=sum(max(0.,b[k]-a[k]) for a,b in zip(rows,rows[1:]));neg=sum(max(0.,a[k]-b[k]) for a,b in zip(rows,rows[1:]));return dict(positive=pos,negative_magnitude=neg,net=pos-neg,endpoint=rows[-1][k]-rows[0][k],positive_increment_count=sum(b[k]>a[k] for a,b in zip(rows,rows[1:])),negative_increment_count=sum(b[k]<a[k] for a,b in zip(rows,rows[1:])))
t1=read("t1","triple_center_matched_post.json");t2=read("t2","triple_center_matched_t2_post.json");t3=read("t3","triple_center_matched_t3_post.json");t4=read("t4","triple_center_matched_t4_post.json");assert t1["freeze"]==t2["freeze"]==t3["freeze"]==t4["freeze"];nu=float(Fraction(t1["freeze"]["nu"]))
out={};summary={}
for tag in t1["data"]:
 assert t1["summary"][tag]["terminal_sha"]==t2["summary"][tag]["source_sha"] and t2["summary"][tag]["terminal_sha"]==t3["summary"][tag]["source_sha"] and t3["summary"][tag]["terminal_sha"]==t4["summary"][tag]["source_sha"]
 raw=t1["data"][tag]["rows"]+t2["data"][tag]["rows"][1:]+t3["data"][tag]["rows"][1:]+t4["data"][tag]["rows"][1:]
 rr=[calc(x,nu) for x in raw];assert all(b["t"]>a["t"] for a,b in zip(rr,rr[1:]))
 ss=0
 for i,x in enumerate(rr):
  if i:ss+=(x["t"]-rr[i-1]["t"])*(x["Z"]+rr[i-1]["Z"])/2
  M=max(rr[i-1]["M_sampled_lower"] if i else x["Z"],x["Z"]);L=math.log(M/rr[0]["Z"]);Krec=x["U"]*x["A"]/M**2;phi=max(0.,math.log(Krec));active=Krec>1
  x.update(M_sampled_lower=M,L_sampled=L,K_record_sampled_upper=Krec,Phi_sampled=phi,Omega_K_sampled=active,continuous_Omega_excluded_at_sample=Krec<=1,actual_C_ownership="unclassified",n_full_sampled_gate=x["n"] if active else 0.,j_full_sampled_gate=x["j"] if active else 0.)
  for key in ("n_full_sampled_gate","j_full_sampled_gate"):
   x["I_"+key]=rr[i-1]["I_"+key]+(x["t"]-rr[i-1]["t"])*(x[key]+rr[i-1][key])/2 if i else 0.
  x["L_minus_full_Omega_sampled_proxy"]=L-x["I_n_full_sampled_gate"];x["identity_full_Omega_sampled_rhs_proxy"]=(rr[0]["Phi_sampled"]-phi)/2-nu*x["I_j_full_sampled_gate"];x["identity_sampled_quadrature_defect"]=x["L_minus_full_Omega_sampled_proxy"]-x["identity_full_Omega_sampled_rhs_proxy"]
  x["s_sampled"]=ss;x["s_from_energy_numeric"]=(rr[0]["E"]-x["E"])/nu
 native=[x for x in rr if "W_s_native" in x]
 keys=("Zprime","Aprime","J1prime_native","J2prime_native","net","H_old","logQprime","W_A","W","W_J","K","K_s_native_first_moments")
 ev={k:events(rr,k) for k in keys};ev["W_s_native"]=events(native,"W_s_native");ev["W_J_s_native"]=events(native,"W_J_s_native")
 runs={k:sign_runs(rr,k) for k in keys};runs["W_s_native"]=sign_runs(native,"W_s_native");runs["W_J_s_native"]=sign_runs(native,"W_J_s_native")
 I={k:sum((b["t"]-a["t"])*(a[k]+b[k])/2 for a,b in zip(rr,rr[1:])) for k in ("Zprime","Aprime","J1prime_native","J2prime_native","net","logQprime")}
 I.update(Z_endpoint=rr[-1]["Z"]-rr[0]["Z"],A_endpoint=rr[-1]["A"]-rr[0]["A"],J1_endpoint=rr[-1]["J1"]-rr[0]["J1"],J2_endpoint=rr[-1]["J2"]-rr[0]["J2"])
 var={k:variation(rr,k) for k in ("W","W_J","K","K_V","K_Delta","K_c","W_A","A","Z","J1","J2")}
 # Native actual row checks, not secant claims. Keep all signed terms in artifact.
 summary[tag]=dict(count=len(rr),native_count=len(native),first=rr[0],last=rr[-1],native_first=native[0],native_last=native[-1],events=ev,sampled_sign_runs=runs,discrete_variations=var,signed_trapezoid=I,max_A_actual_sample=max(rr,key=lambda v:v["A"]),max_Z_actual_sample=max(rr,key=lambda v:v["Z"]),max_native_Ks_identity_error=max(abs(x["Ks_identity_error"]) for x in native))
 summary[tag]["record_proxy"]=dict(M0=rr[0]["Z"],Mmax=rr[-1]["M_sampled_lower"],actual_C_ownership="not supplied: I_rem unknown",sampled_active=sum(x["Omega_K_sampled"] for x in rr),sampled_excluded=sum(x["continuous_Omega_excluded_at_sample"] for x in rr),activity_brackets=[dict(left=a["t"],right=b["t"],left_K=a["K_record_sampled_upper"],right_K=b["K_record_sampled_upper"]) for a,b in zip(rr,rr[1:]) if a["Omega_K_sampled"]!=b["Omega_K_sampled"]],prefix_margin_min=min(x["L_minus_full_Omega_sampled_proxy"] for x in rr),prefix_margin_max=max(x["L_minus_full_Omega_sampled_proxy"] for x in rr),endpoint={k:rr[-1][k] for k in ("L_sampled","I_n_full_sampled_gate","I_j_full_sampled_gate","L_minus_full_Omega_sampled_proxy","identity_full_Omega_sampled_rhs_proxy","identity_sampled_quadrature_defect","K_record_sampled_upper")},max_abs_sampled_identity_defect=max(abs(x["identity_sampled_quadrature_defect"]) for x in rr))
 out[tag]=rr
result=dict(scope="Actual full dense matched frozen CENTER t0→4 trajectories; first moment jets on every accepted row, second derivatives only actual native tangent rows, signed identities checked floating, discrete variations and sampled sign brackets no continuum certificate; no K_ss inference or PDE",summary=summary,rows=out)
Path("triple_coupled_gradient_memory_0_4_record.json").write_text(json.dumps(result,indent=2));print("TRIPLE_COUPLED_RECORD_PROXY_SUMMARY",json.dumps({k:v for k,v in result.items() if k!="rows"}),flush=True)
