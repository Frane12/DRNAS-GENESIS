"""Actual whole t0→8 matched center physical vs normalized coupled gradient memory.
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
gates=[read("t"+str(i),"triple_center_matched_post.json" if i==1 else "triple_center_matched_t"+str(i)+"_post.json") for i in range(1,9)]
assert all(g["freeze"]==gates[0]["freeze"] for g in gates);nu=float(Fraction(gates[0]["freeze"]["nu"]))
out={};summary={};prefix=[];prev=None
for g in gates[:5]:
 m=g["summary"]["N48-spatial"];r=g["data"]["N48-spatial"]["rows"]
 if prev is not None:assert prev==m["source_sha"]
 prev=m["terminal_sha"];prefix.extend(r if not prefix else r[1:])
assert prefix[-1]["t"]==5
for tag in gates[5]["data"]:
 raw=list(prefix);cur=prev
 for g in gates[5:]:
  m=g["summary"][tag];assert cur==m["source_sha"];cur=m["terminal_sha"];raw.extend(g["data"][tag]["rows"][1:])
 rr=[calc(x,nu) for x in raw];assert all(b["t"]>a["t"] for a,b in zip(rr,rr[1:]))
 ss=0;I0=0.;UL0=float(Fraction(2097153,2097152));UL=UL0;If=Iv=Ib=0.
 for i,x in enumerate(rr):
  if i:ss+=(x["t"]-rr[i-1]["t"])*(x["Z"]+rr[i-1]["Z"])/2
  M=max(rr[i-1]["M_sampled_lower"] if i else x["Z"],x["Z"]);L=math.log(M/rr[0]["Z"]);Krec=x["U"]*x["A"]/M**2;phi=max(0.,math.log(Krec));active=Krec>1
  x.update(M_sampled_lower=M,L_sampled=L,K_record_sampled_upper=Krec,Phi_sampled=phi,Omega_K_sampled=active,continuous_Omega_excluded_at_sample=Krec<=1,actual_C_ownership="unclassified",n_full_sampled_gate=x["n"] if active else 0.,j_full_sampled_gate=x["j"] if active else 0.)
  for key in ("n_full_sampled_gate","j_full_sampled_gate"):
   x["I_"+key]=rr[i-1]["I_"+key]+(x["t"]-rr[i-1]["t"])*(x[key]+rr[i-1][key])/2 if i else 0.
  x["L_minus_full_Omega_sampled_proxy"]=L-x["I_n_full_sampled_gate"];x["identity_full_Omega_sampled_rhs_proxy"]=(rr[0]["Phi_sampled"]-phi)/2-nu*x["I_j_full_sampled_gate"];x["identity_sampled_quadrature_defect"]=x["L_minus_full_Omega_sampled_proxy"]-x["identity_full_Omega_sampled_rhs_proxy"]
  # All actual R=c/2 stay below 2. Low shell λ=1 is either included or excluded by exact discrete cut.
  t=x["t"];U=x["U"];c=x["Z"]/U;R=c/2;assert 0<R<2
  S=2*math.exp(2*nu*t)*raw[i]["shell_signed"][0][0];hi=sum(z[0] for z in raw[i]["shell_signed"][1:])/U
  if i:
   a=rr[i-1];dt=t-a["t"];I0+=dt*(S+a["low_integrating_factor_source"])/2;UL=math.exp(-2*nu*t)*(UL0+I0)
  Ffixed=1-UL/U;active=R>1;Fmoving=Ffixed if active else 1.;cov=nu*(c-1)*UL/U
  if i:
   old=a["moving_high_excludes_lambda1"];frozen_b=Ffixed if old else 1.;jump=Fmoving-frozen_b
   flux_step=dt*(a["high_fixed_flux"]+hi)/2 if old else 0.;cost_step=dt*(a["high_fixed_cov_cost"]+cov)/2 if old else 0.
   If+=flux_step;Iv+=cost_step;Ib+=jump
   moving_defect=Fmoving-a["F_moving_Duhamel_numeric"]-2*(flux_step-cost_step)-jump
  else:jump=0.;moving_defect=0.
  x.update(low_integrating_factor_source=S,low_U_Duhamel_numeric=UL,high_fixed_flux=hi,high_fixed_cov_cost=cov,F_fixed_Duhamel_numeric=Ffixed,R_moving_c_half=R,moving_high_excludes_lambda1=active,F_moving_Duhamel_numeric=Fmoving,moving_boundary_jump_numeric=jump,moving_flux_integral_numeric=If,moving_viscous_cov_integral_numeric=Iv,moving_boundary_integral_numeric=Ib,moving_step_defect=moving_defect,moving_total_defect=Fmoving-rr[0].get("F_moving_Duhamel_numeric",Fmoving)-2*(If-Iv)-Ib)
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
 summary[tag]["moving_shell"]=dict(scope="Exact low λ1 Duhamel law on common actual N48 prefix to5 and each own continuation. Ulow numeric from dense signed source. c/2 fixed set changes at λ=1, boundary jump numerical from reconstructed stock. Other c/m cuts not inferred from coarse shell bins.",turns=[dict(left=a["t"],right=b["t"],R_left=a["R_moving_c_half"],R_right=b["R_moving_c_half"],jump=b["moving_boundary_jump_numeric"]) for a,b in zip(rr,rr[1:]) if a["moving_high_excludes_lambda1"]!=b["moving_high_excludes_lambda1"]],endpoint={k:rr[-1][k] for k in ("F_moving_Duhamel_numeric","moving_flux_integral_numeric","moving_viscous_cov_integral_numeric","moving_boundary_integral_numeric","moving_total_defect")},max_abs_step_defect=max(abs(x["moving_step_defect"]) for x in rr))
 out[tag]=rr
result=dict(scope="Actual full dense matched frozen CENTER t0→8 trajectories; first moment jets on every accepted row, second derivatives only actual native tangent rows, signed identities checked floating, discrete variations and sampled sign brackets no continuum certificate; no K_ss inference or PDE",summary=summary,rows=out)
Path("triple_coupled_gradient_memory_0_8_record.json").write_text(json.dumps(result,indent=2));print("TRIPLE_WHOLE_T8_RECORD_SUMMARY",json.dumps({k:v for k,v in result.items() if k!="rows"}),flush=True)
