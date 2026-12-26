"""Read-only W=(log Q)'/Z, finite energy clock and signed discrete regeneration.
Actual native sampled histories; native W_s only where P',GA',B' present.
Clock normalization is not physical dissipation. No R3 continuum claim.
"""
import json,math
from fractions import Fraction
from pathlib import Path
def read(p,n):return json.loads(next(Path(p).rglob(n)).read_text())
def ratio(x,nu):
 Z,A,B,P,GA=x["Z"],x["A"],x["B"],x.get("P"),x.get("GA",x.get("P2"));U=2*x["E"]
 Zp=2*(P-nu*A);Ap=2*(GA-nu*B);D=Ap/A-3*Zp/Z;L=D+4*Zp/(3*Z);Q=A/Z**(5/3)
 assert abs(L-x.get("log_Qprime",L))<1e-8*max(1.,abs(L))
 return dict(t=x["t"],E=x["E"],Z=Z,A=A,B=B,P=P,GA=GA,Zprime=Zp,Aprime=Ap,Q=Q,D=D,log_Qprime=L,W=L/Z)
def native(x,nu,jet,Dprime):
 r=ratio(x,nu);Z,A,B,P,GA=r["Z"],r["A"],r["B"],r["P"],r["GA"];U=2*r["E"];Up=-2*nu*Z;Zp=r["Zprime"];Ap=r["Aprime"];Bp=jet["Bprime"] if "Bprime" in jet else jet["first_moments"][3];Pp=jet["Pprime"];GAp=jet["GAprime"];mu=Zp/Z;mup=2*(Pp-nu*Ap)/Z-mu**2;L=r["log_Qprime"];Lpp=Dprime+4*mup/3;Ws=(Lpp-mu*L)/Z**2
 d=dict(r,mu=mu,muprime=mup,log_Qsecond_native=Lpp,W_s_native=Ws,W_s_normalization=-mu*L/Z**2)
 G=U*A-Z*Z;F=U*B-Z*A;ell=F/G;m=A/Z;b=B/A;p=P/Z;lam=ell/m
 if P>0 and ell>0:
  mp=(Ap-m*Zp)/Z;bp=(Bp-b*Ap)/A;pp=(Pp-p*Zp)/Z;Gp=Up*A+U*Ap-2*Z*Zp;Fp=Up*B+U*Bp-Zp*A-Z*Ap;ellp=(Fp-ell*Gp)/G;lmp=lam*(ellp/ell-mp/m)
  gg=5/3+nu*(b-5*m/3)/p;ggp=nu*((bp-5*mp/3)/p-(b-5*m/3)*pp/p**2);rs=1-gg/lam;rstarprime=-ggp/lam+gg*lmp/lam**2;rval=1-GA/(ell*P);rp=-GAp/(ell*P)+GA/(ell*P)*(ellp/ell+Pp/P)
  terms=[2*(lmp*p+lam*pp)*(rs-rval)/Z**2,2*lam*p*(rstarprime-rp)/Z**2,-mu*L/Z**2]
  assert abs(sum(terms)-Ws)<1e-8*max(1.,abs(Ws))
  d.update(r=rval,rstar=rs,rprime_native=rp,rstarprime_native=rstarprime,W_s_signed_terms=terms,W_s_identity_error=Ws-sum(terms))
 return d
def calc(rows,nu,E0):
 rr=[ratio(x,nu) for x in rows];s=(E0-rr[0]["E"])/nu;s0=s;regp=regn=0.;I=Ip=In=It=0.;inc=dec=0
 for i,r in enumerate(rr):
  if i:
   a=rr[i-1];dt=r["t"]-a["t"];assert dt>0;ds=dt*(r["Z"]+a["Z"])/2;s+=ds
   I+=ds*(r["W"]+a["W"])/2;Ip+=ds*(max(0.,r["W"])+max(0.,a["W"]))/2;In+=ds*(max(0.,-r["W"])+max(0.,-a["W"]))/2
   It+=dt*(r["log_Qprime"]+a["log_Qprime"])/2
   delta=r["W"]-a["W"];regp+=max(delta,0.);regn+=max(-delta,0.);inc+=delta>0;dec+=delta<0
  r.update(s_sampled=s,s_from_energy_numeric=(E0-r["E"])/nu,W_positive_regeneration_discrete=regp,W_negative_variation_discrete=regn)
 for i,r in enumerate(rr):
  a,b=rr[max(0,i-1)],rr[min(len(rr)-1,i+1)];r["W_s_numeric_secant"]=(b["W"]-a["W"])/(b["s_sampled"]-a["s_sampled"])
 logend=math.log(rr[-1]["Q"]/rr[0]["Q"])
 summary=dict(count=len(rr),first=rr[0],last=rr[-1],W_min=min(x["W"] for x in rr),W_max=max(x["W"] for x in rr),W_positive_samples=sum(x["W"]>0 for x in rr),W_negative_samples=sum(x["W"]<0 for x in rr),positive_regeneration_discrete=regp,negative_variation_discrete=regn,positive_increment_count=int(inc),negative_increment_count=int(dec),signed_variation_discrete=regp-regn,endpoint_W_difference=rr[-1]["W"]-rr[0]["W"],W_s_secant_min=min(x["W_s_numeric_secant"] for x in rr),W_s_secant_max=max(x["W_s_numeric_secant"] for x in rr),energy_clock_length_sampled=s-s0,energy_clock_length_from_energy_numeric=(rr[0]["E"]-rr[-1]["E"])/nu,integral_W_ds=I,integral_W_positive_ds=Ip,integral_W_negative_magnitude_ds=In,integral_same_time_logQprime=It,log_Q_endpoint=logend,energy_clock_quadrature_gap=I-logend,time_quadrature_gap=It-logend)
 return rr,summary
q=read("Q","extreme_Q_rstar_signed_history.json");oldnative=read("native","extreme_Hratio_D_signed_history.json");ex=read("ex","matched_signed_08695.json");tr=read("triple","triple_center_matched_post.json")
ext={};exsum={}
for tag,a in q["dense"].items():
 nr=ex["rows"][tag];assert abs(a[-1]["t"]-nr[0]["t"])<1e-13
 for k in ("E","Z","A","B","P","GA"):assert abs(a[-1][k]-nr[0][k])<1e-8*max(1.,abs(a[-1][k]))
 rr,summary=calc(a+nr[1:],1e-8,50.005008);ext[tag]=rr;exsum[tag]=summary
native_ext=[]
for x in oldnative["native_Dprime"]:
 z=native(x,1e-8,x["scales"][0],x["Dprime_native"]);z["source_sha"]=x["source_sha"];native_ext.append(z)
tri={};trisum={};native_tri={};nu=float(Fraction(tr["freeze"]["nu"]))
for tag,m in tr["data"].items():
 rr,summary=calc(m["rows"],nu,m["rows"][0]["E"]);tri[tag]=rr;trisum[tag]=summary
 native_tri[tag]=[native(x,nu,x,x["Dprime_native"]) for x in m["rows"] if "Dprime_native" in x]
native_summary={tag:dict(count=len(rr),W_s_min=min(x["W_s_native"] for x in rr),W_s_max=max(x["W_s_native"] for x in rr),W_s_positive=sum(x["W_s_native"]>0 for x in rr),W_s_negative=sum(x["W_s_native"]<0 for x in rr),first=rr[0],last=rr[-1]) for tag,rr in native_tri.items()}
out=dict(scope="Exact native Galerkin identities evaluated floating; W and energy clock numerical, discrete regeneration only, native W_s from verified tangent data, normalization not dissipation; no PDE replay or continuum proof",extreme=ext,extreme_summary=exsum,extreme_native=native_ext,triple=tri,triple_summary=trisum,triple_native=native_tri,triple_native_summary=native_summary)
Path("energy_clock_W_signed_history.json").write_text(json.dumps(out,indent=2));print("ENERGY_CLOCK_W_SUMMARY",json.dumps({k:v for k,v in out.items() if k not in ("extreme","triple","triple_native")}),flush=True)
