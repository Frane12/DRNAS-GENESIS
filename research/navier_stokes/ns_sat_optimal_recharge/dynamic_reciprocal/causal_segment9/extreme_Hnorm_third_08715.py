"""Read-only native quadratic Galerkin third jet; no physical evolution.
Exact differential identities evaluated floating at two dyadic scales.
"""
import json,math
from pathlib import Path
import numpy as np
import compact_evolve_covariance as C
gated=json.loads(next(Path("gate").rglob("matched_signed_08715.json")).read_text());assert gated["ready"]
dense={}
for tag,rows in gated["rows"].items():
 assert len(rows)>=3
 rr=[]
 for i,x in enumerate(rows):
  n=len(rows);j=min(max(i,1),n-2);a,b,c=rows[j-1:j+2]
  h1=b["t"]-a["t"];h2=c["t"]-b["t"];assert abs(h1-h2)<1e-13
  curv=2*((c["r"]-b["r"])/h2-(b["r"]-a["r"])/h1)/(h1+h2)
  Y=x["H"];Z=x["Z"];assert abs(Y-(x["P"]-x["D"]))<1e-8 and abs(x["Jprime"]-max(Y,0.)**2/Z**3)<1e-12
  rr.append(dict(t=x["t"],r=x["r"],rprime_secant=x["r_secant"],rsecond_finite_difference=curv,span=[a["t"],c["t"]],Y=Y,Hnorm=Y/(2*Z**2),Z=Z,Jprime=x["Jprime"],Jseg=x["J_segment"],Hratio=x["H_ratio"],Jrate_log_secant=(math.log(c["Jprime"])-math.log(a["Jprime"]))/(c["t"]-a["t"])))
 Jtrap=sum((y["t"]-x["t"])*(x["Jprime"]+y["Jprime"])/2 for x,y in zip(rr,rr[1:]));assert abs(Jtrap-rr[-1]["Jseg"])<1e-14
 dense[tag]=dict(rows=rr,Jtrapezoid=Jtrap,Jseg=rr[-1]["Jseg"],Jseg_gap=Jtrap-rr[-1]["Jseg"],window=rr[-1]["t"]-rr[0]["t"],Jrate_mean=Jtrap/(rr[-1]["t"]-rr[0]["t"]),minimum=min(x["rsecond_finite_difference"] for x in rr),maximum=max(x["rsecond_finite_difference"] for x in rr),all_positive=all(x["rsecond_finite_difference"]>0 for x in rr),P_nonpositive=sum(x["P"]<=0 for x in rows))
root=Path("parent");term=json.loads(next(root.rglob("terminal.json")).read_text());f=next(root.rglob("state_000005.npz"));meta=json.loads(f.with_suffix(".json").read_text())
assert C.sha(f)==meta["checkpoint_sha256"]=="194e4e7955704e1a41c0b84d69094b32231a1ffff44a5ae1353666aef2375134" and term["reason"]=="target" and term["accepted_steps"]==5
g=C.Compact(384,"mapped",1);assert g.budget()["allowed"]
u=g.vector("u");v=g.vector("v");w=g.vector("ww");bq=g.vector("Bvv");p=g.vector("plus");q=g.vector("minus")
g.load(f,u);g.rhs_into(u,v);d=g.diag(u,v)
for key in ("E","Z","A","B","P","P2","C_N","V"):assert abs(d[key]-meta["row"][key])<1e-8*max(1.,abs(d[key]))
U=2*d["E"];Z=d["Z"];A=d["A"];B=d["B"];P=d["P"];GA=d["P2"];G=U*A-Z*Z;F=U*B-Z*A;ell=F/G;ellP=ell*P;J=GA-ellP;assert ellP>0
normv=sum(float(np.sum(abs(v[:,sl])**2*g.weight[sl])) for sl in g.chunks())**.5
eps=2.**math.floor(math.log2(.25*math.sqrt(U)/normv))
out=[]
for ee in (eps,eps/2):
 # F(u+e v)-F(u-e v)=2e DF(u)v; sum minus 2F(u)=e² D²F[v,v].
 np.copyto(p,u);p+=ee*v;g.rhs_overwrite(p,(u,v,w,bq,q))
 np.copyto(q,u);q-=ee*v;g.rhs_overwrite(q,(u,v,w,bq,p))
 for sl in g.chunks():
  w[:,sl]=(p[:,sl]-q[:,sl])/(2*ee)
  bq[:,sl]=(p[:,sl]+q[:,sl]-2*v[:,sl])/ee**2
 normw=sum(float(np.sum(abs(w[:,sl])**2*g.weight[sl])) for sl in g.chunks())**.5
 e2=2.**math.floor(math.log2(.25*math.sqrt(U)/normw))
 if ee!=eps:e2/=2
 np.copyto(p,u);p+=e2*w;g.rhs_overwrite(p,(u,v,w,bq,q))
 np.copyto(q,u);q-=e2*w;g.rhs_overwrite(q,(u,v,w,bq,p))
 Pp=GAp=Ppp=GApp=ep=epp=0.;Yp1=Yp2=Ypp1=Ypp2=0.;Ppp1=Ppp2=Ppp3=App1=App2=0.;momentp=[0.]*4;momentpp=[0.]*4
 for sl in g.chunks():
  k=g.q[sl];wt=g.weight[sl];a=u[:,sl];bb=v[:,sl];cc=w[:,sl]
  t=(p[:,sl]-q[:,sl])/(2*e2)+bq[:,sl]
  N=bb+C.NU*k*a;Np=cc+C.NU*k*bb;Npp=t+C.NU*k*cc
  Yp1+=float(np.sum(k*wt*np.sum(abs(bb)**2,axis=0)));Yp2+=float(np.sum(k*wt*np.sum((a.conj()*cc).real,axis=0)))
  Ypp1+=3*float(np.sum(k*wt*np.sum((bb.conj()*cc).real,axis=0)));Ypp2+=float(np.sum(k*wt*np.sum((a.conj()*t).real,axis=0)))
  Ppp1+=float(np.sum(k*wt*np.sum((a.conj()*Npp).real,axis=0)));Ppp2+=2*float(np.sum(k*wt*np.sum((bb.conj()*Np).real,axis=0)));Ppp3+=float(np.sum(k*wt*np.sum((cc.conj()*N).real,axis=0)))
  App1+=2*float(np.sum(k*k*wt*np.sum(abs(bb)**2,axis=0)));App2+=2*float(np.sum(k*k*wt*np.sum((a.conj()*cc).real,axis=0)))
  ip=np.sum((a.conj()*Np+bb.conj()*N).real,axis=0)*wt
  ipp=np.sum((a.conj()*Npp+2*bb.conj()*Np+cc.conj()*N).real,axis=0)*wt
  ep+=float(np.sum(ip));epp+=float(np.sum(ipp));Pp+=float(np.sum(k*ip));GAp+=float(np.sum(k*k*ip));Ppp+=float(np.sum(k*ipp));GApp+=float(np.sum(k*k*ipp))
  mp=2*np.sum((a.conj()*bb).real,axis=0)*wt
  mpp=2*np.sum(abs(bb)**2+(a.conj()*cc).real,axis=0)*wt
  for j in range(4):momentp[j]+=float(np.sum(k**j*mp));momentpp[j]+=float(np.sum(k**j*mpp))
 Up,Zp,Ap,Bp=momentp;Upp,Zpp,App,Bpp=momentpp
 assert abs(Up+2*C.NU*Z)<1e-7*max(1.,abs(Up)) and abs(Zp-d["Z_prime"])<1e-7*max(1.,abs(Zp)) and abs(Ap-d["A_prime"])<1e-7*max(1.,abs(Ap))
 Gp=Up*A+U*Ap-2*Z*Zp;Fp=Up*B+U*Bp-Zp*A-Z*Ap
 Gpp=Upp*A+2*Up*Ap+U*App-2*Zp**2-2*Z*Zpp
 Fpp=Upp*B+2*Up*Bp+U*Bpp-Zpp*A-2*Zp*Ap-Z*App
 ellp=(Fp-ell*Gp)/G;ellpp=(Fpp-ell*Gpp-2*ellp*Gp)/G;bp=ellp*P+ell*Pp;bpp=ellpp*P+2*ellp*Pp+ell*Ppp
 rp_terms=[-GAp/ellP,GA/ellP*ellp/ell,GA/ellP*Pp/P];rp=sum(rp_terms)
 rpp_terms=[-GApp/ellP,2*GAp*bp/ellP**2,GA*bpp/ellP**2,-2*GA*bp**2/ellP**3];rpp=sum(rpp_terms)
 Y=d["H"];Yp=Yp1+Yp2;Ypp=Ypp1+Ypp2;assert abs(Yp-(Pp-C.NU*Ap))<1e-7*max(1.,abs(Yp)) and abs(Ypp-(Ppp-C.NU*App))<1e-7*max(1.,abs(Ypp))
 assert abs(Ppp-(Ppp1+Ppp2+Ppp3))<1e-7*max(1.,abs(Ppp)) and abs(App-App1-App2)<1e-7*max(1.,abs(App))
 H=Y/(2*Z**2);Hp=Yp/(2*Z**2)-2*Y*Y/Z**3;Hpp=Ypp/(2*Z**2)-6*Y*Yp/Z**3+12*Y**3/Z**4;Jrate=Y**2/Z**3;Jlog=2*Yp/Y-6*Y/Z
 row=dict(Y=Y,Yprime=Yp,Ysecond=Ypp,Yprime_signed=[Yp1,Yp2],Ysecond_signed=[Ypp1,Ypp2],Psecond_signed=[Ppp1,Ppp2,Ppp3],Asecond_signed=[App1,App2],Hnorm=H,Hnorm_prime=Hp,Hnorm_second=Hpp,Hnorm_prime_signed=[Yp/(2*Z**2),-2*Y*Y/Z**3],Hnorm_second_signed=[Ypp/(2*Z**2),-6*Y*Yp/Z**3,12*Y**3/Z**4],Jrate_native=Jrate,Jrate_log_derivative=Jlog,Jrate_prime=Jrate*Jlog,Jrate_log_signed=[2*Yp/Y,-6*Y/Z],Hratio=A/Z**3,epsilon=ee,epsilon_w=e2,first_moments=momentp,second_moments=momentpp,Pprime=Pp,Psecond=Ppp,GAprime=GAp,GAsecond=GApp,ellprime=ellp,ellsecond=ellpp,rprime=rp,rsecond=rpp,rprime_terms=rp_terms,rsecond_terms=rpp_terms,energy_transfer_derivative=ep,energy_transfer_second=epp)
 assert abs(ep)<1e-7*max(1.,abs(Pp),abs(GAp)) and abs(epp)<1e-7*max(1.,abs(Ppp),abs(GApp))
 out.append(row);print("HNORM_THIRD_NATIVE_POINT",json.dumps(row),flush=True)
errs={k:abs(out[0][k]-out[1][k])/max(1.,abs(out[0][k]),abs(out[1][k])) for k in ("Pprime","Psecond","GAprime","GAsecond","ellprime","ellsecond","rprime","rsecond","Yprime","Ysecond","Hnorm_prime","Hnorm_second","Jrate_log_derivative")};assert max(errs.values())<1e-6
result=dict(scope="Exact native Galerkin quadratic differential identities evaluated floating, finite difference dense r'' only numerical; no R3 continuum derivative certificate",source_sha=meta["checkpoint_sha256"],t=meta["row"]["t"],r=-J/ellP,ellP=ellP,J=J,GA=GA,net=d["net"],two_scales=out,relative_differences=errs,dense=dense)
Path("extreme_Hnorm_third_08715.json").write_text(json.dumps(result,indent=2));print("HNORM_THIRD_NATIVE_08715_SUMMARY",json.dumps(dict(result,dense={k:{a:b for a,b in v.items() if a!="rows"} for k,v in dense.items()})),flush=True)
