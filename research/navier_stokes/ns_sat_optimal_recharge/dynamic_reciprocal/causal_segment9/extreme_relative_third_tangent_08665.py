"""Read-only native quadratic Galerkin third jet; no physical evolution.
Exact differential identities evaluated floating at two dyadic scales.
"""
import json,math
from pathlib import Path
import numpy as np
import compact_evolve_covariance as C
gated=json.loads(next(Path("gate").rglob("matched_signed_08665.json")).read_text());assert gated["ready"]
dense={}
for tag,rows in gated["rows"].items():
 assert len(rows)>=3
 rr=[]
 for i,x in enumerate(rows):
  n=len(rows);j=min(max(i,1),n-2);a,b,c=rows[j-1:j+2]
  h1=b["t"]-a["t"];h2=c["t"]-b["t"];assert abs(h1-h2)<1e-13
  curv=2*((c["r"]-b["r"])/h2-(b["r"]-a["r"])/h1)/(h1+h2)
  rr.append(dict(t=x["t"],r=x["r"],rprime_secant=x["r_secant"],rsecond_finite_difference=curv,span=[a["t"],c["t"]]))
 dense[tag]=dict(rows=rr,minimum=min(x["rsecond_finite_difference"] for x in rr),maximum=max(x["rsecond_finite_difference"] for x in rr),all_positive=all(x["rsecond_finite_difference"]>0 for x in rr),P_nonpositive=sum(x["P"]<=0 for x in rows))
root=Path("parent");term=json.loads(next(root.rglob("terminal.json")).read_text());f=next(root.rglob("state_000015.npz"));meta=json.loads(f.with_suffix(".json").read_text())
assert C.sha(f)==meta["checkpoint_sha256"]=="600f8c215a0f4e2ff356b1bf523edb0e045b765c97b0db0cdadd05ebfcad37de" and term["reason"]=="target" and term["accepted_steps"]==15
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
 Pp=GAp=Ppp=GApp=ep= epp=0.;momentp=[0.]*4;momentpp=[0.]*4
 for sl in g.chunks():
  k=g.q[sl];wt=g.weight[sl];a=u[:,sl];bb=v[:,sl];cc=w[:,sl]
  t=(p[:,sl]-q[:,sl])/(2*e2)+bq[:,sl]
  N=bb+C.NU*k*a;Np=cc+C.NU*k*bb;Npp=t+C.NU*k*cc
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
 row=dict(epsilon=ee,epsilon_w=e2,first_moments=momentp,second_moments=momentpp,Pprime=Pp,Psecond=Ppp,GAprime=GAp,GAsecond=GApp,ellprime=ellp,ellsecond=ellpp,rprime=rp,rsecond=rpp,rprime_terms=rp_terms,rsecond_terms=rpp_terms,energy_transfer_derivative=ep,energy_transfer_second=epp)
 assert abs(ep)<1e-7*max(1.,abs(Pp),abs(GAp)) and abs(epp)<1e-7*max(1.,abs(Ppp),abs(GApp))
 out.append(row);print("RELATIVE_THIRD_NATIVE_POINT",json.dumps(row),flush=True)
errs={k:abs(out[0][k]-out[1][k])/max(1.,abs(out[0][k]),abs(out[1][k])) for k in ("Pprime","Psecond","GAprime","GAsecond","ellprime","ellsecond","rprime","rsecond")};assert max(errs.values())<1e-6
result=dict(scope="Exact native Galerkin quadratic differential identities evaluated floating, finite difference dense r'' only numerical; no R3 continuum derivative certificate",source_sha=meta["checkpoint_sha256"],t=meta["row"]["t"],r=-J/ellP,ellP=ellP,J=J,GA=GA,net=d["net"],two_scales=out,relative_differences=errs,dense=dense)
Path("extreme_relative_third_tangent.json").write_text(json.dumps(result,indent=2));print("RELATIVE_THIRD_NATIVE_SUMMARY",json.dumps(dict(result,dense={k:{a:b for a,b in v.items() if a!="rows"} for k,v in dense.items()})),flush=True)
