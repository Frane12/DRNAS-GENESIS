"""Read-only actual terminal native Galerkin second tangent.
Quadratic RHS exact polarization at two dyadic scales, no time evolution,
all retained nonlinear modes and actual Leray projection. Floating numerical
validation, not a continuum derivative certificate.
"""
import json,math
from pathlib import Path
import numpy as np
import compact_evolve_covariance as C
root=Path("parent");term=json.loads(next(root.rglob("terminal.json")).read_text());f=next(root.rglob("state_000005.npz"));meta=json.loads(f.with_suffix(".json").read_text())
assert C.sha(f)==meta["checkpoint_sha256"]=="913d50d1c06362a0a9b1c2e3bee0bfd4243ece0dcf32791af179854617f1829a"
assert term["reason"]=="target" and term["accepted_steps"]==5
g=C.Compact(384,"mapped",1);assert g.budget()["allowed"];u=g.vector("u");v=g.vector("v");p=g.vector("plus");q=g.vector("minus")
g.load(f,u);g.rhs_into(u,v);d=g.diag(u,v)
for key in ("E","Z","A","B","P","P2","C_N","V"):
 assert abs(d[key]-meta["row"][key])<1e-8*max(1.,abs(d[key]))
U=2*d["E"];Z=d["Z"];A=d["A"];B=d["B"];P=d["P"];GA=d["P2"];G=U*A-Z*Z;F=U*B-Z*A;ell=F/G;ellP=ell*P;J=GA-ellP;assert ellP>0
normv=sum(float(np.sum(abs(v[:,sl])**2*g.weight[sl])) for sl in g.chunks())**.5
eps=2.**math.floor(math.log2(.25*math.sqrt(U)/normv))
out=[]
for ee in (eps,eps/2):
 np.copyto(p,u);p+=ee*v;g.rhs_overwrite(p,(u,v,q))
 np.copyto(q,u);q-=ee*v;g.rhs_overwrite(q,(u,v,p))
 Pp=GAp=Bp=energy_derivative=0.
 for sl in g.chunks():
  k=g.q[sl];w=g.weight[sl];a=u[:,sl];b=v[:,sl]
  N=b+C.NU*k*a;Np=(p[:,sl]-q[:,sl])/(2*ee)+C.NU*k*b
  ip=np.sum((a.conj()*Np+b.conj()*N).real,axis=0)*w
  energy_derivative+=float(np.sum(ip));Pp+=float(np.sum(k*ip));GAp+=float(np.sum(k*k*ip))
  Bp+=2*float(np.sum(k**3*np.sum((a.conj()*b).real,axis=0)*w))
 Up=-2*C.NU*Z;Zp=d["Z_prime"];Ap=d["A_prime"];Gp=Up*A+U*Ap-2*Z*Zp;Fp=Up*B+U*Bp-Zp*A-Z*Ap;ellp=(Fp*G-F*Gp)/G**2
 rp_terms=[-GAp/ellP,GA/ellP*ellp/ell,GA/ellP*Pp/P];rp=sum(rp_terms)
 Dterms=[2*GAp/A,-2*GA*Ap/A**2,-6*Pp/Z,6*P*Zp/Z**2,-2*C.NU*Bp/A,2*C.NU*B*Ap/A**2,6*C.NU*Ap/Z,-6*C.NU*A*Zp/Z**2]
 out.append(dict(epsilon=ee,Pprime=Pp,GAprime=GAp,Bprime=Bp,ellprime=ellp,rprime=rp,rprime_terms=rp_terms,Dprime_native=sum(Dterms),Dprime_signed_terms=Dterms,energy_transfer_derivative=energy_derivative))
 assert abs(energy_derivative)<1e-7*max(1.,abs(Pp),abs(GAp))
 print("RELATIVE_SECOND_NATIVE_POINT",json.dumps(out[-1]),flush=True)
errs={k:abs(out[0][k]-out[1][k])/max(1.,abs(out[0][k]),abs(out[1][k])) for k in ("Pprime","GAprime","Bprime","ellprime","rprime","Dprime_native")};assert max(errs.values())<1e-7
result=dict(scope="Exact quadratic Galerkin tangent identity evaluated floating on actual saved field; not R3 continuum derivative",source_sha=meta["checkpoint_sha256"],t=meta["row"]["t"],r=-J/ellP,ellP=ellP,J=J,GA=GA,net=d["net"],two_scales=out,relative_differences=errs)
Path("extreme_relative_second_tangent_08685.json").write_text(json.dumps(result,indent=2));print("RELATIVE_SECOND_NATIVE_08685_SUMMARY",json.dumps(result),flush=True)
