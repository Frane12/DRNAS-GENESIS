#!/usr/bin/env python3
"""Read-only exact quadratic native Galerkin directional derivative at accepted saved endpoint.
Two algebraically exact dyadic polarizations, evaluated independently in floating FFTs.
No time evolution, no finite-difference trajectory derivative, no continuum certification.
"""
import json,math,argparse,shutil
from pathlib import Path
import numpy as np
import compact_continue_relative_clock as RC
C=RC.C;NU=C.NU;Z0=1348.250064;T=.08925
def close(a,b,tol=2e-8):
 assert abs(a-b)<=tol*max(1.,abs(a),abs(b)),(a,b)
def point(root,gate,tag,sha,step,n,work):
 g0=json.loads(next(Path(gate).rglob("matched_local_signed_08925.json")).read_text())
 assert g0["ready"] and abs(g0["anchor_time"]-T)<1e-13
 s=g0["summary"][tag];assert s["terminal_sha"]==sha and s["steps"]==step and s["n"]==n
 term=json.loads(next(Path(root).rglob("terminal.json")).read_text())
 f=next(Path(root).rglob(f"state_{step:06d}.npz"));meta=json.loads(f.with_suffix(".json").read_text())
 assert C.sha(f)==meta["checkpoint_sha256"]==sha and term["reason"]=="target" and term["accepted_steps"]==step
 assert abs(meta["row"]["t"]-T)<1e-13
 g=C.Compact(n,work,1);budget=g.budget()
 # The prior budget includes 3 vectors in work disk plus 3 output-vector allowance.
 # This audit uses 4 work vectors and no output field, within that six-vector budget.
 assert budget["allowed"] and shutil.disk_usage(work).free>=budget["required_initial_free_disk_bytes"],budget
 u=g.vector("u");v=g.vector("v");p=g.vector("plus");q=g.vector("minus")
 g.load(f,u);g.rhs_into(u,v,(p,q));d=g.diag(u,v)
 for k in ("E","Z","A","B","P","P2","C_N","V","A_prime","Z_prime","B_prime","JE","JE_prime"):
  close(d[k],meta["row"][k])
 U=2*d["E"];Z=d["Z"];A=d["A"];B=d["B"];P=d["P"];GA=d["P2"];j=d["JE"]/A;c=Z/U;m=A/Z
 Up=-2*NU*Z;Ap=d["A_prime"];Zp=d["Z_prime"];Bp=d["B_prime"];jp=d["JE_prime"]/A-j*Ap/A;cp=Zp/U-c*Up/U;mp=Ap/Z-m*Zp/Z
 close(jp,Bp/A-B*Ap/A**2-2*cp+2*c*cp/m-c*c*mp/m**2)
 W=2*GA/(A*Z)-2*NU*B/(A*Z)-(10/3)*P/Z**2+(10/3)*NU*A/Z**2
 WJ=W+2*NU*(j-c)/Z;nsource=GA/A-NU*c*(3-c/m)
 close(W,d["W_energy_clock"]);close(W,s["last"]["W"]);close(WJ,s["last"]["W_J"])
 normv=math.sqrt(sum(float(np.sum(abs(v[:,sl])**2*g.weight[sl])) for sl in g.chunks()))
 assert normv>0
 eps=2.**math.floor(math.log2(.25*math.sqrt(U)/normv))
 out=[]
 for ee in (eps,eps/2):
  # F is exactly quadratic-linear on the native Galerkin modes. For v=F(u),
  # DF(u)v = [F(u+ee*v)-F(u-ee*v)]/(2ee) identically in exact arithmetic.
  # The added νLv removes linear viscosity to recover DN(u)v.
  np.copyto(p,u);p+=ee*v;g.rhs_overwrite(p,(u,v,q))
  np.copyto(q,u);q-=ee*v;g.rhs_overwrite(q,(u,v,p))
  Pparts=[0.,0.];GAparts=[0.,0.];energy_parts=[0.,0.];Bpprobe=0.
  for sl in g.chunks():
   k=g.q[sl];wt=g.weight[sl];a=u[:,sl];b=v[:,sl]
   N=b+NU*k*a;Np=(p[:,sl]-q[:,sl])/(2*ee)+NU*k*b
   ips=[np.sum((a.conj()*Np).real,axis=0)*wt,np.sum((b.conj()*N).real,axis=0)*wt]
   for i,ip in enumerate(ips):
    energy_parts[i]+=float(np.sum(ip));Pparts[i]+=float(np.sum(k*ip));GAparts[i]+=float(np.sum(k*k*ip))
   Bpprobe+=2*float(np.sum(k**3*np.sum((a.conj()*b).real,axis=0)*wt))
  Pp=sum(Pparts);GAp=sum(GAparts);close(Bpprobe,Bp)
  assert abs(sum(energy_parts))<1e-7*max(1.,abs(Pp),abs(GAp))
  WD=[
    2*GAp/(A*Z),-2*GA*Ap/(A*A*Z),-2*GA*Zp/(A*Z*Z),
    -2*NU*Bp/(A*Z),2*NU*B*Ap/(A*A*Z),2*NU*B*Zp/(A*Z*Z),
    -(10/3)*Pp/Z**2,(20/3)*P*Zp/Z**3,(10/3)*NU*Ap/Z**2,-(20/3)*NU*A*Zp/Z**3]
  Wdot=math.fsum(WD);WJD=WD+[2*NU*jp/Z,-2*NU*j*Zp/Z**2,-2*NU*cp/Z,2*NU*c*Zp/Z**2];WJdot=math.fsum(WJD)
  nd=[GAp/A,-GA*Ap/A**2,-3*NU*cp,2*NU*c*cp/m,-NU*c*c*mp/m**2];np_=math.fsum(nd);Zpp=2*(Pp-NU*Ap)
  close(np_-NU*jp,GAp/A-GA*Ap/A**2-NU*(Bp/A-B*Ap/A**2+cp))
  close(Zp*WJ+Z*WJdot,2*np_-(5/3)*(Zpp/Z-Zp**2/Z**2))
  WJcancel=[2*np_/Z,-(5/3)*Zpp/Z**2,(5/3)*Zp**2/Z**3,-WJ*Zp/Z]
  close(WJdot,math.fsum(WJcancel))
  # Independent λ'=d²(log Q)/dt² from log moments.
  App=2*(GAp-NU*Bp);lam=Ap/A-(5/3)*Zp/Z
  lamp=App/A-Ap**2/A**2-(5/3)*(Zpp/Z-Zp**2/Z**2)
  close(Wdot,lamp/Z-lam*Zp/Z**2)
  out.append(dict(epsilon=ee,Pprime=Pp,GAprime=GAp,Pprime_signed_Nprime_u_and_N_v=Pparts,GAprime_signed_Nprime_u_and_N_v=GAparts,energy_transfer_derivative_parts=energy_parts,energy_transfer_derivative=sum(energy_parts),Bprime_probe=Bpprobe,Wdot=Wdot,WJdot=WJdot,dW_ds=Wdot/Z,dWJ_ds=WJdot/Z,Wdot_signed=WD,WJdot_signed=WJD,WJdot_Bprime_cancelled_terms=WJcancel,nprime=np_,nprime_signed=nd,jprime=jp,Zsecond=Zpp,Asecond=App))
  print("WEIGHTED_ENDPOINT_TANGENT_SCALE",json.dumps(out[-1],allow_nan=False),flush=True)
 keys=("Pprime","GAprime","Wdot","WJdot","dW_ds","dWJ_ds","nprime","Bprime_probe","Zsecond","Asecond")
 diff={k:abs(out[0][k]-out[1][k])/max(1.,abs(out[0][k]),abs(out[1][k])) for k in keys}
 assert max(diff.values())<1e-7,diff
 return dict(scope="Read-only actual native snapshot, exact quadratic Galerkin differential identity evaluated floating on two dyadic scales; NO trajectory approximation or continuum derivative certificate.",tag=tag,N=n,source_sha=sha,t=T,original_Z0=Z0,X_sampled=s["last"]["X_sampled"],K_sampled=s["last"]["K_sampled_upper"],P=P,GA=GA,W=W,WJ=WJ,n=nsource,j=j,two_scales=out,relative_diff=diff,budget=budget,status="PASS_NATIVE_FLOAT")
def main():
 ap=argparse.ArgumentParser()
 for k in ("root","gate","tag","sha","work","out"):ap.add_argument("--"+k,required=True)
 ap.add_argument("--step",type=int,required=True);ap.add_argument("--n",type=int,required=True)
 a=ap.parse_args();d=point(a.root,a.gate,a.tag,a.sha,a.step,a.n,a.work)
 Path(a.out).write_text(json.dumps(d,indent=2,allow_nan=False));print("WEIGHTED_ENDPOINT_TANGENT_RESULT",json.dumps(d,allow_nan=False),flush=True)
if __name__=="__main__":main()
