"""Same original compact RK4; add signed H_ratio and log derivative diagnostics, no solver change."""
import argparse
import compact_evolve_covariance as C
original=C.Compact.diag
def diag(self,u,du,st=None):
 d=original(self,u,du,st)
 U=2*d["E"];Z=d["Z"];A=d["A"];B=d["B"];P=d["P"];GA=d["P2"];m=d["m"];V=d["V"];nu=C.NU
 Up=-2*nu*Z;Zp=d["Z_prime"];Ap=d["A_prime"];mp=d["mprime"];Bp=Ap*(m+V)+A*(mp+d["Vprime"])
 G=U*A-Z*Z;F=U*B-Z*A;Gp=Up*A+U*Ap-2*Z*Zp;Fp=Up*B+U*Bp-Zp*A-Z*Ap
 c=Z/U;cp=(Zp*U-Z*Up)/U**2;Delta=m-c;Dp=mp-cp
 AV=A*V;ZDelta2=Z*Delta**2;AVp=Ap*V+A*d["Vprime"];ZDelta2p=Zp*Delta**2+2*Z*Delta*Dp
 if G>0:ell=F/G;ellp=(Fp*G-F*Gp)/G**2;ellP=ell*P;J=GA-ellP;Gamma=2*G*J
 else:ell=ellp=ellP=J=Gamma=0.
 ok=G>0 and ellP>0
 d.update(U=U,Gram=G,Fpair=F,Gram_prime=Gp,Fpair_prime=Fp,B_prime=Bp,ell=ell,ell_prime=ellp,ellP=ellP,
          GA_over_A=GA/A,orthogonal_J=J,J_over_A=J/A if G>0 else 0.,Gamma=Gamma,
          relative_r_defined=int(ok),relative_r=-J/ellP if ok else 0.,relative_r_undefined_sentinel=int(not ok),
          c=c,Delta=Delta,AV=AV,ZDelta2=ZDelta2,JE=AV+ZDelta2,AV_prime=AVp,ZDelta2_prime=ZDelta2p,JE_prime=AVp+ZDelta2p,
          nu_B_over_A_plus_c=nu*(B/A+c),nu_B_over_A_minus_c=nu*(B/A-c))
 Hratio=A/Z**3
 Dlog=2*GA/A-6*P/Z-2*nu*(B/A-3*A/Z)
 Dmom=Ap/A-3*Zp/Z
 assert abs(Dlog-Dmom)<1e-8*max(1.,abs(Dlog),abs(Dmom))
 d.update(H_ratio=Hratio,D_log_H=Dlog,D_log_H_from_moments=Dmom,H_enstrophy_production_old=d["H"],D_viscous_old=d["D"],D_log_H_signed_nonlinear=2*GA/A-6*P/Z,D_log_H_signed_viscosity=-2*nu*(B/A-3*A/Z))
 Q=A/Z**(5/3);L=Dlog+4*Zp/(3*Z);W=L/Z;bb=B/A;pp=P/Z
 rstar=1-(m/ell)*(5/3+nu*(bb-5*m/3)/pp) if ok and P>0 and ell>0 else 0.
 if ok and P>0 and ell>0:assert abs(L-2*(ell/m)*pp*(rstar+J/ellP))<1e-8*max(1.,abs(L))
 d.update(Q=Q,log_Qprime=L,Qdot=Q*L,W_energy_clock=W,rstar_defined=int(ok and P>0 and ell>0),rstar=rstar,r_minus_rstar=(-J/ellP-rstar) if ok and P>0 and ell>0 else 0.,s_energy_clock_from_energy_numeric=(50.005008-d["E"])/nu)
 return d
C.Compact.diag=diag
if __name__=="__main__":
 p=argparse.ArgumentParser()
 p.add_argument("--anchor",required=True);p.add_argument("--anchor-sha")
 p.add_argument("--out",required=True);p.add_argument("--work",required=True);p.add_argument("--n",type=int,required=True)
 p.add_argument("--dt",type=float,required=True);p.add_argument("--duration",type=float,required=True)
 p.add_argument("--every",type=int,required=True);p.add_argument("--diag-every",type=int,required=True)
 p.add_argument("--gate",type=float,default=5e-5);p.add_argument("--cfl",type=float,default=.2)
 p.add_argument("--workers",type=int,default=1);p.add_argument("--wall-minutes",type=float,default=165)
 C.run(p.parse_args())
