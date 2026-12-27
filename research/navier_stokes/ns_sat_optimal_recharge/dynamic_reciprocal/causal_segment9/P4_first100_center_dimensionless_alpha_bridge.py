#!/usr/bin/env python3
"""Numerical exact-center dimensionless alpha bridge, signed full physical source.
Original degree4 center replay only, all 101 endpoints, tangent not PDE integration."""
import argparse,json,math
import numpy as np
from scipy import fft
from P4_first100_center_orientation_pair_variation import reconstruct,setup,real,curl,cross,mean,NU,EPS

def sample(d,N,t):
 coeff,ks,q,fullk,masks,edges,K,qmax=d
 uh=sum(coeff[i]*t**i for i in range(5)); wh=curl(uh,ks);u=real(uh);w=real(wh)
 raw=fft.fftn(cross(u,w),axes=(-3,-2,-1),norm='forward',workers=1)
 mask=q>4*qmax+1e-9;tail=float(np.sum(abs(raw[:,mask])**2));assert math.sqrt(tail/max(float(np.sum(abs(raw)**2)),1e-300))<1e-9;raw[:,mask]=0.
 dot=sum(ks[i]*raw[i] for i in range(3));dot=np.divide(dot,q,out=np.zeros_like(dot),where=q>0)
 Nh=np.stack([raw[i]-ks[i]*dot for i in range(3)]);Nh[:,0,0,0]=0
 ut=Nh-NU*q*uh;wt=curl(ut,ks);wtp=real(wt);utp=real(ut)
 G=np.array([[real(1j*ks[j]*uh[i]) for j in range(3)] for i in range(3)])
 Gt=np.array([[real(1j*ks[j]*ut[i]) for j in range(3)] for i in range(3)])
 S=.5*(G+G.swapaxes(0,1));St=.5*(Gt+Gt.swapaxes(0,1))
 dw=np.array([[real(1j*ks[j]*wh[i]) for i in range(3)] for j in range(3)])
 dwt=np.array([[real(1j*ks[j]*wt[i]) for i in range(3)] for j in range(3)])
 ddw=np.array([[real(-ks[j]*ks[l]*wh) for l in range(3)] for j in range(3)])
 ddu=np.array([[real(-ks[j]*ks[l]*uh) for l in range(3)] for j in range(3)])
 w2=np.sum(w*w,axis=0);w2t=2*np.sum(w*wtp,axis=0);Z=mean(w2);Zp=mean(w2t)
 U=mean(np.sum(u*u,axis=0));Up=2*mean(np.sum(u*utp,axis=0));assert abs(Up+2*NU*Z)<1e-9
 A=mean(np.sum(dw*dw,axis=(0,1)));Ap=2*mean(np.sum(dw*dwt,axis=(0,1)))
 qv=np.einsum('ij...,j...->i...',S,w)
 qvt=np.einsum('ij...,j...->i...',St,w)+np.einsum('ij...,j...->i...',S,wtp)
 pfield=np.sum(w*qv,axis=0);pfieldt=np.sum(wtp*qv+w*qvt,axis=0)
 P=mean(pfield);Pp=mean(pfieldt);Y=P-NU*A;Yp=Pp-NU*Ap
 assert abs(Zp-2*Y)<1e-9
 c=Z/U;k=Y/Z;kp=Yp/Z-k*Zp/Z;cp=c*(Zp/Z-Up/U);chi=k/(NU*c);chip=(kp-k*cp/c)/(NU*c)
 sp=2*NU*c;xi=(chi-1)/chi if chi>1 else 0.;xis=chip/(chi*chi*sp) if chi>1 else 0.
 Talpha=Yp-4*Y*Y/Z;Ibs=xi*Talpha/(2*NU**2*c*c*Z);assert abs(Ibs-(xi*chip/sp+max(chi-1,0)))<1e-8*max(1.,abs(Ibs))
 rho=w2/Z;rhot=w2t/Z-rho*Zp/Z;r=rho+EPS;b=np.log1p(rho/EPS);bt=rhot/r;B=mean(rho*b);Bp=mean((b+rho/r)*rhot)
 j=pfield/Z;jt=pfieldt/Z-j*Zp/Z;dfield=np.sum(dw*dw,axis=(0,1))/Z;dtfield=2*np.sum(dw*dwt,axis=(0,1))/Z-dfield*Zp/Z
 h=j-k*rho;ht=jt-kp*rho-k*rhot;g=h-NU*dfield
 gr=2*np.einsum('i...,ji...->j...',w,dw)/Z
 grt=2*(np.einsum('i...,ji...->j...',wtp,dw)+np.einsum('i...,ji...->j...',w,dwt))/Z-gr*Zp/Z
 Hr=2*(np.einsum('ji...,li...->jl...',dw,dw)+np.einsum('i...,jli...->jl...',w,ddw))/Z
 gv=gr/r;Hv=Hr/r-np.einsum('j...,l...->jl...',gr,gr)/(r*r)
 I=mean(np.sum(gr*gr,axis=0)/r);It=mean(2*np.sum(gr*grt,axis=0)/r-np.sum(gr*gr,axis=0)*rhot/(r*r));I0=mean(np.sum(gv*gv,axis=0))
 Db=mean(b*dfield);Dbt=mean(bt*dfield+b*dtfield);bh=mean(b*h);bht=mean(bt*h+b*ht)
 stockK=bh+NU*Db+NU*I/2;Kt=bht+NU*Dbt+NU*It/2
 LB=-2*NU*I-4*NU*Db+2*mean(g*rho/r)-NU*EPS*I0
 Lstar=LB/(sp*B);X=stockK/(NU*c*B);Dstar=(Db+I/2)/(c*B)
 Berr=Bp-(2*stockK+LB)
 a0=1/(NU*c*B);Xs=a0*Kt/sp-X*(cp/c+Bp/B)/sp
 # independent signed pressure and transformed local R_b
 trG2=np.einsum('ij...,ji...->...',G,G)
 ph=fft.fftn(trG2,norm='forward',workers=1);ph[mask]=0.;ph=np.divide(ph,q,out=np.zeros_like(ph),where=q>0)
 Hp=np.array([[real(-ks[i]*ks[j]*ph) for j in range(3)] for i in range(3)])
 zp=-np.einsum('i...,ij...,j...->...',w,Hp,w)/Z
 p0=mean(zp);pw=mean((b-B)*zp)
 mixeddiv=2*NU*np.einsum('lji...,lj...->i...',ddu,dw) # ddu[l,j,i]=partial_l partial_j u_i
 # dw[l,j]=partial_l omega_j
 z_mixed=-np.sum(w*mixeddiv,axis=0)/Z
 strain=np.einsum('ji...,li...,lj...->...',dw,dw,G)/Z
 hdw=np.sum(ddw*ddw,axis=(0,1,2))/Z
 gd=2*np.einsum('li...,jli...->j...',dw,ddw)/Z
 Rterms=dict(pressure=mean(b*zp),q2=mean(b*np.sum(qv*qv,axis=0)/Z),mixed_div=mean(b*z_mixed),
   strain=-2*NU*mean(b*strain),mean_drift=-4*k*mean(b*j),h2=2*mean(h*h/r),
   fisher_strain=-NU*mean(r*np.einsum('i...,ij...,j...->...',gv,S,gv)),
   hess_omega=-2*NU**2*mean(b*hdw),hess_v=-NU**2*mean(r*np.sum(Hv*Hv,axis=(0,1))),
   grad_d_cross=-4*NU**2*mean(np.sum(gv*gd,axis=0)),d_gradv=2*NU**2*mean(dfield*np.sum(gv*gv,axis=0)),d2=-2*NU**2*mean(dfield*dfield/r))
 Rb=sum(Rterms.values())
 trans={z:xi*a0/sp*v for z,v in Rterms.items()}
 ret=dict(linear=-xi*(1+chi)*X,quadratic=-xi*X*X,centering=-xi*Lstar*X,activation=xis*X)
 bridge=sum(trans.values())+sum(ret.values());direct=Ibs+xi*Xs+xis*X
 meanblock=-xi*X*X-xi*(1+3*chi)*X-2*xi*chi*chi+2*xi*chi*Dstar+(xis-xi*Lstar)*X
 errMean=meanblock-(trans['mean_drift']+sum(ret.values()))
 return dict(t=t,U=U,Z=Z,Y=Y,Yprime=Yp,chi=chi,xi=xi,xi_s=xis,B=B,Bprime=Bp,L_B=LB,L_star=Lstar,K=stockK,Kprime=Kt,X=X,X_s=Xs,Dstar=Dstar,I=I,Db=Db,Dbprime=Dbt,Iprime=It,bh=bh,B_identity_residual=Berr,mean_block=meanblock,mean_identity_residual=errMean,
  Ibs=Ibs,sprime=sp,p0=p0,pw=pw,Ibs_pressure=xi*p0/(2*NU**2*c*c),Xs_pressure=pw/(2*NU**2*c*c*B),Kprime_pressure=pw,
  source_Rb=Rb,transformed_Rb=trans,return_terms=ret,bridge=bridge,direct_bridge=direct,bridge_residual=bridge-direct,
  normalization_units_residual=Xs-(a0*Kt/sp-(1+chi)*X-X*X-Lstar*X),R_b_matching_residual=xi*a0*Rb/sp-(Ibs+xi*a0*Kt/sp),F1_diagnostic_Q=NU*Db+NU*I/2)

def integrate(rows):
 t=np.array([r['t'] for r in rows]);dt=np.diff(t);sp=np.array([r['sprime'] for r in rows]);out={}
 keys=['Ibs','Ibs_pressure','Xs_pressure','bridge','direct_bridge','bridge_residual','B_identity_residual','mean_identity_residual','normalization_units_residual','R_b_matching_residual','mean_block']
 data={k:np.array([r[k] for r in rows]) for k in keys}
 for group in ('transformed_Rb','return_terms'):
  for k in rows[0][group]:data[group+'.'+k]=np.array([r[group][k] for r in rows])
 for k,v in data.items():
  f=v*sp;tr=lambda x:dt*(x[:-1]+x[1:])/2
  out[k]=dict(signed=float(np.sum(tr(f))),positive=float(np.sum(tr(np.maximum(f,0.)))),negative=float(np.sum(tr(np.minimum(f,0.)))),minmax=[float(np.min(v)),float(np.max(v))],max_abs=float(np.max(abs(v))),signed_per_cell=tr(f).tolist())
 out['endpoint_storage_change']=rows[-1]['xi']*rows[-1]['X']-rows[0]['xi']*rows[0]['X']
 out['endpoint_bridge_residual']=out['bridge']['signed']-out['Ibs']['signed']-out['endpoint_storage_change']
 for k in ['X','K','B','chi','xi','Dstar','I','Db','F1_diagnostic_Q','L_star','p0','pw']:
  x=[r[k] for r in rows];out[k]={'initial':x[0],'last':x[-1],'minmax':[min(x),max(x)]}
 return out
def main():
 p=argparse.ArgumentParser();p.add_argument('--checkpoint',required=True);p.add_argument('--out',required=True);p.add_argument('--grids',nargs='+',type=int,default=[32,48]);p.add_argument('--stride',type=int,default=1);a=p.parse_args()
 U,payload,hashes=reconstruct(a.checkpoint);allgrids={}
 for N in a.grids:
  d=setup(U,N);rs=[]
  for i in range(0,101,a.stride):
   r=sample(d,N,i/10000.);rs.append(r)
   print('P4_ALPHA_X_SAMPLE',N,i,r['chi'],r['X'],r['Ibs'],r['bridge_residual'],flush=True)
  z=integrate(rs);allgrids[str(N)]={'rows':rs,'integrals':z}
  print('P4_ALPHA_X_SUMMARY',N,json.dumps({k:{kk:vv for kk,vv in v.items() if kk!='signed_per_cell'} if isinstance(v,dict) else v for k,v in z.items()}),flush=True)
 json.dump(dict(scope='Numerical exact hash-verified degree4 original P4 center tangent on first100 only. No PDE restart, no interval-certified physical split, no continuous TV or .2220 extrapolation. Signed physical R_b independently reconstructed, pressure and derivative-measure mismatch retained. Fixed b=1 threshold and epsilon=1 density regularization. Integrals approximated with physical dt and s-prime.',coeff_hashes=hashes,checkpoint_payload=payload,grids=allgrids),open(a.out,'w'),sort_keys=True)
if __name__=='__main__':main()
