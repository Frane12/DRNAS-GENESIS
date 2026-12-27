#!/usr/bin/env python3
"""Pressure oscillator on same actual P4 degree4 center, independent Poisson material jet and Eulerian tangent.
No PDE integration, no interval-certified physical pressure source."""
import argparse,json,math
import numpy as np
from scipy import fft
from P4_first100_center_orientation_pair_variation import reconstruct,setup,real,curl,cross,mean,NU,EPS

def pressure(d,N,t,row):
 coeff,ks,q,fullk,masks,edges,K,qmax=d
 assert N>6*K, ("pressure material cubic support aliases",N,K)
 uh=sum(coeff[i]*t**i for i in range(5));wh=curl(uh,ks);u=real(uh);w=real(wh)
 def FT(a):return fft.fftn(a,axes=(-3,-2,-1),norm='forward',workers=1)
 mask2=q>4*qmax+1e-9;mask3=q>9*qmax+1e-9
 raw=FT(cross(u,w));assert np.linalg.norm(raw[:,mask2])<1e-9*max(1.,np.linalg.norm(raw));raw[:,mask2]=0.
 dot=sum(ks[i]*raw[i] for i in range(3));dot=np.divide(dot,q,out=np.zeros_like(dot),where=q>0)
 Nh=np.stack([raw[i]-ks[i]*dot for i in range(3)]);Nh[:,0,0,0]=0
 ut=Nh-NU*q*uh;wt=curl(ut,ks);wtp=real(wt)
 G=np.array([[real(1j*ks[j]*uh[i]) for j in range(3)] for i in range(3)])
 Gt=np.array([[real(1j*ks[j]*ut[i]) for j in range(3)] for i in range(3)])
 S=.5*(G+G.swapaxes(0,1))
 dG=np.array([[ [real(-ks[l]*ks[j]*uh[i]) for j in range(3)] for i in range(3)] for l in range(3)])
 dw=np.array([real(1j*ks[l]*wh) for l in range(3)])
 w2=np.sum(w*w,axis=0);Z=mean(w2);Zp=2*mean(np.sum(w*wtp,axis=0));k=Zp/(2*Z);U=mean(np.sum(u*u,axis=0));c=Z/U
 assert abs(Z-row['Z'])<1e-10
 qv=np.einsum('ij...,j...->i...',S,w)
 z_stretch=np.sum(w*qv,axis=0)/Z;dfield=np.sum(dw*dw,axis=(0,1))/Z
 rho=w2/Z;rhot=2*np.sum(w*wtp,axis=0)/Z-rho*Zp/Z;g=z_stretch-NU*dfield-k*rho;r=rho+EPS;b=np.log1p(rho/EPS)
 B=mean(rho*b);Bp=mean((b+rho/r)*rhot);W=b-B
 gr=2*np.einsum('i...,li...->l...',w,dw)/Z;gv=gr/r
 trG2=np.einsum('ij...,ji...->...',G,G)
 ph=FT(trG2);ph[mask2]=0.;ph=np.divide(ph,q,out=np.zeros_like(ph),where=q>0)
 pgrad=np.array([real(1j*ks[l]*ph) for l in range(3)])
 Hp=np.array([[real(-ks[i]*ks[j]*ph) for j in range(3)] for i in range(3)])
 dHp=np.array([[[real(-1j*ks[l]*ks[i]*ks[j]*ph) for j in range(3)] for i in range(3)] for l in range(3)])
 # Eulerian exact pressure jet via time differentiation of Poisson.
 pth=FT(2*np.einsum('ij...,ji...->...',G,Gt));assert np.linalg.norm(pth[mask3])<1e-9*max(1.,np.linalg.norm(pth));pth[mask3]=0.;pth=np.divide(pth,q,out=np.zeros_like(pth),where=q>0)
 Hpt=np.array([[real(-ks[i]*ks[j]*pth) for j in range(3)] for i in range(3)])
 zp=-np.einsum('i...,ij...,j...->...',w,Hp,w)/Z
 zpt=-(2*np.einsum('i...,ij...,j...->...',wtp,Hp,w)+np.einsum('i...,ij...,j...->...',w,Hpt,w))/Z-zp*Zp/Z
 P0=mean(zp);PW=mean(W*zp);P0t=mean(zpt);PWt=mean((rhot/r-Bp)*zp+W*zpt)
 # Independent material Hessian source: Poisson combined commutator before abs.
 # -2tr(G^3)-2tr(G Hp)-2div(S gradp)-2nu sum tr((partial_l G)^2)
 lapu=real(-q*uh)
 Lpieces=dict(cubic=-2*np.einsum('ij...,jl...,li...->...',G,G,G),pressure_Hessian=-4*np.einsum('ij...,ij...->...',S,Hp),
  transport=-np.sum(lapu*pgrad,axis=0),viscous_trace=-2*NU*np.einsum('lij...,lji...->...',dG,dG))
 # -2tr(G Hp)-2div(S gradp)=-4S:Hp-lapu·gradp.
 material={}
 for name,f in Lpieces.items():
  F=FT(f);assert np.linalg.norm(F[mask3])<1e-9*max(1.,np.linalg.norm(F));F[mask3]=0.
  mh=np.divide(F,q,out=np.zeros_like(F),where=q>0)
  Hm=np.array([[real(-ks[i]*ks[j]*mh) for j in range(3)] for i in range(3)])
  material[name]=-np.einsum('i...,ij...,j...->...',w,Hm,w)/Z
 # dG[l,i,j] = partial_l partial_j u_i; desired Hess u_l index i,j = dG[j,l,i].
 material['material_basis_gradient']=np.einsum('l...,i...,jli...,j...->...',pgrad,w,dG,w)/Z
 material['viscous_omega']=2*NU*np.einsum('li...,ij...,lj...->...',dw,Hp,dw)/Z
 material['viscous_pressure_gradient']=4*NU*np.einsum('li...,lij...,j...->...',dw,dHp,w)/Z
 mat=sum(material.values());dp=zp-P0*rho
 dzp=-(2*np.einsum('li...,ij...,j...->l...',dw,Hp,w)+np.einsum('i...,lij...,j...->l...',w,dHp,w))/Z
 ddp=dzp-P0*gr
 JWparts={name:mean(W*f) for name,f in material.items()}
 JWparts['density_covariance']=2*mean(g*dp/r)
 JWparts['diffusive_log_gradient']=NU*mean(dp*np.sum(gv*gv,axis=0))
 JWparts['diffusive_cross']=-2*NU*mean(np.sum(gv*ddp,axis=0))
 C=mean(b*g);P0t_material=mean(mat)-2*k*P0
 PWt_material=sum(JWparts.values())-2*k*PW-2*P0*C
 return dict(p0=P0,pw=PW,p0_t=P0t,pw_t=PWt,p0_t_material=P0t_material,pw_t_material=PWt_material,
  p0_t_error=P0t_material-P0t,pw_t_error=PWt_material-PWt,p0_source_parts={z:mean(f) for z,f in material.items()},JW_source_parts=JWparts)
def reduce(r,p):
 c=r['Z']/r['U'];sp=r['sprime'];chi=r['chi'];xi=r['xi'];xis=r['xi_s'];B=r['B'];X=r['X'];Xs=r['X_s'];B_s=r['Bprime']/sp
 dp=p['p0']/(2*NU**2*c*c);y=p['pw']/(2*NU**2*c*c*B);yp=B*y;V=B*X
 Estar=(r['I']/2+2*r['Db'])/(c*B)
 dp_s=p['p0_t']/(2*NU**2*c*c*sp)-2*(1+chi)*dp
 y_s=p['pw_t']/(2*NU**2*c*c*B*sp)-(2*(1+chi)+B_s/B)*y
 Yp_s=B*y_s+B_s*y;V_s=B*Xs+B_s*X
 RX=r['Kprime']/(2*NU**2*c*c*B)-y
 J0=sum(p['p0_source_parts'].values())/(4*NU**3*c**3)
 JW={z:v/(4*NU**3*c**3*B) for z,v in p['JW_source_parts'].items()};JWs=sum(JW.values())
 Vparts={'pressure':yp,'other_actual':B*RX,'linear':-(1+chi)*V}
 Yparts={'cross':-dp*V,'damping':-(2+3*chi)*yp,'jerk':B*JWs,'retained_F1':dp*B*Estar}
 dy=2+3*chi+B_s/B
 yparts={'jerk':JWs,'damping':-dy*y,'cross':-dp*X,'retained_F1':dp*Estar}
 z=dp+y;zs=dp_s+y_s;H=max(z,0)+X*X/2;Hs=(zs if z>0 else 0)+X*Xs
 aug=r['direct_bridge']+.2*(xis*H+xi*Hs)
 E=(yp*yp+max(dp,0)*V*V)/2
 E_s=yp*Yp_s+(dp_s if dp>0 else 0)*V*V/2+max(dp,0)*V*V_s
 Edamp=(2+3*chi)*yp*yp+(2+2.5*chi)*max(dp,0)*V*V
 Erhs={'jerk':yp*B*JWs,'other':max(dp,0)*V*B*RX,'F1':dp*B*Estar*yp,'negative_mean':max(-dp,0)*V*yp,'J0':(J0 if dp>0 else 0)*V*V/2}
 # Full signed history bracket: equality ∫ξ p̂ X = ∫ξ(p̂ E_*+JW−dy y)+∫ξ_s y−[ξy].
 resp={'signed_demand':xi*dp*X,'F1_demand':xi*dp*Estar,'jerk':xi*JWs,'normalization':-xi*dy*y,'activation':xis*y,'square_X':xi*X*X,'square_pressure':xi*dp*dp}
 return dict(t=r['t'],sprime=sp,p_hat=dp,p_hat_s=dp_s,y=y,y_s=y_s,Yp=yp,Yp_s=Yp_s,V=V,V_s=V_s,Estar=Estar,RX=RX,J0=J0,JW=JWs,pressure_JW_parts=JW,xi=xi,xi_y=xi*y,pressure_net=xi*(dp+y),z=z,z_s=zs,H=H,H_s=Hs,xi_H=xi*H,H_activation=xis*H,H_pressure=xi*(zs if z>0 else 0),H_X=xi*X*Xs,z_B_return=-(B_s/B)*y,z_jerk=J0+JWs,z_drift=-(2+3*chi)*z,z_cross=-dp*X,z_F1=dp*Estar,augmented=aug,E=E,E_s=E_s,Edamp=Edamp,
 pressure_mean_identity_error=dp_s-(J0-(2+3*chi)*dp),y_identity_error=y_s-sum(yparts.values()),V_identity_error=V_s-sum(Vparts.values()),Yp_identity_error=Yp_s-sum(Yparts.values()),E_identity_error=E_s+Edamp-sum(Erhs.values()),V_parts=Vparts,Yp_parts=Yparts,y_parts=yparts,E_rhs=Erhs,cumulative_response=resp,**p)
def main():
 a=argparse.ArgumentParser();a.add_argument('--checkpoint',required=True);a.add_argument('--alpha',required=True);a.add_argument('--out',required=True);a=a.parse_args()
 U,payload,hashes=reconstruct(a.checkpoint);state=json.load(open(a.alpha));assert state['coeff_hashes']==hashes and state['checkpoint_payload']==payload
 out={}
 for Nstr,gr in state['grids'].items():
  N=int(Nstr);d=setup(U,N);rs=[]
  for row in gr['rows']:
   t=row['t'];r=reduce(row,pressure(d,N,t,row));rs.append(r)
   print('P4_PRESSURE_OSC_SAMPLE',N,t,r['p_hat'],r['y'],r['V'],r['y_identity_error'],flush=True)
  tt=np.array([r['t'] for r in rs]);sp=np.array([r['sprime'] for r in rs]);dt=np.diff(tt)
  def tr(x):return dt*(x[:-1]+x[1:])/2
  def summary(v):
   v=np.array(v);f=v*sp
   return dict(signed=float(np.sum(tr(f))),positive=float(np.sum(tr(np.maximum(f,0.)))),negative=float(np.sum(tr(np.minimum(f,0.)))),initial=float(v[0]),last=float(v[-1]),minmax=[float(np.min(v)),float(np.max(v))],max_abs=float(np.max(abs(v))),signed_per_cell=tr(f).tolist())
  integ={k:summary([r[k] for r in rs]) for k in ('p_hat','p_hat_s','y','y_s','z','z_s','H','H_s','xi_H','H_activation','H_pressure','H_X','z_B_return','z_jerk','z_drift','z_cross','z_F1','augmented','Yp','Yp_s','V','V_s','E','E_s','Edamp','pressure_net','p0_t_error','pw_t_error','pressure_mean_identity_error','y_identity_error','V_identity_error','Yp_identity_error','E_identity_error')}
  for grp in ('pressure_JW_parts','V_parts','Yp_parts','y_parts','E_rhs','cumulative_response'):
   for name in rs[0][grp]:integ[grp+'.'+name]=summary([r[grp][name] for r in rs])
  delta=rs[-1]['xi_y']-rs[0]['xi_y'];get=lambda key:integ['cumulative_response.'+key]['signed']
  bracket=get('F1_demand')+get('jerk')+get('normalization')+get('activation')-delta
  integ['response_bracket']=bracket;integ['response_demand']=get('signed_demand');integ['xi_y_endpoint_change']=delta
  integ['response_bracket_error']=bracket-get('signed_demand');integ['cauchy_product']=get('square_X')*get('square_pressure')
  integ['response_bracket_sq']=bracket*bracket
  integ['augmented_endpoint_change']=rs[-1]['xi_H']-rs[0]['xi_H']
  integ['augmented_endpoint_check']=integ['augmented']['signed']-(gr['integrals']['Ibs']['signed']+gr['integrals']['endpoint_storage_change']+.2*integ['augmented_endpoint_change'])
  out[Nstr]=dict(rows=rs,integrals=integ)
  print('P4_PRESSURE_OSC_SUMMARY',N,json.dumps({k:{kk:vv for kk,vv in v.items() if kk!='signed_per_cell'} if isinstance(v,dict) else v for k,v in integ.items()}),flush=True)
 json.dump(dict(scope='Numerical exact original center same 101 endpoints and two grids; direct Eulerian time tangent and independent combined material Poisson source. Signed trapezoids not certified continuum integrals. No causal inference from temporal correlation or fixed uniform bound.',source_hashes=hashes,checkpoint_payload=payload,grids=out),open(a.out,'w'),sort_keys=True)
if __name__=='__main__':main()
