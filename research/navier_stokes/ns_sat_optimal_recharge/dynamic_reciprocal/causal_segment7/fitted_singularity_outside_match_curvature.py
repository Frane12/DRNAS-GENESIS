"""Reproduce actual outside-panel first match and full signed curvature split."""
from fitted_singularity_compatibility_core import *
def shearfield(lam,eps):
 u={}
 for s in (-1,1):
  u[(0,s,0)]=((F(0),F(-s,2)),Z,Z);u[(s,0,0)]=(Z,Z,(F(1,2),F(0)))
  if eps:u[(0,0,s)]=((eps/2,F(0)),Z,Z)
  for t in (-1,1):u[(s,t,0)]=(Z,Z,(F(-s*t,4)*lam,F(0)))
 return u
def generic(u):
 N=conv(u);P=sum(sum(k0*k0 for k0 in k)*normdot(U,getv(N,k)) for k,U in u.items());A2=sum(sum(k0*k0 for k0 in k)**2*normdot(U,U) for k,U in u.items());p=pressure(u);om=curl_fourier(u);S=strain_fourier(u);K=hess_fourier(p);So=matvec_conv(S,om);Ko=matvec_conv(K,om)
 pd=inner(So,So);pp=-inner(om,Ko);pv1=2*inner(lap_vec(om),So);pv2=inner(om,matvec_conv(lap_mat(S),om));assert pv2==0
 dn=2*sum(sum(k0*k0 for k0 in k)**2*normdot(U,getv(N,k)) for k,U in u.items());dv=-2*sum(sum(k0*k0 for k0 in k)**3*normdot(U,U) for k,U in u.items());Z0=inner(om,om);assert P==inner(om,So)
 n=P/A2;H=[P,-P];Hp=[pd+pp,n*(pv1-dn),-n*n*dv];Kp=poly_add(poly_scale(Hp,Z0),poly_scale(poly_mul(H,H),-6));roots=quadratic_roots(Kp)
 vals=[]
 for x in (F(0),F(1,3),F(2,3),F(1)):
  hp,hpp=hsecond(u,n*x);assert hp==polyval(Hp,x);vals.append(hpp)
 d1=vals[1]-vals[0];d2=vals[2]-2*vals[1]+vals[0];d3=vals[3]-3*vals[2]+3*vals[1]-vals[0];Hpp=[vals[0],3*(d1-d2/2+d3/3),9*(d2-d3)/2,27*d3/6];K2=poly_add(poly_scale(Hpp,Z0*Z0),poly_scale(poly_mul(poly_mul(H,H),H),-60))
 return dict(P=P,Z0=Z0,A2=A2,nu_critical=n,pdef=pd,ppress=pp,pvisc1=pv1,dnonlin=dn,dvisc=dv,H_poly=H,Hp_poly=Hp,Hpp_poly=Hpp,K_poly=Kp,K2_poly=K2,gcd=gcd_poly(Kp,K2),roots=[dict(x=(lo,hi),nu=(lo*n,hi*n),K2=interval_poly(K2,lo,hi)) for lo,hi in roots])
def curvature():
 abc=(0,-1,1,-1);h=1;nu=F(1,46750);u,N,P,A2=shape(abc,h);p=pressure(u);w=flow_tangent(u,N,p,nu);pt=pressure_t(u,w);Nt=tangent_conv(u,w)
 om=curl_fourier(u);omt=curl_fourier(w);S=strain_fourier(u);St=strain_fourier(w);K=hess_fourier(p);Kt=hess_fourier(pt);So=matvec_conv(S,om);Sto=matvec_conv(St,om);Somt=matvec_conv(S,omt);Ko=matvec_conv(K,om);Kto=matvec_conv(Kt,om);lS=lap_mat(S);lSt=lap_mat(St)
 a=2*inner(So,Sto);b=2*inner(So,Somt);c=-2*inner(omt,Ko);d=-inner(om,Kto);e=2*nu*inner(lap_vec(omt),So);f=2*nu*inner(lap_vec(om),Sto);g=2*nu*inner(lap_vec(om),Somt);h0=2*nu*inner(omt,matvec_conv(lS,om));i=nu*inner(om,matvec_conv(lSt,om));assert h0+i==0
 j=2*nu*sum(sum(k0*k0 for k0 in k)**2*normdot(W,getv(N,k)) for k,W in w.items());k0=2*nu*sum(sum(k0*k0 for k0 in k)**2*normdot(U,getv(Nt,k)) for k,U in u.items());l=-4*nu*nu*sum(sum(k0*k0 for k0 in k)**3*normdot(U,getv(w,k)) for k,U in u.items());Hpp=a+b+c+d+e+f+g+h0+i-j-k0-l
 assert Hpp==F(-4904137042874797,1839150843750000)
 return dict(def_St=a,def_omega_t=b,pressure_omega_t=c,pressure_Kt=d,visc_Delta_omega_t=e,visc_St=f,visc_omega_t=g,mixed_omega_t=h0,mixed_St=i,Dnonlin_w=j,Dnonlin_Nt=k0,Dvisc=l,Hpp=Hpp)
def main():
 for eps in (F(0),F(1,1000),F(1,100),F(1,10)):
  r=generic(shearfield(F(7,4),eps));assert len(r['roots'])==1 and r['roots'][0]['K2'][1]<0 and r['gcd']==[F(1)]
  print('SHEAR',str(eps),json.dumps(portable(r)))
 print('CURVATURE',json.dumps(portable(curvature())))
if __name__=='__main__':main()
