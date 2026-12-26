"""Reproduce the two genuine continuous-viscosity accelerating pressure witnesses."""
from anisotropic_pressure_gradient_core import *
def main():
 for abc,h,nmax,x,y in [((-1,-1,-1,-1),-1,F(8,219),(0,1,0),(0,0,0)),((0,-1,1,-1),1,F(4,187),(1,0,1),(0,0,0))]:
  rr=[]
  for v in (F(0),F(1,2),F(1)):
   CACHE.clear();u,N,P,A2=shape(abc,h);p=pressure(u);nu=nmax*v;assert P/A2==nmax
   r=row(abc,h,P,A2,nu,x,y,material_endpoint(u,p,x,nu),material_endpoint(u,p,y,nu));rr.append(second(u,N,p,nu,x,y,r))
  result={}
  for key in ('pressure','self_prod','Gamma_prime','pressure_prime','self_prime','Gamma_second','Hprime'):
   q=[r[key] for r in rr];bs=[q[0],2*q[1]-(q[0]+q[2])/2,q[2]];assert min(bs)>0;result[key]=bs
  print('BERN',json.dumps(portable(dict(abc=abc,h=h,nu_critical=nmax,x=x,y=y,coeff=result))))
if __name__=='__main__':main()
