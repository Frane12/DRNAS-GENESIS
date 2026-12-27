#!/usr/bin/env python3
"""Independent sharper exact analytic trapezoid gate from real-part density margin.
No numerical quadrature used; same frozen exact chi_threshold_00 field."""
import argparse,json,math,sys
from fractions import Fraction as Q
from NEMESIS_nonfft_shifted_Euler_interval import exact_setup,ca,cm,cab,rational
sys.set_int_max_str_digits(0)
def density(w,Z):
 out={}
 for k,v in w.items():
  for l,a in w.items():
   t=tuple(k[i]+l[i] for i in range(3));b=out.get(t,(Q(0),Q(0)))
   for x,y in zip(v,a):b=ca(b,cm(x,y))
   out[t]=b
 out={k:(z[0]/Z,z[1]/Z) for k,z in out.items() if z!=(0,0)}
 assert out[(0,0,0)]==(1,0) and all(out[tuple(-x for x in k)]==(z[0],-z[1]) for k,z in out.items())
 return out
def bounds(u,w,Z,A,p,eps):
 rho=density(w,Z);axes=[]
 # Real density nonnegative and mean1, exact max bound as Fourier l1. No positive lower assumed.
 rmax0=sum(cab(v) for v in rho.values());Bmax=Q(1);t=(rmax0+eps)/eps
 while t>1:t/=2;Bmax+=1
 def l1real(mp,order):return sum(cab(v)*sum(abs(x) for x in k)**order for k,vv in mp.items() for v in vv)
 Vmax=(l1real(u,1)*l1real(w,0)+abs(p)*l1real(w,0))**2/Z
 for axis in range(3):
  K=max(abs(k[axis]) for k in rho);eta=Q(1,2*max(K,1))
  while True:
   rr=sum((cab(z)*(eta*abs(k[axis]))**2/(2*(1-(eta*abs(k[axis]))**2)) for k,z in rho.items()),Q(0))
   if rr<=eps/2:break
   eta/=2
  # Optimize rational dyadic radius within next factor two, retaining verified margin.
  lo=eta;hi=min(2*eta,Q(1,max(K,1))*(1-Q(1,1024)))
  for j in range(12):
   t=(lo+hi)/2
   dd=sum((cab(z)*(t*abs(k[axis]))**2/(2*(1-(t*abs(k[axis]))**2)) for k,z in rho.items()),Q(0))
   if dd<=eps/2:lo=t
   else:hi=t
  eta=lo
  margin=sum((cab(z)*(eta*abs(k[axis]))**2/(2*(1-(eta*abs(k[axis]))**2)) for k,z in rho.items()),Q(0));assert margin<=eps/2
  def env(mp,order):
   return sum(cab(v)*sum(abs(x) for x in k)**order/(1-eta*abs(k[axis])) for k,vv in mp.items() for v in vv)
  def rhoenv(order):
   return sum(cab(v)*sum(abs(x) for x in k)**order/(1-eta*abs(k[axis])) for k,v in rho.items())
  W=env(w,0);G=env(u,1);rhoM=rhoenv(0);R=rhoM+eps;inv=Q(2)/eps
  bnd=Q(2);t=R/eps
  while t>1:t/=2;bnd+=1
  vnorm=(G*W+abs(p)*W)**2/Z;direction=2*(W*G*W/Z+abs(p)*rhoM)**2*inv
  axes.append(dict(eta=eta,margin=margin,primitive=dict(B=rhoM*bnd,C0=rhoM+eps*bnd,V0=vnorm,Vb=bnd*vnorm,directional_0=direction)))
 return axes,Bmax,Vmax,rmax0
def tails(axes,N):
 E={}
 for ax in axes:
  x=ax['eta']*N;expL=sum((x**j/math.factorial(j) for j in range(80)),Q(0))
  for k,v in ax['primitive'].items():E[k]=E.get(k,Q(0))+2*v/(expL-1)
 return E
def leaf(axes,Bmax,Vmax,N):
 E=tails(axes,N);return dict(Qsp_center=E['Vb']+E['V0']+Vmax*E['C0'],QKsp_center=E['Vb']+Bmax*E['V0']+Vmax*E['B'],directional=E['directional_0'])
def main():
 ap=argparse.ArgumentParser();ap.add_argument('fixture');ap.add_argument('out');a=ap.parse_args();seed=next(x for x in json.load(open(a.fixture))['fields'] if x['id']=='chi_threshold_00');u,w,U,Z,A,P=exact_setup(seed);axes,Bmax,Vmax,rmax=bounds(u,w,Z,A,P/Z,Q(1,16));tol=Q(1,10**10)/32
 N=1
 while max(leaf(axes,Bmax,Vmax,N).values())>tol:N*=2
 lo=0;hi=N
 while hi-lo>1:
  mid=(lo+hi)//2
  if max(leaf(axes,Bmax,Vmax,mid).values())<=tol:hi=mid
  else:lo=mid
 N=hi
 preview=lambda dic:{k:{'exact':str(v),'float':float(v)} for k,v in dic.items()}
 report=dict(scope='Independent exact sufficient analytic quadrature gate for three active Euler signed leaves only, via real-part even cosh density envelope. This does not certify arithmetic of actual N-grid; original CORE absolute/32 analytic reserve retained. No numerical field evolution.',field_sha=seed['field_sha'],axis=[dict(eta=str(x['eta']),eta_float=float(x['eta']),margin=str(x['margin']),margin_float=float(x['margin'])) for x in axes],rhomax_exact=str(rmax),Bmax=str(Bmax),Vmax=str(Vmax),tolerance=str(tol),N_sufficient=N,at_predecessor=preview(leaf(axes,Bmax,Vmax,N-1)),at_N=preview(leaf(axes,Bmax,Vmax,N)),at_74=preview(leaf(axes,Bmax,Vmax,74)),at_CORE1041=preview(leaf(axes,Bmax,Vmax,1041)))
 json.dump(report,open(a.out,'w'),sort_keys=True);print('REALPART_DENSITY_STRIP_GATE',json.dumps({k:v if k not in ('at_predecessor','at_N','at_74','at_CORE1041') else {j:z['float'] for j,z in v.items()} for k,v in report.items()}),flush=True)
if __name__=='__main__':main()