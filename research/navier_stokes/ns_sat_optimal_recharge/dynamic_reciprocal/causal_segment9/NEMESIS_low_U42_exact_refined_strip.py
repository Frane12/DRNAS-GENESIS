#!/usr/bin/env python3
"""Targeted exact low_U_42 strip refinement near fixed cap; analytical only."""
import argparse,json,math,sys
from fractions import Fraction as Q
from NEMESIS_nonfft_shifted_Euler_interval import exact_setup,ca,cm,cab
from NEMESIS_sharp_realpart_density_strip_gate import density
from NEMESIS_anisotropic_exact_strip_remaining255 import centered_polynomials,grouped,exp_upper,log2ceil,choose,total_cost,TOL,CAP,EPS,ZERO,ksum,cscale
sys.set_int_max_str_digits(0)
def square_scalar(mp):
 out={}
 items=list(mp.items())
 for i,(k,a) in enumerate(items):
  for j in range(i,len(items)):
   l,b=items[j];t=ksum(k,l);x=cm(a,b)
   if j!=i:x=cscale(x,2)
   out[t]=ca(out.get(t,ZERO),x)
 return {k:x for k,x in out.items() if x!=ZERO}
def square_vector(mp,Z):
 out={}
 for i in range(3):
  a=square_scalar({k:v[i] for k,v in mp.items() if v[i]!=ZERO})
  for k,x in a.items():out[k]=ca(out.get(k,ZERO),cscale(x,1/Z))
 return {k:x for k,x in out.items() if x!=ZERO}
def cosh_upper_minus1(t):
 assert 0<=t<=4
 # Sum n=1..8 plus geometric tail from n=9, subsequent term ratios <= t²/(19*20).
 return sum((t**(2*n)/math.factorial(2*n) for n in range(1,9)),Q(0))+t**18/math.factorial(18)/(1-t*t/(19*20))
def axes(u,rho,vnorm,d2,V0):
 options=[]
 for j in range(3):
  kr=max(abs(k[j]) for k in rho);ku=max(abs(k[j]) for k in u);kv=max((abs(k[j]) for k in vnorm),default=0);kd=max((abs(k[j]) for k in d2),default=0)
  nmin=max(1,6*ku+1,kv+1,kd+1)
  if kr==0:
   options.append([dict(exact_poly=True,nmin=nmin,eta=Q(0),kappa=Q(1),margin=Q(0),C=[Q(0)]*3)]);continue
  rr=grouped(rho,j);vv=grouped(vnorm,j);dd=grouped(d2,j);kall=max(kr,kv,kd,1);upper=min(Q(4,kr),Q(8,kall))
  opts=[]
  for kap in [Q(1,128),Q(1,64)]+[Q(i,32) for i in range(1,31)]:
   target=(1-kap)*EPS
   def variation(eta):return sum((a*cosh_upper_minus1(eta*h) for h,a in rr.items()),Q(0))
   lo=Q(0);hi=upper
   if variation(hi)<=target:lo=hi
   else:
    for s in range(16):
     mid=(lo+hi)/2
     if variation(mid)<=target:lo=mid
     else:hi=mid
   eta=lo
   if eta==0:continue
   margin=variation(eta);assert margin<=target;em={h:exp_upper(eta*h) for h in set(rr)|set(vv)|set(dd)}
   R=sum((a*em[h] for h,a in rr.items()),Q(0));V=sum((a*em[h] for h,a in vv.items()),Q(0));D=sum((a*em[h] for h,a in dd.items()),Q(0))
   bnd=Q(2+max(log2ceil(1/kap),log2ceil((R+EPS)/EPS)))
   # Vnorm and d_j² exact Fourier polynomials, cancellation before envelope.
   Vb=V*bnd;C=[2*(Vb+V0*EPS*bnd),2*(Vb+V0*R*bnd),4*D/(kap*EPS)]
   opts.append(dict(exact_poly=False,nmin=nmin,eta=eta,kappa=kap,margin=margin,C=C))
  assert opts;options.append(opts)
 return options
def main():
 ap=argparse.ArgumentParser();ap.add_argument('fixture');ap.add_argument('out');a=ap.parse_args();f=next(x for x in json.load(open(a.fixture))['fields'] if x['id']=='low_U_42');u,w,U,Z,A,P=exact_setup(f);rho=density(w,Z);vs,dj,V0=centered_polynomials(u,w,Z,P);vnorm=square_vector(vs,Z);d2=square_scalar(dj);assert vnorm.get((0,0,0),ZERO)==(V0,0)
 options=axes(u,rho,vnorm,d2,V0);results={}
 for label,active in [('joint',[0,1,2]),('Qsp_only',[0,2]),('QKsp_only',[1,2])]:
  opt0=[[dict(o,C=[x if j in active else Q(0) for j,x in enumerate(o['C'])]) for o in row] for row in options]
  opts,ns,prod=choose(opt0);errors=total_cost(opts,ns);assert max(errors)<=TOL
  results[label]=dict(dims=ns,product=prod,cap_feasible=prod<=CAP,leaf_error_exact=[str(x) for x in errors],leaf_error_float=[float(x) for x in errors],axis=[dict(eta=str(o['eta']),eta_float=float(o['eta']),kappa=str(o['kappa']),margin_exact=str(o['margin']),nmin=o['nmin'],C_exact=[str(x) for x in o['C']],exact_poly=o['exact_poly']) for o in opts],active_leaves=active)
 out=dict(scope='Same frozen low_U_42, exact tighter cosh series and actual squared Fourier numerator envelopes; analytical sufficient mesh only, separate per-Q plans do not imply joint pass; no actual arithmetic evaluation.',id=f['id'],field_sha=f['field_sha'],V0=str(V0),mode_counts=dict(rho=len(rho),vs=len(vs),dj=len(dj),vnorm=len(vnorm),dj2=len(d2)),results=results,cap=CAP,tol=str(TOL))
 json.dump(out,open(a.out,'w'),sort_keys=True);print('NEMESIS_LOW_U42_REFINED_STRIP',json.dumps(dict(id=f['id'],field_sha=f['field_sha'],mode_counts=out['mode_counts'],results={k:{z:v for z,v in r.items() if z not in ('axis','leaf_error_exact')} for k,r in results.items()})),flush=True)
if __name__=='__main__':main()