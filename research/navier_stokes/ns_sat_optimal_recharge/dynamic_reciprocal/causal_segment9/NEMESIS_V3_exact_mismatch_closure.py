#!/usr/bin/env python3
"""Frozen generic rank3 _37/_52 V3 signed identity audit. All Fourier coefficients
and tail bounds exact rational; nonFFT quadrature with outward IEEE operations.
No relabeling historical FAIL. ν² restored only after unscaled enclosures.
When strict grid cannot fit cap, a separate weaker diagnostic is explicitly
ABSTAIN_STRICT, not a threshold relaxation or physical PASS."""
import argparse,json,math,hashlib,time,gc,sys
from fractions import Fraction as Q
import numpy as np
from NEMESIS_nonfft_shifted_Euler_interval import I,dn,up,exact_setup,trig_table,isum,dot,sqnorm,ca,cm,ci,cab,cabs2
from NEMESIS_anisotropic_exact_strip_remaining255 import choose,total_cost,exp_upper,exp_lower
sys.set_int_max_str_digits(0)
EPS=Q(1,16);CAP=256**3;STRICT=Q(1,32000000) # ABS/32 divided by νmax²
ZERO=(Q(0),Q(0));ORG=(0,0,0)
IDS={'generic_rank3_37':'64b5bb184ebbc8e37f9ad08219573e0f706110689a36ce4003704b33570ef598',
'generic_rank3_52':'c7f95c1e6b1196ae253fc561550eb0120bc04f3570a09d3a49c276e73d0a8fb5'}
def clean(x):return {k:v for k,v in x.items() if v!=ZERO}
def add(*xs):
 r={}
 for x in xs:
  for k,v in x.items():r[k]=ca(r.get(k,ZERO),v)
 return clean(r)
def scl(x,a):return clean({k:(a*v[0],a*v[1]) for k,v in x.items()})
def mul(a,b):
 r={}
 for k,x in a.items():
  for l,y in b.items():
   t=tuple(i+j for i,j in zip(k,l));r[t]=ca(r.get(t,ZERO),cm(x,y))
 return clean(r)
def D(a,j):return clean({k:ci(x,k[j]) for k,x in a.items()})
def norm2(a):return sum((cabs2(v) for v in a.values()),Q(0))
def sqrt_up(x): 
 n=x.numerator<<128;d=x.denominator;r=math.isqrt(n//d);return Q(r+(r*r*d<n),1<<64)
def maxk(a,j):return max((abs(k[j]) for k in a),default=0)
def mean(a):
 x=a.get(ORG,ZERO);assert x[1]==0;return x[0]
def group(a,j):
 r={}
 for k,v in a.items():
  h=abs(k[j]);r[h]=r.get(h,Q(0))+cab(v)
 return r
def polys(w,Z,A):
 v=[{k:x[i] for k,x in w.items()} for i in range(3)]
 rho=scl(add(*(mul(x,x) for x in v)),1/Z)
 d=scl(add(*(mul(D(x,j),D(x,j)) for x in v for j in range(3))),1/Z)
 assert mean(rho)==1 and mean(d)==A/Z
 dr=[D(rho,j) for j in range(3)];gd=[D(d,j) for j in range(3)]
 lapr=add(*(D(dr[j],j) for j in range(3)))
 dr2=add(*(mul(x,x) for x in dr))
 t1=mul(d,lapr);t2=mul(d,dr2);t3=add(*(mul(x,y) for x,y in zip(gd,dr)))
 # Both physical signed numerators formed prior to abs or conversion; exact r² and r.
 r=add(rho,{ORG:(EPS,Q(0))});nA=mul(d,add(mul(lapr,r),scl(dr2,-1)));nB=scl(t3,-1)
 assert mean(t2)>=0
 for a in (rho,d,lapr,dr2,t1,t2,t3,nA,nB):
  for k,x in a.items():assert a[tuple(-v for v in k)]==(x[0],-x[1])
 return rho,d,dr,gd,lapr,dr2,t1,t2,t3,nA,nB
def coshm1_upper(x):
 assert 0<=x<=1
 s=sum((x**(2*k)/math.factorial(2*k) for k in range(1,9)),Q(0))
 return s+x**18/math.factorial(18)/(1-x*x/Q(19*20))
def axis_options(rho,nA,nB,j):
 rr=group(rho,j);aa=group(nA,j);bb=group(nB,j);kr=maxk(rho,j);kmax=max(kr,maxk(nA,j),maxk(nB,j),1)
 nmin=max(1,maxk(nA,j)+1,maxk(nB,j)+1)
 if not kr:return [dict(exact_poly=True,nmin=nmin,eta=Q(0),kappa=Q(1),margin=Q(0),C=[Q(0)]*3)]
 hi=min(Q(1,kr),Q(8,kmax));out=[]
 for kap in map(Q,('1/32','1/16','1/8','1/4','1/2','3/4')):
  target=(1-kap)*EPS;lo=Q(0);h=hi
  def margin(e):return sum((v*coshm1_upper(e*k) for k,v in rr.items()),Q(0))
  for _ in range(19):
   mid=(lo+h)/2
   if margin(mid)<=target:lo=mid
   else:h=mid
  if not lo:continue
  # Each one-axis strip analytic modulus bounds; factor4 already in H_A,H_B.
  MA=4*sum((v*exp_upper(lo*k) for k,v in aa.items()),Q(0))/(kap*EPS)**2
  MB=4*sum((v*exp_upper(lo*k) for k,v in bb.items()),Q(0))/(kap*EPS)
  assert margin(lo)<=target
  out.append(dict(exact_poly=False,nmin=nmin,eta=lo,kappa=kap,margin=margin(lo),C=[2*MA,2*MB,Q(0)]))
 return out
def strip_plan(rho,nA,nB,budget):
 # Independent exact check of floating proposal from product allocation; choose is
 # original Euler optimizer with global TOL, set it only to the declared *unscaled* target.
 import NEMESIS_anisotropic_exact_strip_remaining255 as s
 s.TOL=budget
 opts,ns,prod=choose([axis_options(rho,nA,nB,j) for j in range(3)])
 e=total_cost(opts,ns);assert max(e)<=budget
 return ns,e,prod,[dict(eta=str(o['eta']),kappa=str(o['kappa']),margin_exact=str(o['margin']),nmin=o['nmin'],C_exact=[str(x) for x in o['C']]) for o in opts]
def cheb_plan(rho,d,dr,gd,lapr,dr2,t1,t2,t3,budget):
 # Coefficient ell2 exact moments; Cauchy upper and nonnegative t2.
 R=1+sum((sqrt_up(cabs2(v)) for k,v in rho.items() if k!=ORG),Q(0))
 ss=R-1;L=max(Q(0),1-ss);a=EPS+(L+R)/2;b=(R-L)/2
 z=((EPS+L)*(EPS+R));n=math.isqrt((z.numerator<<128)//z.denominator);S=Q(n,1<<64);assert S>0
 q=b/(a+S);q=Q((q.numerator*(1<<24)+q.denominator-1)//q.denominator,1<<24);assert 0<=q<1
 c1=sqrt_up(norm2(d)*norm2(lapr));c2=mean(t2);c3=sqrt_up(sum(norm2(x) for x in gd)*sum(norm2(x) for x in dr))
 def E(m):
  n=m+1;T0=q**n/(1-q);T1=q**n*(n/(1-q)+q/(1-q)**2)
  d1=2*T0/S;d2=2*a*T0/S**3+2*T1/S**2
  return [8*(c1*d1+c2*d2),8*c3*d1]
 hi=2048;lo=-1
 if max(E(hi))>budget:return None
 while hi-lo>1:
  mid=(lo+hi)//2
  if max(E(mid))<=budget:hi=mid
  else:lo=mid
 m=hi
 # Exact polynomial support in each coordinate for Cauchy moments and approximants.
 ns=[1+max(maxk(rho,j)*m+max(maxk(t1,j),maxk(t2,j),maxk(t3,j)),2*max(maxk(x,j) for x in [d,lapr,*dr,*gd]),maxk(t2,j)) for j in range(3)]
 return ns,E(m),math.prod(ns),dict(m=m,R=str(R),L=str(L),Slo=str(S),qhi=str(q),C1=str(c1),C2=str(c2),C3=str(c3))
def pairwise(a):
 l=a.l.flatten();h=a.h.flatten()
 while len(l)>1:
  n=len(l)//2;nl=dn(l[:2*n:2]+l[1:2*n:2]);nh=up(h[:2*n:2]+h[1:2*n:2])
  if len(l)%2:nl=np.concatenate((nl,l[-1:]));nh=np.concatenate((nh,h[-1:]))
  l,h=nl,nh
 return I(l[0],h[0])
def cprod(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def lookup(tab,N,k,shift,start,stop):
 j=(k*(2*np.arange(start,stop)+shift))%(2*N);return I(tab[0][j],tab[1][j]),I(tab[2][j],tab[3][j])
def reshape(c,shape):return tuple(I(a.l.reshape(shape),a.h.reshape(shape)) for a in c)
def evalmesh(w,Z,ns,shift):
 # NonFFT actual physical jets via exact rational Fourier coefficients; no polynomial
 # denominator approximation evaluated in FP. Original A, IBP B computed independently.
 Nx,Ny,Nz=ns;tabs=[trig_table(n) for n in ns];total=[I(0),I(0)]
 akeys=[(0,0,0)]+[tuple(int(i==j) for i in range(3)) for j in range(3)]+list(dict.fromkeys(tuple(int(i==j)+int(i==l) for i in range(3)) for j in range(3) for l in range(3)))
 def der(v,k,alpha):
  for j,n in enumerate(alpha):
   for _ in range(n):v=ci(v,k[j])
  return v
 def key(j,l=None):return tuple(int(i==j)+(int(i==l) if l is not None else 0) for i in range(3))
 keys=[k for k in w if k>tuple(-i for i in k)];assert ORG not in w
 yz={k:cprod(reshape(lookup(tabs[1],Ny,k[1],shift,0,Ny),(Ny,1)),reshape(lookup(tabs[2],Nz,k[2],shift,0,Nz),(1,Nz))) for k in keys}
 for start in range(0,Nx,4):
  stop=min(start+4,Nx);sh=(stop-start,Ny,Nz);val={a:[I(np.zeros(sh)) for _ in range(3)] for a in akeys}
  for k in keys:
   co,si=cprod(reshape(lookup(tabs[0],Nx,k[0],shift,start,stop),(stop-start,1,1)),reshape(yz[k],(1,Ny,Nz)))
   for a in akeys:
    for i,v in enumerate(w[k]):
     re,im=der(v,k,a)
     if re:val[a][i]=val[a][i]+2*I.rat(re)*co
     if im:val[a][i]=val[a][i]-2*I.rat(im)*si
  om=val[ORG];dw=[val[key(j)] for j in range(3)];hw=[[val[key(j,l)] for l in range(3)] for j in range(3)]
  rho=sqnorm(om)/Z;r=rho+EPS;d=isum(sqnorm(x) for x in dw)/Z
  dr=[2*dot(om,x)/Z for x in dw];gd=[2*isum(dot(dw[j],hw[j][l]) for j in range(3))/Z for l in range(3)]
  laprho=2*isum(sqnorm(dw[j])+dot(om,hw[j][j]) for j in range(3))/Z
  vA=4*d*(laprho/r-sqnorm(dr)/r.sq());vB=-4*dot(gd,dr)/r
  total=[total[0]+pairwise(vA),total[1]+pairwise(vB)]
  del val;gc.collect()
  if start%32==0:print('V3_ACTUAL_PROGRESS',shift,start,flush=True)
 return [x/Q(math.prod(ns)) for x in total]
def main():
 ap=argparse.ArgumentParser();ap.add_argument('fixture');ap.add_argument('which',choices=IDS);ap.add_argument('out');ap.add_argument('--plan-only',action='store_true');a=ap.parse_args()
 f=next(x for x in json.load(open(a.fixture))['fields'] if x['id']==a.which);assert f['field_sha']==IDS[a.which]
 u,w,U,Z,A,P=exact_setup(f);ps=polys(w,Z,A);rho,d,dr,gd,lapr,dr2,t1,t2,t3,nA,nB=ps
 plans=[];selected=None
 # Strict target first; if impossible under cap, smaller diagnostic explicitly not strict PASS.
 for budget in [STRICT,Q(1,1000),Q(1,10),Q(1),Q(16)]:
  options=[]
  ch=cheb_plan(*ps[:9],budget)
  if ch:options.append(('moment_cheb',ch))
  st=strip_plan(rho,nA,nB,budget);options.append(('combined_numerator_strip',st))
  for method,(ns,e,prod,details) in options:
   rec=dict(method=method,budget=str(budget),dims=list(ns),product=prod,errors=[str(x) for x in e[:2]],error_preview=[float(x) for x in e[:2]],cap_feasible=prod<=CAP,details=details)
   plans.append(rec)
  feasible=[p for p in plans if p['budget']==str(budget) and p['cap_feasible']]
  if feasible:selected=min(feasible,key=lambda p:p['product']);break
 out=dict(id=a.which,field_sha=f['field_sha'],physical=dict(U=str(U),Z=str(Z),A=str(A),P=str(P)),exact_moments=dict(rho2=str(norm2(rho)),d2=str(norm2(d)),dr2=str(sum(norm2(x) for x in dr)),gd2=str(sum(norm2(x) for x in gd)),d_grad_rho2=str(mean(t2)),rho_support=len(rho),d_support=len(d),A_numerator_support=len(nA),B_numerator_support=len(nB)),plans=plans,selected=selected,rows=[],scope='Frozen periodic field V3 only. Exact rational coefficients and analytic quadrature; conditional on IEEE outward basic arithmetic. ν² restored after unscaled A/B. Original all failures remain.')
 json.dump(out,open(a.out,'w'),sort_keys=True)
 print('V3_PLAN',json.dumps(dict(id=a.which,selected=selected,plans=[{k:v for k,v in p.items() if k not in ('details','errors')} for p in plans])),flush=True)
 if a.plan_only or selected is None:return
 ns=selected['dims'];es=list(map(Q,selected['errors']));assert math.prod(ns)<=CAP
 for shift in [0,1]:
  vals=evalmesh(w,Z,ns,shift);ints=[v.widen(e) for v,e in zip(vals,es)];row=dict(shift=shift,unscaled_arithmetic=[x.scalar() for x in vals],analytic_error_exact=[str(x) for x in es],unscaled_continuum=[x.scalar() for x in ints],ladder=[])
  for nu in map(Q,('1/100','1/10000','1/1000000','1/100000000','0')):
   pp=[nu*nu*x for x in ints] if nu else [I(0),I(0)];diff=pp[0]-pp[1] if nu else I(0)
   ok=max(abs(Q.from_float(float(diff.l))),abs(Q.from_float(float(diff.h))))<=Q(1,10**10)
   # Strict *per-route* budget as planned, plus observed arithmetic guard; no relaxed PASS label.
   row['ladder'].append(dict(nu=str(nu),continuum=[x.scalar() for x in pp],difference=diff.scalar(),abs_1e10_guard=bool(ok),sign=[('positive' if x.l>0 else 'negative' if x.h<0 else 'exact_zero' if not nu else 'unresolved') for x in pp],strict_plan=selected['budget']==str(STRICT)))
  out['rows'].append(row);json.dump(out,open(a.out,'w'),sort_keys=True);print('V3_ACTUAL',json.dumps(row),flush=True)
 # No PASS unless both routes, shifts, and all ν satisfy original strict absolute,
 # and analytical plan itself used STRICT (not a weaker diagnostic).
 strict=selected['budget']==str(STRICT) and all(x['abs_1e10_guard'] for r in out['rows'] for x in r['ladder'])
 out['status']='PASS_CONDITIONAL_IEEE_V3' if strict else 'ABSTAIN_STRICT_V3_DIAGNOSTIC_ONLY'
 json.dump(out,open(a.out,'w'),sort_keys=True);print('V3_FINAL',a.which,out['status'],flush=True)
if __name__=='__main__':main()
