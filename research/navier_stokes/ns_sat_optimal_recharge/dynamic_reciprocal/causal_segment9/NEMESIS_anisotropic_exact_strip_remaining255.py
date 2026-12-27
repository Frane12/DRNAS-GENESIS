#!/usr/bin/env python3
"""Exact independent anisotropic strip sufficient meshes, remaining255 frozen Euler fields.
Every selected mesh verified with exact Fraction analytic tail sum. Floating search only proposes
integer candidate; no global optimization or arithmetic certification claim. No new grid evaluation."""
import argparse,json,math,sys
from fractions import Fraction as Q
from pathlib import Path
from NEMESIS_nonfft_shifted_Euler_interval import exact_setup,ca,cm,ci,cab,cabs2
from NEMESIS_sharp_realpart_density_strip_gate import density
sys.set_int_max_str_digits(0)
EPS=Q(1,16);TOL=Q(1,10**10)/32;CAP=256**3;ZERO=(Q(0),Q(0))
def ksum(a,b):return tuple(x+y for x,y in zip(a,b))
def cscale(a,t):return (a[0]*t,a[1]*t)
def centered_polynomials(u,w,Z,P):
 p=P/Z;q={}
 for k,v in u.items():
  for l,a in w.items():
   t=ksum(k,l);x=q.get(t,[ZERO]*3)
   # ∇u(k) ω(l): exact contraction before absolute envelope.
   d=ZERO
   for j in range(3):d=ca(d,cscale(a[j],k[j]))
   for i in range(3):x[i]=ca(x[i],cm(ci(v[i],1),d))
   q[t]=x
 for k,a in w.items():
  x=q.get(k,[ZERO]*3)
  for i in range(3):x[i]=ca(x[i],cscale(a[i],-p))
  q[k]=x
 vs={k:a for k,a in q.items() if any(x!=ZERO for x in a)}
 V0=sum((cabs2(x) for a in vs.values() for x in a),Q(0))/Z
 dj={}
 for k,v in w.items():
  for l,a in vs.items():
   t=ksum(k,l);b=dj.get(t,ZERO)
   for x,y in zip(v,a):b=ca(b,cm(x,y))
   dj[t]=b
 dj={k:cscale(z,1/Z) for k,z in dj.items() if z!=ZERO}
 assert dj.get((0,0,0),ZERO)==ZERO
 assert all(vs[tuple(-x for x in k)]==[(x[0],-x[1]) for x in a] for k,a in vs.items())
 assert all(dj[tuple(-x for x in k)]==(z[0],-z[1]) for k,z in dj.items())
 return vs,dj,V0
def grouped(mp,j,vector=False):
 a={}
 for k,v in mp.items():
  h=abs(k[j]);s=sum((cab(x) for x in v),Q(0)) if vector else cab(v)
  a[h]=a.get(h,Q(0))+s
 return a
def exp_upper(x):
 assert 0<=x<=8
 # For positive tail from term16, ratios of subsequent terms <= x/17 <1.
 return sum((x**j/math.factorial(j) for j in range(16)),Q(0))+x**16/math.factorial(16)/(1-x/17)
def log2ceil(x):
 n=0
 while x>1:x/=2;n+=1
 return n
def axis_options(u,rho,vs,dj,V0,Z,j):
 kr=max(abs(k[j]) for k in rho)
 ku=max(abs(k[j]) for k in u);kv=max((abs(k[j]) for k in vs),default=0);kd=max((abs(k[j]) for k in dj),default=0)
 # Actual global exact polynomial support; if log factor constant in this direction,
 # no analytic remainder (nonzero axes use same safe polynomial Nyquist count).
 nmin=max(1,6*ku+1,2*kv+1,2*kd+1)
 if kr==0:return [dict(exact_poly=True,nmin=nmin,eta=Q(0),kappa=Q(1),margin=Q(0),C=[Q(0)]*3)]
 rr=grouped(rho,j);vv=grouped(vs,j,True);dd=grouped(dj,j)
 kall=max(kr,kv,kd,1);upper=min(Q(3,4*kr),Q(8,kall))
 opts=[]
 for kap in [Q(1,32),Q(1,16),Q(1,8),Q(1,4),Q(1,2),Q(3,4)]:
  target=(1-kap)*EPS
  def variation(eta):return sum((a*(eta*h)**2/(2*(1-(eta*h)**2)) for h,a in rr.items()),Q(0))
  lo=Q(0);hi=upper
  if variation(hi)<=target:lo=hi
  else:
   for s in range(14):
    mid=(lo+hi)/2
    if variation(mid)<=target:lo=mid
    else:hi=mid
  eta=lo
  if eta==0:continue
  margin=variation(eta);assert margin<=target
  em={h:exp_upper(eta*h) for h in set(rr)|set(vv)|set(dd)}
  R=sum((a*em[h] for h,a in rr.items()),Q(0));V=sum((a*em[h] for h,a in vv.items()),Q(0));D=sum((a*em[h] for h,a in dd.items()),Q(0))
  # Re(r)>=kap*eps, |r|<=R+eps. Principal log absolute bound
  # <= max(-log(kap), log((R+eps)/eps)) + pi/2. Integer rational upper.
  bnd=Q(2+max(log2ceil(1/kap),log2ceil((R+EPS)/EPS)))
  Vb=V*V/Z*bnd
  # Exact V0 and mean rho=1 -> C0=1−eps mean b; no product of two approximate integrals.
  C=[2*(Vb+V0*EPS*bnd),2*(Vb+V0*R*bnd),4*D*D/(kap*EPS)]
  opts.append(dict(exact_poly=False,nmin=nmin,eta=eta,kappa=kap,margin=margin,C=C))
 assert opts;return opts
def exp_lower(x):
 # positive terms, hence rigorous lower for all x>=0
 y=Q(1);t=Q(1)
 for j in range(1,81):t=t*x/j;y+=t
 return y
def cost(opt,n):
 if opt['exact_poly']:return [Q(0)]*3
 den=exp_lower(opt['eta']*n)-1;assert den>0
 return [c/den for c in opt['C']]
def total_cost(opts,ns):
 cs=[cost(o,n) for o,n in zip(opts,ns)];return [sum(a[i] for a in cs) for i in range(3)]
def choose(options):
 active=[i for i,o in enumerate(options) if not o[0]['exact_poly']]
 if not active:return [o[0] for o in options],[o[0]['nmin'] for o in options],1
 # Floating proposals only; per-axis candidate for each positive rational budget allocation.
 # If a true leaf identically zero the exact cost is zero and no logarithm needed.
 D=64;cache={}
 for i in active:
  for a in range(1,D+1):
   frac=Q(a,D);best=None
   for opt in options[i]:
    x=max(opt['C']);n=opt['nmin'] if x==0 else max(opt['nmin'],math.ceil(math.log1p(float(x/(TOL*frac)))/float(opt['eta'])))
    if best is None or n<best[0]:best=(n,opt)
   cache[i,a]=best
 best=None
 if len(active)==1:allocs=[(D,)]
 elif len(active)==2:allocs=[(a,D-a) for a in range(1,D)]
 else:allocs=[(a,b,D-a-b) for a in range(1,D-1) for b in range(1,D-a)]
 for alloc in allocs:
  opt=[o[0] for o in options];ns=[o['nmin'] for o in opt]
  for i,a in zip(active,alloc):ns[i],opt[i]=cache[i,a]
  score=math.prod(ns)
  if best is None or score<best[0]:best=(score,opt,ns)
 _,opts,ns=best
 # Exact validation of the proposed mesh, no reliance on float logs.
 for _ in range(500):
  errs=total_cost(opts,ns)
  if max(errs)<=TOL:break
  j=max(active,key=lambda i:max(cost(opts[i],ns[i])));ns[j]+=1
 else:raise RuntimeError('exact tail correction exceeded predeclared500 increments')
 # Coordinate descent with exact full three-axis summed leaf gates, not a global optimum claim.
 for rep in range(3):
  change=False
  for i in active:
   lo=opts[i]['nmin']-1;hi=ns[i]
   while hi-lo>1:
    mid=(hi+lo)//2;n=list(ns);n[i]=mid
    if max(total_cost(opts,n))<=TOL:hi=mid
    else:lo=mid
   if hi<ns[i]:ns[i]=hi;change=True
  if not change:break
 assert max(total_cost(opts,ns))<=TOL
 return opts,ns,math.prod(ns)
def main():
 ap=argparse.ArgumentParser();ap.add_argument('fixture');ap.add_argument('join');ap.add_argument('out');a=ap.parse_args();obj=json.load(open(a.fixture));join=json.load(open(a.join));allr={r['id']:r for r in join['rows']}
 targets={r['id']:r for r in join['rows'] if (r['qsp_fail'] or r['qksp_fail']) and max(r['Nq'],r['Nk'])>256};assert len(targets)==255
 rows=[]
 for f in obj['fields']:
  if f['id'] not in targets:continue
  r=targets[f['id']];assert r['field_sha']==f['field_sha']
  try:
   u,w,U,Z,A,P=exact_setup(f);rho=density(w,Z);vs,dj,V0=centered_polynomials(u,w,Z,P)
   options=[axis_options(u,rho,vs,dj,V0,Z,j) for j in range(3)]
   opts,ns,product=choose(options);errs=total_cost(opts,ns);assert max(errs)<=TOL
   out=dict(id=f['id'],field_sha=f['field_sha'],status='analytic_sufficient',old_Nq=r['Nq'],old_Nk=r['Nk'],dims=ns,product=product,cap_feasible=product<=CAP,V0=str(V0),leaf_error_exact=[str(x) for x in errs],leaf_error_float=[float(x) for x in errs],
    axis=[dict(eta=str(o['eta']),eta_float=float(o['eta']),kappa=str(o['kappa']),margin_exact=str(o['margin']),nmin=o['nmin'],C_exact=[str(x) for x in o['C']],exact_poly=o['exact_poly']) for o in opts])
  except Exception as e:out=dict(id=f['id'],field_sha=f['field_sha'],status='unresolved',reason=repr(e),cap_feasible=False)
  rows.append(out)
  json.dump(dict(scope='Exact rational sufficient anisotropic Euler analytic tail gate, ABS/32 each raw nonzero leaf; no actual arithmetic cert, no global mesh optimum or physical rejection. Frozen remaining255 only.',family=obj['family'],rows=rows),open(a.out,'w'),sort_keys=True)
  print('NEMESIS_ANISOTROPIC_STRIP_ROW',json.dumps({k:v for k,v in out.items() if k not in ('axis','leaf_error_exact','V0')}),flush=True)
 if not rows:json.dump(dict(family=obj['family'],rows=[]),open(a.out,'w'))
if __name__=='__main__':main()