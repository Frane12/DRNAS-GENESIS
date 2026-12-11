"""Full periodic PDE residual, rational filtered response bracket; no Fourier cutoff."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"FT28-A02"))
from exact_tg import *

def run(h=Q(1,5),order=4):
 nu=Q(1,50); ell=Q(3,10)
 def omega(a):return clean({k:mul(-1,cross(k,v)) for k,v in a.items()})
 def B(a,b):
  out={}
  wb=omega(b)
  for k,v in a.items():
   for l,z in wb.items():accumulate(out,add(k,l),cross(v,z))
  return clean({k:proj(k,v) for k,v in out.items()})
 def D(a):return scale(-nu,{k:mul(dot(k,k),v) for k,v in a.items()})
 a=[{(x,y,z):(Q(-x,4),Q(y,4),Q(0)) for x,y,z in product((-1,1),repeat=3)}];cache={}
 def b(i,j):
  if (i,j) not in cache:cache[i,j]=B(a[i],a[j])
  return cache[i,j]
 for j in range(order):a.append(scale(h/Q(j+1),sum_fields([D(a[j])]+[b(i,j-i) for i in range(j+1)])))
 assert sum(dot(v,v) for v in a[0].values())==1
 assert all(dot(k,v)==0 for aj in a for k,v in aj.items())
 assert all(aj.get(mul(-1,k))==mul(-1,v) for aj in a for k,v in aj.items())
 def adv(a,b):
  out={}
  for k,v in a.items():
   for l,z in b.items():accumulate(out,add(k,l),mul(dot(v,l),z))
  return clean({k:proj(k,v) for k,v in out.items()})
 assert B(a[0],a[0])==adv(a[0],a[0])
 assert sum_fields([B(a[0],a[1]),B(a[1],a[0])])==sum_fields([adv(a[0],a[1]),adv(a[1],a[0])])
 residual=[]
 for j in range(2*order+1):
  terms=[scale(-1,b(i,j-i)) for i in range(max(0,j-order),min(order,j)+1)]
  if j<order:terms.append(scale(Q(j+1)/h,a[j+1]))
  if j<=order:terms.append(scale(-1,D(a[j])))
  residual.append(norm(sum_fields(terms)))
 assert all(x==0 for x in residual[:order])
 G=h*sum(gl1(v)/Q(j+1) for j,v in enumerate(a)); eta=h*sum(v/Q(j+1) for j,v in enumerate(residual))
 def expup(x):
  term=Q(1); ex=term
  for j in range(1,41):term*=x/j;ex+=term
  assert 0<=x<42
  return ex+term*x/41/(1-x/42)
 def up(x,s=10**12):return Q((x.numerator*s+x.denominator-1)//x.denominator,s)
 r=up(up(expup(G))*eta)
 # Group coefficients by squared frequency; exact cancellation of reference velocity.
 def eval_w(poly):
  group={};vg={}
  for k,v in poly.items():
   phase=(k[0]+k[1])%4
   accumulate(vg,dot(k,k),mul((0,-1,0,1)[phase],v))
   accumulate(group,dot(k,k),mul((1,0,-1,0)[phase],mul(-1,cross(k,v))))
  assert all(not any(v) for v in vg.values())
  assert all(v[0]==v[1]==0 for v in group.values())
  lo=hi=Q(0)
  for j,v in group.items():
   x=ell**2*j/2
   term=Q(1);ex=term
   for m in range(1,41):term*=x/m;ex+=term
   l,u=-up(-1/expup(x)),up(1/ex)
   z=v[2];lo+=min(z*l,z*u);hi+=max(z*l,z*u)
  return lo,hi
 q0=eval_w(a[0]); qp=eval_w(sum_fields(a)); variation=sum(max(abs(x) for x in eval_w(aj)) for aj in a[1:]); assert q0[0]>0 and qp[0]>0
 # Infinite Gaussian sums: finite first 20 terms plus geometric moment bounds.
 M=20
 def negexp_upper(x):
  term=Q(1);ex=term
  for j in range(1,41):term*=x/j;ex+=term
  return up(1/ex)
 s0=1+2*sum(negexp_upper(ell**2*j*j) for j in range(1,M+1))
 s2=2*sum(j*j*negexp_upper(ell**2*j*j) for j in range(1,M+1))
 b2=1/(1+ell**2*M); J=M+1
 s0+=2*b2**J/(1-b2)
 s2+=2*b2**J*(J*J/(1-b2)+2*J*b2/(1-b2)**2+b2*(1+b2)/(1-b2)**3)
 C0=sqrt_up(s0**3); C1=sqrt_up(3*s2*s0*s0)
 L=sum(gl1(v) for v in a); LW=sum(sum(sqrt_up(dot(k,k)**2*dot(v,v)) for k,v in aj.items()) for aj in a)
 z=up(up(expup(L*h))*h*C0*r); eps=C1*r+LW*z
 lo=qp[0]-eps; hi=qp[1]+eps
 result=dict(q0_rational=[str(x) for x in q0],whole_abs_rational=str(variation+eps),h=str(h),order=order,supports=[len(x) for x in a],G=float(G),eta=float(eta),r=float(r),C0=float(C0),C1=float(C1),L=float(L),LW=float(LW),z=float(z),eps=float(eps),q0=[float(x) for x in q0],qp=[float(x) for x in qp],q_interval=[float(lo),float(hi)],lo_relative=float(lo/q0[1]),hi_relative=float(hi/q0[0]),exact_convolution_controls=2,exclude_margin_rational=str(q0[0]/100-variation-eps),drop_margin_rational=str(Q(99,100)*q0[0]-hi),variation=float(variation),whole_abs_bound=float(variation+eps),exclude1=variation+eps<q0[0]/100,drop1=hi<Q(99,100)*q0[0],rise1=lo>Q(101,100)*q0[1],outward=[str(-up(-lo)),str(up(hi))])
 print(json.dumps(result,indent=2))
if __name__=='__main__':run(h=Q(sys.argv[1]) if len(sys.argv)>1 else Q(1,5))
