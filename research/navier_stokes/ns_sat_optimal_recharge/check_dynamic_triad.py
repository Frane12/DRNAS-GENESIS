
"""Independent triad check via exact Taylor interpolation of projected advection.
Literal raw vectors; no differentiated Lamb operator or jet formulas used.
"""
from fractions import Fraction as Q
import json
from optimal_recharge import add as va, neg, scale as vs, dot, norm, project, cvadd, cvs, cvnorm, cvdot, ZERO
raw = [[[1,1,0],[3000,-3000,0],[3000,-3000,-1000]],[[2,0,1],[-1000,0,2000],[4000,0,-8000]],[[3,1,1],[4000,-7000,-5000],[6000,-10000,-8000]]]
nu=Q("7983/74726")
u={}
for k,re,im in raw:
 k=tuple(k);v=tuple(tuple(Q(a,1000) for a in z) for z in [re,im])
 assert dot(k,v[0])==dot(k,v[1])==0
 u[k]=v;u[neg(k)]=(v[0],neg(v[1]))
def clean(a):return {k:v for k,v in a.items() if cvnorm(v)}
def madd(*args):
 o={}
 for a in args:
  for k,v in a.items():o[k]=cvadd(o.get(k,ZERO),v)
 return clean(o)
def mscale(m,a):return {k:cvs(m,v) for k,v in a.items()}
def a_op(a):return {k:cvs(norm(k),v) for k,v in a.items()}
def b_op(a):
 N={}
 for p,v in a.items():
  for q,f in a.items():
   k=va(p,q);dr,di=dot(v[0],q),dot(v[1],q)
   force=va(vs(di,f[0]),vs(dr,f[1])),va(vs(di,f[1]),neg(vs(dr,f[0])))
   N[k]=cvadd(N.get(k,ZERO),force)
 return clean({k:project(k,v) for k,v in N.items()})
def ip(a,b):return sum(cvdot(v,b.get(k,ZERO)) for k,v in a.items())
a=a_op(u);b=b_op(u);w=madd(b,mscale(-nu,a))
b1=mscale(Q(1,2),madd(b_op(madd(u,w)),mscale(-1,b_op(madd(u,mscale(-1,w))))))
wt=madd(b1,mscale(-nu,a_op(w)))
# Exact polynomial b(u+t*w+t^2*wt/2) is degree four. Centered five-point formulas are exact at zero.
def B_at(t):return b_op(madd(u,mscale(t,w),mscale(Q(t*t,2),wt)))
bp,bm,bpp,bmm=[B_at(t) for t in (1,-1,2,-2)]
b1i=mscale(Q(1,12),madd(mscale(8,madd(bp,mscale(-1,bm))),mscale(-1,madd(bpp,mscale(-1,bmm)))))
assert b1i==b1
b2=mscale(Q(1,24),madd(mscale(-1,madd(bpp,bmm)),mscale(16,madd(bp,bm)),mscale(-30,b))) # Taylor coefficient t², not derivative.
def product(a,b):return [sum(ip(a[i],b[n-i]) for i in range(n+1)) for n in range(3)]
def divide(a,b):
 c=[]
 for n in range(3):c.append((a[n]-sum(c[i]*b[n-i] for i in range(n)))/b[0])
 return c
us=[u,w,mscale(Q(1,2),wt)];as_=[a_op(z) for z in us];bs=[b,b1,b2]
m=divide(product(us,as_),product(us,us))
ds=[]
for n in range(3):ds.append(madd(bs[n],mscale(-2*nu,as_[n]),*(mscale(2*nu*m[i],us[n-i]) for i in range(n+1))))
delta=divide(product(ds,ds),product(bs,bs))
H=ip(a,b)-nu*ip(a,a)
value,d1,d2=delta[0],delta[1],2*delta[2]
assert (H,value,d1,d2)==(Q("7983"),Q("7364876109986127197/7791825438248673440"),Q("-1095958904120065784917682450227053/507793000931228186266792782296000"),Q("-883399800856861112778400433738756305703353827037803/121053655318691514529951538943720315422891031200000"))
assert H>0 and d1<0 and d2<0
print(json.dumps(dict(H=str(H),delta=str(value),delta_prime=str(d1),delta_second=str(d2),verdict="PASS"),separators=(',',':')))
