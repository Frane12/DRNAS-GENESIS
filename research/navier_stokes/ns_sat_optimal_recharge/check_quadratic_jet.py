
"""Independent Q-jet check via exact Taylor interpolation of projected advection.
Literal raw vectors; no differentiated Lamb operator or jet formulas used.
"""
from fractions import Fraction as Q
import json
from optimal_recharge import add as va, neg, scale as vs, dot, norm, project, cvadd, cvs, cvnorm, cvdot, ZERO
raw = [[[1,1,0],[1000,-1000,1000],[4000,-4000,1000]],[[2,0,1],[0,-1000,0],[1000,-1000,-2000]],[[3,1,1],[2000,-7000,1000],[0,2000,-2000]]]
nu=Q("83/260700")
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

def scalarprod(a,b):return [sum(a[i]*b[n-i] for i in range(n+1)) for n in range(3)]
H=[x-nu*y for x,y in zip(product(as_,bs),product(as_,as_))]
Z=product(us,as_);U=product(us,us)
V=divide(scalarprod(U,H),scalarprod(Z,Z))
q0,q1,q2=V[0]/nu,V[1]/nu,2*V[2]/nu
assert H[0]==Q("24651/50") and H[1]==Q("34762865253119/2643063500") and 2*H[2]==Q("512248496649108045521/5167849908375000")
assert (q0,q1,q2)==(Q("9033255/69169"),Q("108908705217759932/32802362444225"),Q("159027686069607909132053578/11807588409025958443125"))
assert H[0]>0 and q1>0 and q2>0
print(json.dumps(dict(H=str(H[0]),Hprime=str(H[1]),Hsecond=str(2*H[2]),Q=str(q0),Qprime=str(q1),Qsecond=str(q2),verdict="PASS"),separators=(',',':')))
