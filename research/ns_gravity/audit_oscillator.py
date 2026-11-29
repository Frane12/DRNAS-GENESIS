"""Exact initial-time Fourier audit for NS-GRAV-15. Not an NHC certificate."""
import sympy as s
import json
from collections import defaultdict
I=s.I
zero=(0,0,0)
def add(p,q):return tuple(a+b for a,b in zip(p,q))
def scale(v,c):return tuple(c*a for a in v)
def dot(v,w):return sum(a*b for a,b in zip(v,w))
def simp(d):return {k:s.expand(v) for k,v in d.items() if s.expand(v)!=0}
def prod(a,b):
    d=defaultdict(lambda:0)
    for k,x in a.items():
        for l,y in b.items():d[add(k,l)]+=x*y
    return simp(d)
def plus(*ds):
    d=defaultdict(lambda:0)
    for a in ds:
        for k,v in a.items():d[k]+=v
    return simp(d)
def mul(d,c):return simp({k:c*v for k,v in d.items()})
def deriv(d,j):return simp({k:I*k[j]*v for k,v in d.items()})
def lap(d):return simp({k:-dot(k,k)*v for k,v in d.items()})
def inner(a,b):return s.expand(sum(v*b.get(scale(k,-1),0) for k,v in a.items()))
def Vdot(a,b):return s.expand(sum(inner(x,y) for x,y in zip(a,b)))
def gradient(u):return [[deriv(u[i],j) for j in range(3)] for i in range(3)]
def sym(A):return [[mul(plus(A[i][j],A[j][i]),s.Rational(1,2)) for j in range(3)] for i in range(3)]
def matvec(A,v):return [plus(*(prod(A[i][j],v[j]) for j in range(3))) for i in range(3)]
def curl(A):return [plus(A[2][1],mul(A[1][2],-1)),plus(A[0][2],mul(A[2][0],-1)),plus(A[1][0],mul(A[0][1],-1))]
def check(ok,msg):
    if not ok:raise RuntimeError(msg)
modes=[((0,1,1),(-1,-2,2),'cos'),((1,0,0),(0,0,2),'sin'),((1,1,0),(-2,2,-1),'sin'),((1,1,1),(2,-2,0),'cos')]
def run(sign):
    u=[defaultdict(lambda:0) for _ in range(3)]
    for k,v,f in modes:
        check(dot(k,v)==0,'divergence')
        for j in range(3):
            u[j][k]+=sign*v[j]*(s.Rational(1,2) if f=='cos' else -I/2)
            u[j][scale(k,-1)]+=sign*v[j]*(s.Rational(1,2) if f=='cos' else I/2)
    u=[simp(d) for d in u];A=gradient(u);S=sym(A);w=curl(A);b=matvec(S,w)
    source=mul(plus(*(prod(A[i][j],A[j][i]) for i in range(3) for j in range(3))),-1)
    check(source.get(zero,0)==0,'Poisson solvability')
    p=simp({k:-v/dot(k,k) for k,v in source.items() if k!=zero});H=gradient([deriv(p,i) for i in range(3)])
    hw=matvec(H,w);Qp=-Vdot(b,hw);nu=s.Rational(1,100)
    ut=[plus(mul(matvec(A,u)[i],-1),mul(deriv(p,i),-1),mul(lap(u[i]),nu)) for i in range(3)]
    At=gradient(ut);St=sym(At);wt=curl(At)
    bt=[plus(x,y) for x,y in zip(matvec(St,w),matvec(S,wt))]
    C=[plus(*(matvec([[deriv(S[i][k],j) for k in range(3)] for i in range(3)],[deriv(w[i],j) for i in range(3)])[i] for j in range(3))) for i in range(3)]
    advb=matvec(gradient(b),u);advw=matvec(gradient(w),u)
    for i in range(3):
        check(not plus(wt[i],advw[i],mul(lap(w[i]),-nu),mul(b[i],-1)),'omega identity')
        check(not plus(bt[i],advb[i],mul(lap(b[i]),-nu),hw[i],mul(C[i],2*nu)),'b identity')
    Z=Vdot(w,w)/2;B=Vdot(b,b)/2;P=Vdot(w,b);Qv=-2*nu*Vdot(b,C)
    D=nu*sum(Vdot([deriv(d,j) for d in v],[deriv(d,j) for d in v]) for v in [w,b] for j in range(3))
    Fdot=Vdot(w,wt)+Vdot(b,bt)
    check(s.expand(Fdot-(P+Qp+Qv-D))==0,'F balance')
    check(Qp==-sign*s.Rational(19,2) and P==-3*sign and Qv==0 and D==s.Rational(136,25),'exact rates')
    check(Fdot==(-s.Rational(897,50) if sign==1 else s.Rational(353,50)),'Fdot')
    return dict(sign=sign,energy=str(Vdot(u,u)/2),Z=str(Z),B=str(B),P=str(P),Qp=str(Qp),Qv=str(Qv),D=str(D),Fdot=str(Fdot),residual=0)
print(json.dumps({'audit':'PASS','cases':[run(1),run(-1)],'registered_nhc_certificate':False},indent=2))
