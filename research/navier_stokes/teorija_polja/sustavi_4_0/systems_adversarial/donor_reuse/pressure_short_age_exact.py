import sympy as s
from itertools import product
Z=s.zeros(3,1)
def conj(a): return a.conjugate()
def add(A,k,v): A[k]=A.get(k,Z)+v
def dot(a,b): return (a.T*b)[0]
def proj(k,v):
    n=sum(x*x for x in k); k=s.Matrix(k)
    return v if n==0 else v-k*dot(k,v)/n
def adv(X,Y):
    A={}
    for (p,x),(q,y) in product(X.items(),Y.items()):
        add(A,tuple(a+b for a,b in zip(p,q)),s.I*dot(x,s.Matrix(q))*y)
    return A
def ip(X,Y,L=False):
    return s.simplify(sum((sum(j*j for j in k) if L else 1)*dot(conj(x),Y.get(k,Z)) for k,x in X.items()))
def run(arr):
    U={}
    for k,(A,C,B,D) in zip([(1,0,0),(0,1,0),(1,1,0)],arr):
        x,y,_=k
        a=s.Matrix([-y*A,x*A,C]); b=s.Matrix([-y*B,x*B,D]); v=(a-s.I*b)/2
        U[k]=v; U[tuple(-x for x in k)]=conj(v)
    N=adv(U,U)
    om={k:s.I*s.Matrix(k).cross(v) for k,v in U.items()}
    B={k:-proj(k,v) for k,v in adv(om,om).items()}
    gp={k:proj(k,v)-v for k,v in N.items()}
    return -ip(U,N,True),ip(B,adv(U,gp))
a=run([[0,0,-1,0],[0,1,1,0],[0,1,0,0]])
b=run([[-1,1,0,-1],[1,-1,1,-1],[0,0,0,-1]])
assert a==(s.Rational(1,4),s.Rational(9,80))
assert b==(s.Rational(1,4),-s.Rational(1,40))
print(a,b)
