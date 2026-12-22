"""Exact rational tests of joint Hessian split and common pressure square."""
from fractions import Fraction as Q
from random import Random

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def mat(A,x):
    return tuple(dot(row,x) for row in A)

rng=Random(26)
for _ in range(80):
    def n(): return Q(rng.randint(-6,6),rng.randint(1,5))
    def sym():
        a,b,c,d,e=map(Q,(n(),n(),n(),n(),n()))
        return ((a,b,c),(b,d,e),(c,e,-a-d))
    omega,w,S,T=tuple(n() for _ in range(3)),tuple(n() for _ in range(3)),sym(),sym()
    r2=dot(omega,omega)
    if not r2: continue
    q=dot(omega,mat(S,omega))
    a=q/r2
    if a<=0: continue
    p=2*dot(omega,w)
    h=dot(w,w)
    q1=2*dot(w,mat(S,omega))+dot(omega,mat(T,omega))
    q2=dot(w,mat(S,w))+2*dot(w,mat(T,omega))
    da=(q1-a*p)/r2
    direct=2*((3*q*q*q2+3*q*q1*q1)/r2**2-6*q*q*q1*p/r2**3+q**3*(3*p*p/r2**4-2*h/r2**3))
    split=6*r2*a*da**2+6*a*a*(dot(w,mat(S,w))-2*a*h/3)+12*a*a*dot(w,mat(T,omega))
    assert split==direct

for x,y,z in [(Q(7,3),Q(-2,5),Q(10)),(Q(0),Q(6),Q(1))]:
    nu=Q(3,5)
    assert -6*nu*(x*x+y*y)+6*x*z == -6*nu*((x-z/(2*nu))**2+y*y)+3*z*z/(2*nu)

y=Q(3,4)
assert y**3*(1-y)==Q(27,256)
print("UNIFIED26: exact joint Hessian, shared pressure square, and record prefactor passed")
