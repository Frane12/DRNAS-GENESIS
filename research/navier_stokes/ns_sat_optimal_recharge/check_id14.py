
"""Independent ID14 check using literal raw vectors and symbolic complex arithmetic."""
import sympy as s
import json
I=s.I
raw = [[[1,0,1],[3,-2,-3],[-1,1,1]],[[0,1,0],[-1,0,0],[0,0,0]],[[1,0,0],[0,1088,-1447],[0,-33188,37960]],[[1,1,0],[1,-1,0],[-1,1,2]],[[2,0,1],[0,-1,0],[-2,1,4]],[[1,1,1],[-790,5980,-5190],[-1276,10312,-9036]],[[2,1,1],[-1202,6651,-4247],[-2180,12660,-8300]],[[3,1,1],[58,3558,-3732],[174,7309,-7831]]]
nu=s.Rational("106575163925552545393557/123046204851807526036000")
u={}
for k,re,im in raw:
    k=tuple(k);v=s.Matrix([s.Rational(a,1000)+I*s.Rational(b,1000) for a,b in zip(re,im)])
    assert s.Matrix(k).dot(v)==0
    u[k]=v;u[tuple(-x for x in k)]=v.conjugate()
zero=s.zeros(3,1)
a={k:sum(x*x for x in k)*v for k,v in u.items()}
omega={k:I*s.Matrix(k).cross(v) for k,v in u.items()}
N={}
for p,v in u.items():
    for q,f in u.items():
        k=tuple(x+y for x,y in zip(p,q))
        N[k]=N.get(k,zero)-I*v.dot(s.Matrix(q))*f
b={}
for k,v in N.items():
    K=s.Matrix(k);k2=K.dot(K)
    b[k]=s.simplify(v-K*(K.dot(v)/k2)) if k2 else s.simplify(v)
    assert s.simplify(K.dot(b[k]))==0
def vnorm(v):return s.expand(v.dot(v.conjugate()))
U=s.simplify(sum(vnorm(v) for v in u.values()))
Z=s.simplify(sum(vnorm(v) for v in omega.values()))
B=s.simplify(sum(vnorm(v) for v in b.values()))
A=s.simplify(sum(vnorm(v) for v in a.values()))
m=Z/U
c={k:a.get(k,zero)-m*u.get(k,zero) for k in b}
loss=s.simplify(sum(vnorm(2*nu*c[k]-v) for k,v in b.items())/B)
# Independent physical-space enstrophy stretching from triple Fourier sum.
P=0
for p,wp in omega.items():
    for q,wq in omega.items():
        r=tuple(-x-y for x,y in zip(p,q))
        if r in u:
            P += I*wp.dot(u[r])*wq.dot(s.Matrix(r))
P=s.simplify(P)
H=s.simplify(P-nu*A)
assert s.simplify(P-sum(a[k].conjugate().dot(b[k]) for k in u))==0
assert s.simplify(sum(v.conjugate().dot(b[k]) for k,v in u.items()))==0
assert s.simplify(H-B/(4*nu)+nu*Z*Z/U+loss*B/(4*nu))==0
assert H>0 and loss<s.Rational(1,4) and loss==s.Rational("402453349282914623043689271971428224431/2773563263615447183584948580226241405196") and H==s.Rational("285768537602849795669554317294549/30761551212951881509000000000")
print(json.dumps(dict(H=str(H),delta=str(loss),H_over_P=str(H/P),nu=str(nu),outputs=len(b),verdict="PASS"),separators=(',',':')))
