"""Exact rational local Taylor sign certificate for finite unforced 3D Galerkin NSE.
All Fourier coefficients are purely imaginary, uhat(k)=i*v(k), v(-k)=-v(k).
Normalized torus L2 norm, cube |k_i|<=2; no aliasing, no continuum certification.
"""
from fractions import Fraction as Q
from itertools import product
from math import isqrt
import json
from pathlib import Path

MODES=set(product(range(-2,3),repeat=3)); MODES.remove((0,0,0))
ZERO=(Q(0),)*3

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def add(*fields):
    out={}
    for field in fields:
        for k,v in field.items():out[k]=tuple(a+b for a,b in zip(out.get(k,ZERO),v))
    return {k:v for k,v in out.items() if any(v)}
def scale(a,c):return {k:tuple(c*x for x in v) for k,v in a.items() if c and any(v)}
def visc(a,nu):return {k:tuple(-nu*dot(k,k)*x for x in v) for k,v in a.items()}
def bil(a,b):
    out={}
    for p,v in a.items():
        for q,w in b.items():
            k=tuple(x+y for x,y in zip(p,q))
            if k not in MODES:continue
            c=dot(q,v)
            if c:
                out[k]=tuple(x+c*y for x,y in zip(out.get(k,ZERO),w))
    for k,v in list(out.items()):
        d=dot(k,v)/Q(dot(k,k));out[k]=tuple(x-d*y for x,y in zip(v,k))
    return {k:v for k,v in out.items() if any(v)}
def inner(a,b,P=lambda k:Q(1)):
    return sum(P(k)*dot(v,b.get(k,ZERO)) for k,v in a.items())
def W(k):return min(Q(1),max(Q(0),Q(dot(k,k)-4,12)))
def V(k):return Q(dot(k,k)>=1)
def norm_up(a):
    # Exact rational upper square root, resolution 1e-6.
    x=inner(a,a); s=10**6; n=(x.numerator*s*s+x.denominator-1)//x.denominator
    t=isqrt(n);t+=t*t<n
    return Q(t,s)
def initial(sign=1):
    d={}
    for k,v in [((1,0,0),(0,1,1)),((0,2,0),(1,0,1)),((1,2,0),(2,-1,1)),((0,0,1),(1,1,0)),((1,0,1),(1,1,-1))]:
        v=tuple(Q(sign*x,8) for x in v);assert dot(k,v)==0
        d[k]=v;d[tuple(-x for x in k)]=tuple(-x for x in v)
    return d

def jet(u,nu):
    f=add(bil(u,u),visc(u,nu));g=add(bil(f,u),bil(u,f),visc(f,nu));j=add(bil(g,u),scale(bil(f,f),2),bil(u,g),visc(g,nu))
    def ej(P):return [inner(u,u,P)/2,inner(u,f,P),inner(f,f,P)+inner(u,g,P),3*inner(f,g,P)+inner(u,j,P)]
    B,F=ej(V),ej(W);q=[F[0]/B[0]]
    for n in range(1,4):
        from math import comb
        q.append((F[n]-sum(comb(n,i)*q[i]*B[n-i] for i in range(n)))/B[0])
    assert all(dot(k,v)==0 for a in [u,f,g,j] for k,v in a.items())
    assert inner(u,bil(u,u))==0
    return q,B,f

def certificate(u,nu,q,B,f,h):
    # 124 nonzero modes, sqrt(124)<12, max |k|<4; ||bil||<=48||a||||b||.
    C=Q(48);U=norm_up(u);L=2*C*U+12*nu
    if L*h>=1:return None
    A1=norm_up(f)/(1-L*h);A2=L*A1;A3=L*A2+2*C*A1*A1;A4=L*A3+6*C*A1*A2
    e1=U*A1;e2=A1*A1+U*A2;e3=3*A1*A2+U*A3;e4=3*A2*A2+4*A1*A3+U*A4
    b=B[0]-h*e1
    if b<=0:return None
    Q1=e1/b;Q2=(e2+2*Q1*e1)/b;Q3=(e3+3*Q1*e2+3*Q2*e1)/b;Q4=(e4+4*Q1*e3+6*Q2*e2+4*Q3*e1)/b
    p2=h*q[1]+h*h*q[2]/2;p3=p2+h**3*q[3]/6;r2=h**3*Q3/6;r3=h**4*Q4/24
    return dict(h=h,Bmin=b,Q3=Q3,Q4=Q4,P2=p2,P3=p3,R2=r2,R3=r3,margin2=abs(p2)-r2,margin3=abs(p3)-r3,sign2=(1 if p2>0 else -1) if abs(p2)>r2 else 0,sign3=(1 if p3>0 else -1) if abs(p3)>r3 else 0)

def encode(x):
    if isinstance(x,Q):return {'rational':str(x),'approx':float(x)}
    if isinstance(x,dict):return {k:encode(v) for k,v in x.items()}
    if isinstance(x,list):return [encode(v) for v in x]
    return x

def main():
    cases=[]
    for name,sign,nu in [('forward',1,Q(1,100)),('reverse',-1,Q(1,100)),('viscous',1,Q(1,2)),('critical',1,Q(5,72))]:
        u=initial(sign);q,B,f=jet(u,nu);records=[]
        for exponent in range(1,9):
            rec=certificate(u,nu,q,B,f,Q(1,10**exponent))
            if rec is not None:records.append(rec)
        best2=next((x for x in records if x['sign2']),None);best3=next((x for x in records if x['sign3']),None)
        cases.append(dict(name=name,nu=nu,initial_energy=inner(u,u)/2,nonlinear_norm_upper=norm_up(bil(u,u)),q=q,B=B[0],best2=best2,best3=best3,records=records))
        print(name,'qjet',list(map(float,q)),'h2',float(best2['h']) if best2 else None,'h3',float(best3['h']) if best3 else None,'sign',best3['sign3'] if best3 else None)
    Path(__file__).with_name('interval23_results.json').write_text(json.dumps(encode(cases),indent=2))
if __name__=='__main__':main()
