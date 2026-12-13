"""Whole-space rational Gram enclosures of polynomial Gaussians, no spectral cut.
Unprojected residual norms are upper bounds for the full Leray residual.
"""
from fractions import Fraction as Q
from math import comb,factorial
from functools import lru_cache
from pathlib import Path
import json,sympy as sp
import composite37 as p
c=p.c; old=p.old; up=old.up
X=sp.Matrix(sp.symbols('x y z',real=True)); xyz=list(X)
def q(x):return Q(str(x))
def vec(x):return sp.Matrix([sp.Rational(v) for v in x])
@lru_cache(None)
def eneg(x):
    n=max(48,int(2*x)+20)
    val=sum(x**j/factorial(j) for j in range(n+1));tail=x**(n+1)/factorial(n+1)/(1-x/(n+2))
    return 1/(val+tail),1/val
@lru_cache(None)
def moment(k,m,b):
    return sum(Q(comb(k,2*j))*m**(k-2*j)*Q(factorial(2*j),factorial(j)*4**j)/b**j for j in range(k//2+1))
def term(center,beta,offset,fields):return tuple(map(q,center)),Q(beta),Q(offset),tuple(sp.Poly(z,*xyz) for z in fields)
def grad(t):
    center,beta,off,polys=t
    return term(center,beta,off,[sp.diff(f.as_expr(),x)-2*sp.Rational(beta)*(x-sp.Rational(m))*f.as_expr() for f in polys for x,m in zip(X,center)])
def multiply_interval(a,b):
    vals=[x*y for x in a for y in b];return min(vals),max(vals)
def gram(a,b):
    ca,ba,oa,pa=a;cb,bb,ob,pb=b
    beta=ba+bb;m=tuple((ba*x+bb*y)/beta for x,y in zip(ca,cb))
    expo=oa+ob+ba*bb/beta*sum((x-y)**2 for x,y in zip(ca,cb))
    coeff=Q(0)
    for fa,fb in zip(pa,pb):
        for k,v in (fa*fb).terms():
            if v:coeff+=q(v)*moment(k[0],m[0],beta)*moment(k[1],m[1],beta)*moment(k[2],m[2],beta)
    low=old.power_interval(c.PI_LO/beta,Q(3,2))[0];high=old.power_interval(c.PI_HI/beta,Q(3,2))[1]
    return multiply_interval((coeff,coeff),multiply_interval((low,high),eneg(expo)))
def norm_gram(terms):
    M=[[None]*len(terms) for t in terms]
    for i,a in enumerate(terms):
        for j in range(i+1):M[i][j]=M[j][i]=gram(a,terms[j])
    lo=sum(t[0] for row in M for t in row);hi=sum(t[1] for row in M for t in row)
    assert hi>=0
    low=old.root_interval(max(lo,0),2)[0];high=old.root_interval(hi,2)[1]
    tri=sum(old.root_interval(M[i][i][1],2)[1] for i in range(len(M)))
    return dict(norm=[low,high],triangle_upper=tri,gram=M,ratio_upper=high/tri if tri else Q(0))
def velocity(data,w):return [term(center,1/(2*w),0,[sp.Rational(A)*z for z in vec(axis).cross(X-vec(center))]) for A,axis,center in data]
def source(data,w):
    terms=velocity(data,w); f=[];T=[]
    for i,(ci,_,_,pi) in enumerate(terms):
        for j in range(i,len(terms)):
            cj,_,_,pj=terms[j];a=sp.Matrix([z.as_expr() for z in pi]);b=sp.Matrix([z.as_expr() for z in pj]); ri=X-vec(ci);rj=X-vec(cj)
            F=b.jacobian(X)*a-b*(rj.dot(a))/sp.Rational(w);tensor=a*b.T
            if i!=j:
                F+=a.jacobian(X)*b-a*(ri.dot(b))/sp.Rational(w);tensor+=b*a.T
            center=tuple((x+y)/2 for x,y in zip(ci,cj));offset=sum((x-y)**2 for x,y in zip(ci,cj))/(4*w)
            f.append(term(center,1/w,offset,F));T.append(term(center,1/w,offset,list(tensor)))
    return f,T
def velocity_norm(data,w,deriv=0):
    terms=velocity(data,w);terms=[grad(t) for t in terms] if deriv else terms
    n=norm_gram(terms);return [sum(t[k] for row in n['gram'] for t in row)/w**5 for k in (0,1)]
def source_norm(data,w):
    f,T=source(data,w);out={}
    for name,terms in [('L2',f),('gradient',[grad(t) for t in f]),('tensor',T)]:
        n=norm_gram(terms);n['norm']=[v/w**5 for v in n['norm']];n['triangle_upper']/=w**5
        n['gram']=[[[v/w**10 for v in t] for t in row] for row in n['gram']];out[name]=n
    return out
def datum(A,axis,center):return Q(A),tuple(map(Q,axis)),tuple(map(Q,center))
def main():
    base=[datum('.62',(0,0,1),(0,1,0)),datum('.62',(1,0,0),(0,-1,0))]
    cases={'parent':base,'generic3':[datum('.40',(0,0,1),(0,1,0)),datum('.45',(Q(3,5),0,Q(4,5)),(0,-1,0)),datum('.38',(0,1,0),(1,0,1))], 'generic4':[datum('.45',(0,0,1),(0,1,0)),datum('-.40',(Q(3,5),0,Q(4,5)),(0,-1,0)),datum('.32',(0,1,0),(1,0,1)),datum('.28',(Q(4,5),Q(3,5),0),(-1,0,0))]}
    rows=[]
    for name,data in cases.items():
        for w in [Q(1),Q(6,5)]:
            out=source_norm(data,w);rows.append(dict(name=name,w=w,data=[list(z) for z in data],values=out));print(name,float(w),[(k,float(v['norm'][1]),float(v['ratio_upper'])) for k,v in out.items()],flush=True)
    # Outward rational storage on grid 10^-22; calculations use exact fractions.
    def enc(x):
        if isinstance(x,Q):
            n=10**22;return {'lower':str(Q(x.numerator*n//x.denominator,n)),'upper':str(Q(-(-x.numerator*n//x.denominator),n)),'approx':float(x)}
        if isinstance(x,(tuple,list)):return [enc(z) for z in x]
        if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
        return x
    Path(__file__).with_name('gram38_results.json').write_text(json.dumps(enc(rows),indent=2))
if __name__=='__main__':main()
