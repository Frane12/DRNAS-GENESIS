"""Exact rational certificate of the angular majorant on 0<=d,x<=1.
No external libraries. Polynomial coefficient bounds in Bernstein basis.
"""
from fractions import Fraction as F
from math import comb
import random, json

# Keys are (degree of d, degree of x).
def add(*ps):
    z={}
    for p in ps:
        for k,v in p.items(): z[k]=z.get(k,0)+v
    return {k:v for k,v in z.items() if v}
def scale(p,c):return {k:c*v for k,v in p.items() if c*v}
def mul(p,q):
    z={}
    for (i,j),v in p.items():
        for (k,l),w in q.items():z[i+k,j+l]=z.get((i+k,j+l),0)+v*w
    return {k:v for k,v in z.items() if v}
def power(p,n):
    z={(0,0):1}
    for _ in range(n):z=mul(z,p)
    return z

def polynomial_certificate(cnum=10,cden=3):
    one={(0,0):1};d={(1,0):1};x={(0,1):1}
    s=add(one,mul(d,x))
    N=add(mul(x,add(power(s,3),power(s,2),s)),power(s,4),one,scale(mul(power(d,3),add(s,one)),-1))
    p=add(scale(power(s,4),cnum*cnum),scale(mul(add(one,scale(power(x,2),-1)),power(N,2)),-cden*cden))
    n=max(i for i,j in p); m=max(j for i,j in p)
    B=[[sum((F(v*comb(i,k)*comb(j,l),comb(n,k)*comb(m,l)) for (k,l),v in p.items() if k<=i and l<=j),F(0)) for j in range(m+1)] for i in range(n+1)]
    # de Casteljau split exactly at 1/2, in each coordinate.
    def bisect(v):
        levels=[v]
        while len(levels[-1])>1:
            y=levels[-1];levels.append([(a+b)/2 for a,b in zip(y,y[1:])])
        return [y[0] for y in levels],[y[-1] for y in reversed(levels)]
    def split_x(B):
        pairs=[bisect(row) for row in B]
        return [[a for a,b in pairs],[b for a,b in pairs]]
    def split_d(B):
        return [list(map(list,zip(*q))) for q in split_x(list(map(list,zip(*B))))]
    stack=[(B,0)]; leaves=0;depth=0;minimum=None
    while stack:
        b,dep=stack.pop();lo=min(min(row) for row in b)
        if lo>=0:
            leaves+=1;depth=max(depth,dep);minimum=lo if minimum is None else min(minimum,lo)
        else:
            assert dep<12,'certificate unresolved'
            for half in split_d(b):
                for quarter in split_x(half):stack.append((quarter,dep+1))
    return {'numerator':cnum,'denominator':cden,'degrees':[n,m],'positive_leaf_boxes':leaves,'max_depth':depth,'min_bernstein_coefficient':str(minimum)}

def check_fixtures(n=10000):
    rng=random.Random(41612); count=0; max_sample=0.
    for _ in range(n):
        b=F(rng.randint(1,100),rng.randint(1,100)); d=F(rng.randint(1,1000),1000);x=F(rng.randint(0,1000),1000);s=1+d*x
        a=b*d;c=b*s;k=F(rng.randint(1,100),rng.randint(1,100));m=lambda r:r**3/(r*r+k*k)
        ma,mb,mc=map(m,(a,b,c));v=mc/mb;w=ma/mb
        # H^2 is squared norm of cross product (not quantile H).
        area2=((b+c)**2-a*a)*(a*a-(c-b)**2)/4
        coeff=(mc-mb)/a+(mc-ma)/b+(mb-ma)/c
        actual2=area2*coeff**2/(a*a*mb*mc)
        L=x*(s+1+1/s)+s*s+1/(s*s)-d**3*(1/s+1/(s*s))
        env2=(1-x*x)*L*L
        assert 0<=actual2<=env2<=F(100,9)
        max_sample=max(max_sample,float(actual2)**.5);count+=1
    return {'exact_fixtures':count,'maximum_sampled_actual_factor':max_sample}
if __name__=='__main__':
    print(json.dumps({**polynomial_certificate(),**check_fixtures()},indent=2))
