#!/usr/bin/env python3
"""Exact arithmetic replay of a smooth R3 initial-field flux obstruction.
Not a native decision, time evolution, or continuum proof checker.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial, prod
from pathlib import Path
import argparse, copy, hashlib, json

ZERO=(0,0,0)
def add(*ps):
    out={}
    for p in ps:
        for k,v in p.items(): out[k]=out.get(k,0)+v
    return {k:v for k,v in out.items() if v}
def scale(p,c): return {k:c*v for k,v in p.items() if c*v}
def mul(p,q):
    out={}
    for a,v in p.items():
        for b,w in q.items():
            k=tuple(i+j for i,j in zip(a,b));out[k]=out.get(k,0)+v*w
    return {k:v for k,v in out.items() if v}
def deriv(p,i):
    out={}
    for k,v in p.items():
        if k[i]:
            a=list(k);a[i]-=1;out[tuple(a)]=v*k[i]
    return out
def df(n): return prod(range(n,0,-2))
def spherical(p):
    out={}
    for k,v in p.items():
        if any(i%2 for i in k): continue
        j=sum(k)//2
        out[j]=out.get(j,F(0))+F(v*prod(df(i-1) for i in k),df(2*j+1))
    return {j:v for j,v in out.items() if v}
def req(ok,msg):
    if not ok: raise ValueError(msg)

def primary():
    one={ZERO:1};x,y,z=({tuple(int(i==j) for i in range(3)):1} for j in range(3));X=(x,y,z)
    a=add(mul(x,x),mul(y,y));b=mul(z,z)
    V=(mul(x,add(one,scale(b,-1))),mul(y,add(one,scale(b,-1))),mul(z,add(a,scale(one,-2))))
    J=[[add(deriv(V[i],j),scale(mul(V[i],X[j]),-1)) for j in range(3)] for i in range(3)]
    req(not add(*(J[i][i] for i in range(3))),'divergence')
    q=add(*(mul(J[i][j],J[j][i]) for i,j in product(range(3),repeat=2)))
    sq=add(a,scale(b,-2));m=spherical(mul(sq,q))
    # sq(x)=r^2 n.S.n; divide by r^2 when forming angular moment.
    coeff={j-1:v for j,v in m.items()}
    req(coeff and min(coeff)>=1,'pressure PV cancellation')
    return coeff

def independent():
    # Explicit q(r,mu) with mu=z/r, independently derived via axial symmetry.
    # Entries (power of r^2, power of mu^2, coefficient).
    terms=[(3,2,-2),(2,2,20),(3,1,2),(2,1,-16),(1,1,-6),(2,0,2),(1,0,-6),(0,0,6)]
    out={}
    for j,k,c in terms:
        out[j]=out.get(j,F(0))+c*(F(1,2*k+1)-F(3,2*k+3))
    return {j:v for j,v in out.items() if v}

def values(c):
    # Hessian contraction: 3 int exp(-r^2) sum c_j r^(2j) dr/r.
    h=F(3,2)*sum(v*factorial(j-1) for j,v in c.items())
    kinetic=F(6,30);flux=(F(-6)+h)/15
    return h,kinetic,flux,-flux/kinetic

def replay(row):
    req(row['scope']=='R3_SCHWARTZ_INITIAL_FIELD_ONLY' and row['native_new_decision']=='NOT_RUN' and row['universal_regularity']=='UNKNOWN','scope')
    c={int(j):F(v) for j,v in row['angular'].items()}
    req(c==independent()==primary(),'angular replay')
    h,k,f,ratio=values(c)
    req((h,k,f,ratio)==(F(12,7),F(1,5),F(-2,7),F(10,7)),'exact constants')
    req([F(row[x]) for x in ('hessian_contraction','K_over_4pi_r5_limit','F_over_4pi_r5_limit','minus_F_over_K_limit')]==[h,k,f,ratio],'value replay')
    req(row['initial_field_obstruction']=='ENERGY_ONLY_INSTANTANEOUS_CAP_REFUTED_SCOPED','verdict')

def run():
    c=primary();h,k,f,ratio=values(c)
    row=dict(scope='R3_SCHWARTZ_INITIAL_FIELD_ONLY',angular={str(j):str(v) for j,v in c.items()},hessian_contraction=str(h),K_over_4pi_r5_limit=str(k),F_over_4pi_r5_limit=str(f),minus_F_over_K_limit=str(ratio),initial_field_obstruction='ENERGY_ONLY_INSTANTANEOUS_CAP_REFUTED_SCOPED',native_new_decision='NOT_RUN',continuous_R3_trajectory='NOT_COMPUTED',independent_analytic_review='PENDING',universal_regularity='UNKNOWN')
    replay(row)
    n=0
    for l in map(F,(1,2,3,4,8,16,32,64)):
        b=l*l;A=l**3
        req(A*A/b**3==1 and A**3/b**2==l**5,'fixed energy scaling');n+=1
    bad=0
    for key,v in [('scope','T3'),('angular',{'1':'0'}),('hessian_contraction','0'),('F_over_4pi_r5_limit','2/7'),('minus_F_over_K_limit','0'),('native_new_decision','SAT'),('universal_regularity','SAT'),('initial_field_obstruction','GLOBAL_REFUTED')]:
        test=copy.deepcopy(row);test[key]=v
        try: replay(test)
        except (ValueError,KeyError,TypeError,ZeroDivisionError):bad+=1
        else: raise AssertionError('tamper accepted: '+key)
    row.update(scaling_fixtures=n,negative_controls=bad,arithmetic_replay='PASS',source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    return row

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path);a=p.parse_args();row=run();line=json.dumps(row,sort_keys=True)
    print('FEEDING_OBSTRUCTION02_EXACT',line)
    if a.out:
        a.out.mkdir(parents=True,exist_ok=True);(a.out/'summary.json').write_text(line+'\n')
