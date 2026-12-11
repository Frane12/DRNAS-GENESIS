#!/usr/bin/env python3
"""Independent rational full-space Picard-majorant audit, 2026-12-11.
Not DNS. All decisions use Fraction, not floats. No Core runtime imports.
"""
from fractions import Fraction as Q
from math import isqrt, comb, factorial
from itertools import product
import json
from pathlib import Path
NU=Q(2,25)
WIDTHS=(Q(1),Q(1),Q(3,2))
GRID=10**14

def up(x):
    return Q(-(-x.numerator*GRID//x.denominator), GRID)
def rootup(x):
    y=x*GRID**2; n=-(-y.numerator//y.denominator); r=isqrt(n)
    return Q(r+int(r*r<n),GRID)
def even(k):
    r=1
    for n in range(3,k+2,2):r*=n
    return Q(r)
def moment(k):
    return even(k) if k%2==0 else rootup(even(k-1)*even(k+1))
def add(*ps):
    return [sum((p[i] for p in ps if i<len(p)),Q(0)) for i in range(max(map(len,ps)))]
def mul(p,q):
    r=[Q(0)]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):r[i+j]+=x*y
    return r
def scale(p,c):return [c*x for x in p]
def primitive(p):return [Q(0)]+[v/(i+1) for i,v in enumerate(p)]
def evaluate(p,t):
    s=Q(0)
    for a in reversed(p):s=s*t+a
    return s

def bilinear(v,w,j):
    return add(*(scale(mul(v[i],w[j+1-i]),comb(j+1,i)) for i in range(j+2)))

def majorants(amp,order,angular):
    # E_sphere sin(theta)=pi/4 < 11/14; original uses 1.
    def combined(k):
        if angular == 'exact':
            if k%2:
                return 2**((k-1)//2)*factorial((k+1)//2)*rootup(Q(11,7))
            return Q(11,14)*even(k)
        return (Q(11,14) if angular else Q(1))*moment(k)
    prev=[[amp*combined(j+1)*sum(s**(-j-1) for s in WIDTHS)] for j in range(order+2)]
    if order==0:return mul(prev[0],prev[0]),bilinear(prev,prev,-1),prev[1]
    diff=[primitive(bilinear(prev,prev,j)) for j in range(order+1)]
    cur=[add(prev[j],diff[j]) for j in range(order+1)]
    for n in range(1,order):
        nxt=[primitive(add(bilinear(prev,diff,j),bilinear(diff,prev,j),bilinear(diff,diff,j))) for j in range(order+1-n)]
        assert all(not any(p[:n+1]) for p in nxt)
        prev,cur,diff=cur,[add(cur[j],p) for j,p in enumerate(nxt)],nxt
    F=add(bilinear(prev,diff,-1),bilinear(diff,prev,-1),bilinear(diff,diff,-1))
    assert not any(F[:order])
    return mul(cur[0],cur[0]),F,cur[1]

def expupper(a):
    # round exponent first, then Taylor with a geometric tail; a<=1/2.
    a=up(a); assert 0<=a<=Q(1,2)
    term=s=Q(1)
    for j in range(1,15):term*=a/j;s+=term
    return up(s+term*a/15/(1-a/16))

def certify(amp,order,T,angular,h=Q(1,1000)):
    m2,f,g=majorants(amp,order,angular)
    M,F,G=map(primitive,(m2,f,g))
    x=t=cost=gcost=Q(0); min_delta=Q(1); steps=0
    rows=[]
    while t<T:
        h1=min(h,T-t); tn=t+h1
        m=up(evaluate(M,tn)-evaluate(M,t)); r=up(evaluate(F,tn)-evaluate(F,t)); gg=up(evaluate(G,tn)-evaluate(G,t))
        cand=[]
        for delta in (Q(1,4),Q(1,10),Q(1,100)):
            ceiling=(1-delta)*NU
            if x>=ceiling:continue
            for fraction in (Q(1,16),Q(1,8),Q(1,4),Q(1,2),Q(3,4),Q(7,8)):
                b=x+fraction*(ceiling-x); a=m/(ceiling-b)
                if up(a)>Q(1,2):continue
                ee=expupper(a); xx=up(ee*(x+r))
                if xx<b:cand.append((xx,delta,b,ee,a))
        if not cand:break
        xx,delta,b,ee,a=min(cand)
        # independent checks, using different Taylor length for a lower (necessary) check,
        # and a geometric upper for the exact rounded-exponent exponential.
        aa=up(a)
        assert ee>=sum(aa**j/factorial(j) for j in range(15))+aa**15/factorial(15)/(1-aa/16)
        assert x<b<(1-delta)*NU and ee*(x+r)<=xx<b
        cost=up(cost+a*xx+r); gcost=up(gcost+gg); min_delta=min(min_delta,delta)
        rows.append([str(t),str(tn),str(delta),str(b),str(ee),str(xx)])
        x=xx;t=tn;steps+=1
    J=up(cost/(min_delta*NU)) if steps else None
    return dict(amp=str(amp),order=order,h=str(h),target=str(T),angular=angular,covered=str(t),error=str(x),passed=t==T,steps=steps,gradient_integral_upper=str(J+gcost) if J is not None else None,rows=rows)

def finite_checks():
    # Exhaustive integer energy states; loss is any decrease in total energy.
    # For q, all possibilities are a_i-a_(i-1)+h_i with h_i>=0 and h_i+d_i=loss.
    counts=0; masks=0; max_values={}
    for n in (3,5):
        for a0,b0 in product(range(4),repeat=2):
            E=a0+b0
            for mask in range(1,1<<n):
                m=sum(bool(mask&(1<<i)) and (i==0 or not mask&(1<<(i-1))) for i in range(n))
                bound=(b0+(m-1)*E) if mask&1 else m*E
                states={(a0,b0):0}
                for i in range(n):
                    new={}
                    for (a,b),score in states.items():
                        for aa in range(a+b+1):
                            for bb in range(a+b-aa+1):
                                loss=a+b-aa-bb
                                # If selected, maximize q using h=loss; else h arbitrary.
                                q=aa-a+loss
                                val=score+(q if mask&(1<<i) else 0)
                                new[aa,bb]=max(new.get((aa,bb),-10**9),val);counts+=1
                    states=new
                observed=max(states.values());assert observed==bound,(n,a0,b0,mask,observed,bound)
                masks+=1
    return dict(masks_and_initial_states=masks,dynamic_transitions=counts,status='PASS',scope='finite integer audit of general analytic bound; not PDE')

def main():
    cases=[]
    for angular in (False,True,"exact"):
        for order in (2,3,4):
            for T in (Q(1,10),Q(3,20),Q(1,5)):
                r=certify(Q(1,5),order,T,angular,h=Q(1,500));cases.append(r)
                print(angular,order,float(T),float(Q(r['covered'])),float(Q(r['error'])),r['passed'],flush=True)
    for order in (3,4):
        r=certify(Q(1,5),order,Q(1,5),"exact",h=Q(1,1000));cases.append(r)
        print('fine',order,float(Q(r['covered'])),float(Q(r['error'])),r['passed'],flush=True)
    result=dict(finite=finite_checks(),cases=cases,scope='Full-space norm envelopes for explicit Gaussian curl data; rational scalar audit; no DNS or general R3 proof')
    Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2));print(result['finite'])
if __name__=='__main__':main()
