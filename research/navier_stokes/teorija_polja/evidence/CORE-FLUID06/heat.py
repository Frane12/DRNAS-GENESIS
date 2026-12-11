#!/usr/bin/env python3
"""Exact full-space heat-decaying Gaussian Picard norms. Not DNS."""
from fractions import Fraction as Q
from math import isqrt, comb, factorial
import json,sys,hashlib
from pathlib import Path
GRID=10**14
WIDTHS=(Q(1),Q(1),Q(3,2))
def up(x):
    x=Q(x); return Q(-(-x.numerator*GRID//x.denominator), GRID)
def rootup(x):
    y=x*GRID**2; n=-(-y.numerator//y.denominator); r=isqrt(n)
    return Q(r+int(r*r<n),GRID)
def even(k):
    r=1
    for n in range(3,k+2,2):r*=n
    return Q(r)
def moment(k):
    return 2**((k-1)//2)*factorial((k+1)//2)*rootup(Q(11,7)) if k%2 else Q(11,14)*even(k)
def H(amp,nu,t,j,heat=True):
    k=j+4
    def fac(s):
        q=s*s+2*nu*t if heat else s*s
        x=Q(1)/q**(k//2)
        if k%2:x*=rootup(1/q)
        return s**3*x
    return up(amp*moment(j+1)*sum(fac(s) for s in WIDTHS))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def normadd(a,b):return [add(x,y) for x,y in zip(a,b)]
def iprod(a,b):return (2*a[0]*b[0]+a[0]*b[1]+a[1]*b[0]+2*a[1]*b[1])/6
def Bint(a,b,j):return sum(comb(j+1,i)*iprod(a[i],b[j+1-i]) for i in range(j+2))
def Bmax(a,b,j):return sum(comb(j+1,i)*max(a[i])*max(b[j+1-i]) for i in range(j+2))
def expupper(a):
    a=up(a); assert 0<=a<=Q(1,2)
    term=s=Q(1)
    for j in range(1,15):term*=a/j;s+=term
    return up(s+term*a/15/(1-a/16))
def compare(x,nu,m2,f,kappa=Q(1),deltas=(Q(1,4),Q(1,10),Q(1,100))):
    cand=[]
    for delta in deltas:
        c=(1-delta)*nu/kappa
        if x>=c:continue
        for frac in (Q(1,16),Q(1,8),Q(1,4),Q(1,2),Q(3,4),Q(7,8)):
            b=x+frac*(c-x); a=kappa*m2/(c-b)
            if up(a)>Q(1,2):continue
            ee=expupper(a); xx=up(ee*(x+f))
            if xx<b:cand.append((xx,delta,b,ee,a))
    if not cand:return None
    xx,delta,b,ee,a=min(cand)
    assert x<b<(1-delta)*nu/kappa and ee*(x+f)<=xx<b
    return xx,delta,b,ee,a
def positive(a):return [a[0],max(Q(0),a[1]-a[0])]
def pmul(a,b):
    r=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):r[i+j]+=x*y
    return r
def padd(a,b):return [x+y for x,y in zip(a,b)]
def pscale(a,s):return [x*s for x in a]
def native_segment(p,dif,dt,kappa,order):
    # Scaled fields w=kappa*u, r=kappa*p, nonlinear coefficient 1/kappa.
    m=positive(p[-1][0]); g=positive(p[-1][1])
    f=padd(pscale(pmul(positive(p[-2][0]),positive(dif[-1][0])),Q(2)),pmul(positive(dif[-1][0]),positive(dif[-1][0]))) if order else pmul(m,m)
    return dict(duration=str(dt),m2=[str(up(x*kappa*kappa)) for x in pmul(m,m)],f=[str(up(x*kappa*kappa)) for x in f],g1=[str(up(x*kappa)) for x in g],jump='0')
def run(amp,nu,order,T,h,heat=True,direct=True,extra=False,kappa=Q(1,2),export_native=False):
    # Store separate endpoint integral and whole-segment upper affine path.
    D=[None]+[[Q(0)]*(order+2-n) for n in range(1,order+1)]
    L=[None]+[[Q(0)]*(order+2-n) for n in range(1,order+1)]
    x=t=cost=gcost=Q(0); minimum=Q(1); rows=[]; segments=[]
    deltas=(Q(1,4),Q(1,10),Q(1,100),Q(1,1000)) if extra else (Q(1,4),Q(1,10),Q(1,100))
    while t<T:
        dt=min(h,T-t); tn=t+dt
        H0=[H(amp,nu,t,j,heat) for j in range(order+2)]
        H1=[H(amp,nu,tn,j,heat) for j in range(order+2)]
        base=list(zip(H0,H1)); p=[base]; dif=[None]
        for n in range(1,order+1):
            old=D[n]; oldl=L[n]; last=p[n-1]
            new=[]; newl=[]; path=[]; pathl=[]
            for j in range(len(old)):
                if n==1:
                    rate=Bint(base,base,j); sup=Bmax(base,base,j)
                else:
                    pp,dd=p[n-2],dif[n-1]
                    rate=Bint(pp,dd,j)+Bint(dd,pp,j)+Bint(dd,dd,j)
                    sup=Bmax(pp,dd,j)+Bmax(dd,pp,j)+Bmax(dd,dd,j)
                new.append(up(old[j]+dt*kappa*rate))
                newl.append(up(oldl[j]+dt*kappa*Bint(last,last,j)))
                path.append(up(old[j]+dt*kappa*sup))
                pathl.append(up(oldl[j]+dt*kappa*Bmax(last,last,j)))
            dif.append(list(zip(old,path))); D[n]=new; L[n]=newl
            cumulative=normadd(last,dif[n]); direct_p=normadd(base,list(zip(oldl,pathl)))
            p.append([min((v,w),key=lambda x:sum(x)) if direct else v for v,w in zip(cumulative,direct_p)])
        m2=up(dt*iprod(p[-1][0],p[-1][0]))
        f=up(kappa*dt*(2*iprod(p[-2][0],dif[-1][0])+iprod(dif[-1][0],dif[-1][0]))) if order else up(kappa*m2)
        g=up(dt*sum(p[-1][1])/2)
        c=compare(x,nu,m2,f,kappa,deltas)
        if c is None:break
        xx,delta,b,ee,a=c
        cost=up(cost+a*xx+f);gcost=up(gcost+g);minimum=min(minimum,delta)
        rows.append(dict(t=str(t),tn=str(tn),m2=str(m2),f=str(f),g=str(g),x=str(x),upper=str(xx),delta=str(delta),barrier=str(b),exp=str(ee)))
        if export_native:segments.append(native_segment(p,dif,dt,kappa,order))
        x=xx;t=tn
    result=dict(amp=str(amp),nu=str(nu),order=order,target=str(T),h=str(h),heat=heat,direct=direct,extra=extra,kappa=str(kappa),covered=str(t),error=str(x),passed=t==T,gradient_upper=str(up(cost/(nu*minimum))+gcost) if rows else None,steps=len(rows),rows=rows)
    if export_native:
        assert len(segments)<=128 and t==T
        identity=dict(amp=str(amp),nu=str(nu),order=order,T=str(T),h=str(h),kappa=str(kappa),geometry='CORE-FLUID03 axes and centers; widths 1,1,3/2',generator=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),segments=segments)
        sha=hashlib.sha256(json.dumps(identity,sort_keys=True,separators=(',',':')).encode()).hexdigest()
        result['native_task']=dict(kind='ns_residual',viscosity=str(nu),initial_error='0',segments=segments,source=dict(id='R3 symmetric scaled fields w=u/2,r=p2/2; nonlinear coefficient 2; original full residual /2',sha256=sha,domain='R3',norms='full_chi_euclidean'),max_halvings=10)
    return result
def main():
    cases=[]
    for order in (3,4,5):
        for heat,direct,kappa in ((False,False,Q(1)),(True,False,Q(1)),(True,True,Q(1,2))):
            r=run(Q(1,5),Q(2,25),order,Q(4,5),Q(1,1000),heat,direct,False,kappa)
            cases.append(r);print({k:v for k,v in r.items() if k!='rows'},flush=True)
    for order,h,heat,kappa,T in [(2,Q(1,1000),False,Q(1,2),Q(4,5)),(2,Q(1,1000),True,Q(1,2),Q(4,5)),(2,Q(1,2000),True,Q(1,2),Q(4,5)),(2,Q(1,1000),True,Q(1,2),Q(1,5)),(2,Q(1,1000),True,Q(1,2),Q(2,5)),(2,Q(1,1000),True,Q(1,2),Q(9,20)),(3,Q(1,1000),True,Q(1,2),Q(9,20))]:
        r=run(Q(1,5),Q(2,25),order,T,h,heat,True,False,kappa);cases.append(r);print({k:v for k,v in r.items() if k!='rows'},flush=True)
    native=run(Q(1,5),Q(2,25),2,Q(2,5),Q(1,200),True,True,False,Q(1,2),True)
    task=native.pop('native_task');cases.append(native)
    Path(__file__).with_name('native_task.json').write_text(json.dumps(task,indent=2))
    Path(__file__).with_name('results.json').write_text(json.dumps(cases,indent=2))
if __name__=='__main__':main()
