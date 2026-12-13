"""Whole-space time-panel Gram bounds and full first Picard residual. No DNS."""
from fractions import Fraction as Q
from math import comb,factorial
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import json, argparse
import sympy as sp
import gram38 as g
c=g.c; old=g.old; up=old.up; sq=c.sq; nu=c.NU
X=g.X; xyz=list(X); z=sp.Symbol('zeta',positive=True)
D=g.datum
CASES={'parent':[D('.62',(0,0,1),(0,1,0)),D('.62',(1,0,0),(0,-1,0))], 'generic3':[D('.40',(0,0,1),(0,1,0)),D('.45',(Q(3,5),0,Q(4,5)),(0,-1,0)),D('.38',(0,1,0),(1,0,1))], 'generic4':[D('.45',(0,0,1),(0,1,0)),D('-.40',(Q(3,5),0,Q(4,5)),(0,-1,0)),D('.32',(0,1,0),(1,0,1)),D('.28',(Q(4,5),Q(3,5),0),(-1,0,0))]}
def poly(x):return sp.Poly(x,*xyz,z)
def term(center,off,fields):return tuple(center),Q(off),tuple(poly(x) for x in fields)
def make(data):
    vel=[(tuple(center),g.vec(axis).cross(X-g.vec(center))*sp.Rational(A)) for A,axis,center in data];f=[];T=[]
    for i,(ci,a) in enumerate(vel):
        for j in range(i,len(vel)):
            cj,b=vel[j]; ri=X-g.vec(ci);rj=X-g.vec(cj)
            F=b.jacobian(X)*a-z*b*rj.dot(a); ten=a*b.T
            if i!=j:F+=a.jacobian(X)*b-z*a*ri.dot(b);ten+=b*a.T
            center=tuple((x+y)/2 for x,y in zip(ci,cj));off=sum((x-y)**2 for x,y in zip(ci,cj))/4
            f.append(term(center,off,F));T.append(term(center,off,list(ten)))
    return f,T

def deriv(t,mode):
    center,off,polys=t
    def dx(p,i):return p.diff(xyz[i])-poly(2*z*(xyz[i]-sp.Rational(center[i])))*p
    if mode=='grad':out=[dx(p,i) for p in polys for i in range(3)]
    else:out=[sum((dx(dx(p,i),i) for i in range(3)),poly(0)) for p in polys]
    return center,off,tuple(out)
@lru_cache(None)
def moments(k,m):return tuple((j,Q(comb(k,2*j))*m**(k-2*j)*Q(factorial(2*j),factorial(j)*8**j)) for j in range(k//2+1))
@lru_cache(None)
def monom(k,l,n,m):
    out=defaultdict(Q)
    for a,x in moments(k,m[0]):
        for b,y in moments(l,m[1]):
            for d,z in moments(n,m[2]):out[a+b+d]+=x*y*z
    return tuple((i,v) for i,v in out.items() if v)

def coeff_pair(a,b):
    ca,oa,pa=a;cb,ob,pb=b;m=tuple((x+y)/2 for x,y in zip(ca,cb));off=oa+ob+sum((x-y)**2 for x,y in zip(ca,cb))/2
    out=defaultdict(Q)
    for x,y in zip(pa,pb):
        for (i,j,k,n),v in (x*y).terms():
            if not v:continue
            v=Q(int(v.p),int(v.q))
            for d,w in monom(i,j,k,m):out[n-d]+=v*w
    return off,{i:v for i,v in out.items() if v}
def groups(terms):
    acc=defaultdict(lambda:defaultdict(Q));diag=[]
    for i,a in enumerate(terms):
        for j,b in enumerate(terms[:i+1]):
            off,p=coeff_pair(a,b)
            if i==j:diag.append({off:p})
            for n,v in p.items():acc[off][n]+=(1 if i==j else 2)*v
    return {off:{i:v for i,v in p.items() if v} for off,p in acc.items()},diag

def compile_case(data):
    f,T=make(data);out=[]
    for j in range(3):
        out.append(groups(f))
        if j<2:out.append(groups([deriv(t,'grad') for t in f]));f=[deriv(t,'lap') for t in f]
    out.append(groups(T));return out

def mul(a,b):return g.multiply_interval(a,b)
@lru_cache(None)
def expi(a,b):return g.eneg(b)[0],g.eneg(a)[1]
# Bernstein range of Laurent polynomial after clearing negative powers.
def bern(p,l,r):
    if not p:return Q(0),Q(0)
    shift=min(min(p),0);n=max(p)-shift;h=r-l
    a=[sum(v*comb(k-shift,i)*l**(k-shift-i)*h**i for k,v in p.items() if k-shift>=i) for i in range(n+1)]
    b=[sum(a[i]*Q(comb(k,i),comb(n,i)) for i in range(k+1)) for k in range(n+1)]
    return mul((min(b),max(b)),(r**shift,l**shift))
@lru_cache(None)
def factor(l,r):
    return (old.power_interval(l,Q(17,2))[0]*old.power_interval(c.PI_LO/2,Q(3,2))[0],old.power_interval(r,Q(17,2))[1]*old.power_interval(c.PI_HI/2,Q(3,2))[1])
def norm2(gs,wl,wr):
    l,r=1/wr,1/wl;bounds=[mul(bern(p,l,r),expi(off*l,off*r)) for off,p in gs.items()]
    lo=sum(x[0] for x in bounds);hi=sum(x[1] for x in bounds);assert hi>=0
    return mul((max(Q(0),lo),hi),factor(l,r))
def norms(comp,wl,wr):return tuple(up(sq(norm2(gs,wl,wr)[1])) for gs,diag in comp)

def run(data,comp,h=Q('.005'),T=Q('.1'),scale=Q(1)):
    # All actual vortex components included in v; full first Picard correction d uses P of entire source.
    A=sum(abs(x[0])*sq(sum(y*y for y in x[1])) for x in data)*scale
    a=b=t=Q(0);Ds=[Q(0)]*5;rows=[]
    while t<T:
        h1=min(h,T-t);wl=1+2*nu*t;wr=1+2*nu*(t+h1)
        n=norms(comp,wl,wr);n=[up(v*scale**2) for v in n];nextD=[up(x+h1*y) for x,y in zip(Ds,n[:5])]
        M=[up(sq(nextD[j+1]*nextD[j+2]/(2*c.PI_LO))) for j in range(3)]
        pw=lambda p:old.negpow(wl,p)
        V=Q('.607')*A*pw(2);G=Q('1.733')*A*pw(Q(5,2));H0=Q('1.8')*A*pw(3)
        s=Q('.36788')*A*pw(Q(5,2))+M[1];H=H0+M[2]
        d0,d1,d2=nextD[:3];r0=V*d1+G*d0+M[0]*d1;r1=2*G*d1+V*d2+H0*d0+M[1]*d1+M[0]*d2;rm=(2*V+M[0])*d0
        aw=min(up(old.ex(s*h1)*(a+h1*r0)),up(sq(old.ex(2*s*h1)*(a*a+h1*rm*rm/(2*nu)))))
        k=2*s;cc=up(H*aw+r1);bw=up(old.ex(k*h1)*(b+h1*cc))
        if aw*bw>=c.LIMIT:break
        theta=up(sq(aw*bw/c.LIMIT))
        if theta>=1:break
        if aw==0:be=Q(0)
        else:
            d=nu*(1-theta)/aw**2;f=k*b+cc-d*b**3;L=k-3*d*b*b
            I=h1*old.ex(max(L,0)*h1) if f>=0 else h1/(1+max(-L,0)*h1)
            be=up(min(bw,b+f*I));assert be>=0
        a,b,Ds,t=aw,be,nextD,t+h1
        # No arbitrary symmetry assumption. Reference norm via exact heat Gram plus triangle for correction.
        P=sq(g.velocity_norm(data,wr)[1])*scale;P1=sq(g.velocity_norm(data,wr,1)[1])*scale
        gate=up(c.mstar*(P+d0+a)*(P1+d1+b)/(2*nu**2))
        rows.append(dict(t=t,a=a,b=b,b_window=bw,theta=theta,D=Ds[:],source=n,r0=r0,r1=r1,dual=rm,gate=gate))
    return dict(scale=scale,T=t,windows=len(rows),rows=rows)

def enc(x):
    if isinstance(x,tuple):return [enc(v) for v in x]
    if isinstance(x,list):return [enc(v) for v in x]
    if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
    return old.enc(x)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--case',choices=CASES);args=ap.parse_args();out=[]
    for name,data in CASES.items():
        if args.case and args.case!=name:continue
        comp=compile_case(data);print('compiled',name,flush=True)
        checks=[]
        for w in (Q(1),Q(6,5)):
            direct=g.source_norm(data,w)
            for idx,key in ((0,'L2'),(1,'gradient'),(5,'tensor')):
                lo,hi=norm2(comp[idx][0],w,w);v=direct[key]['norm'];assert lo<=v[1]**2 and hi>=v[0]**2
        for i in range(10):
            wl=1+Q(i,50);wr=wl+Q(1,50);nr=norms(comp,wl,wr)
            tr=[sum(sq(norm2(d,wl,wr)[1]) for d in diag) for gs,diag in comp]
            for w in (wl,(wl+wr)/2,wr):
                for j in (0,1,5):assert norm2(comp[j][0],w,w)[0]<=nr[j]**2
            checks.append(dict(wl=wl,wr=wr,norms=nr,triangle=tr))
        runs=[run(data,comp,T=Q('.1'),scale=Q(1)),run(data,comp,T=Q('.1'),scale=Q('1.3'))]
        print(name,'ratios max',[max(float(x['norms'][j]/x['triangle'][j]) for x in checks) for j in (0,1,5)],'runs',[(float(x['scale']),float(x['T']),x['windows'],float(x['rows'][-1]['gate']) if x['rows'] else None) for x in runs],flush=True)
        out.append(dict(name=name,checks=checks,runs=runs));Path(__file__).with_name('interval39_results.json').write_text(json.dumps(enc(out),indent=2))
if __name__=='__main__':main()
