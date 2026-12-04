"""Exact Fourier pressure contribution to cross-scale strain gain derivative."""
import sympy as s
from collections import defaultdict
import json
I=s.I
nu=s.Rational(1,100)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def mul(a,c):return tuple(s.expand(c*x) for x in a)
def clean(d):return {k:tuple(s.expand(x) for x in v) for k,v in d.items() if any(s.expand(x)!=0 for x in v)}
def sumfield(*ds):
    c=defaultdict(lambda:[0,0,0])
    for d in ds:
        for k,v in d.items():
            for i in range(3):c[k][i]+=v[i]
    return clean(c)
def scale(a,c):return clean({k:mul(v,c) for k,v in a.items()})
def modes(rows):
    out={}
    for k,v,w in rows:
        k=tuple(k);a=s.Rational(1,2)*(1 if w=='cos' else -I)
        out[k]=mul(v,a);out[mul(k,-1)]=mul(v,s.conjugate(a))
    return clean(out)
def adv(a,b):
    c=defaultdict(lambda:[0,0,0])
    for k,u in a.items():
        for l,v in b.items():
            t=add(k,l);f=I*dot(u,l)
            if f==0:continue
            for j in range(3):c[t][j]+=f*v[j]
    return clean(c)
def ip(a,b):return s.expand(sum(dot(tuple(s.conjugate(x) for x in v),b.get(k,(0,0,0))) for k,v in a.items()))
def split(u,K):return ({k:v for k,v in u.items() if dot(k,k)<=K*K},{k:v for k,v in u.items() if dot(k,k)>K*K})
def gdot(l,h,lt,ht):return -ip(ht,adv(h,l))-ip(h,adv(ht,l))-ip(h,adv(h,lt))
def audit(rows,K=1):
    u=modes(rows);assert all(dot(k,v)==0 for k,v in u.items())
    l,h=split(u,K); U2=ip(h,h);G=-ip(h,adv(h,l))
    N=adv(u,u);pforce=clean({k:mul(k,s.expand(dot(k,v)/dot(k,k))) for k,v in N.items() if dot(k,k)>0});conv=scale(N,-1);visc=clean({k:mul(v,-nu*dot(k,k)) for k,v in u.items()});ut=sumfield(conv,pforce,visc)
    assert all(dot(k,v)==0 for k,v in ut.items())
    contrib=[]
    for force in (conv,pforce,visc,ut):
        lt,ht=split(force,K);contrib.append(gdot(l,h,lt,ht))
    assert sum(contrib[:3])==contrib[3]
    assert ip(h,split(pforce,K)[1])==0
    assert ip(u,ut)==-nu*sum(dot(k,k)*dot(tuple(s.conjugate(x) for x in v),v) for k,v in u.items())
    return dict(E=str(ip(u,u)/2),U2=str(U2),G=str(G),convection_Gdot=str(contrib[0]),pressure_Gdot=str(contrib[1]),viscous_Gdot=str(contrib[2]),total_Gdot=str(contrib[3]),pressure_gamma_dot=str(contrib[1]/U2) if U2 else None)
if __name__=='__main__':
    samples=[('witness',[((0,1,0),(1,0,0),'sin'),((2,0,1),(0,1,0),'cos'),((2,1,1),(-1,2,0),'cos')]),('four',[((0,1,1),(-1,-2,2),'cos'),((1,0,0),(0,0,2),'sin'),((1,1,0),(-2,2,-1),'sin'),((1,1,1),(2,-2,0),'cos')])]
    out=[]
    for (name,rows),expected in zip(samples,['29/135','-4/39']):
        for sign in (1,-1):
            r=audit([(k,tuple(sign*x for x in v),w) for k,v,w in rows]);assert r['pressure_gamma_dot']==expected
            out.append(dict(case=name,sign=sign,**r))
    A=s.Matrix([[-1,4],[0,-1]]);P=s.Matrix([[s.Rational(1,2),1],[1,s.Rational(9,2)]])
    assert P.det()>0 and P[0,0]>0 and A.T*P+P*A==-s.eye(2)
    x=s.Matrix([1,1]);assert 2*x.dot(A*x)==4
    print(json.dumps({'exact_pressure_audit':'PASS','cases':out,'linear_transient_control':'PASS','NHC_receipt':False},indent=2))
