"""Exact full periodic initial RHS for an active sharp/smooth donor contrast.
All Fourier coefficients are i*v, v real antisymmetric. No mode truncation.
"""
from fractions import Fraction as Q
import json
from pathlib import Path

def dot(a,b): return sum(x*y for x,y in zip(a,b))
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def scale(a,s): return tuple(x*s for x in a)
def clip(x): return min(Q(1),max(Q(0),x))
def neg(a): return scale(a,-1)
def make(m):
    p=(m-1,0,0); q=(2,2,0); r=add(p,q); h=(0,5*m,0)
    u={}
    for k,v in [(q,(1,-1,0)),(p,(0,0,1)),(r,(0,0,1)),(h,(0,0,1))]:
        u[k]=scale(v,Q(-1,2)); u[neg(k)]=neg(u[k])
    return u,p,q,r,h

def conv(u):
    out={}
    for p,v in u.items():
        for q,w in u.items():
            k=add(p,q)
            if k==(0,0,0): continue
            out[k]=add(out.get(k,(0,0,0)),scale(w,dot(v,q)))
    z={}
    for k,v in out.items():
        w=add(v,scale(k,-dot(k,v)/dot(k,k)))
        if any(w): z[k]=w
    return z

def test(m):
    assert m>=16
    u,p,q,r,h=make(m); f=conv(u); K=2*m; rho=Q(1,16); nu=Q(1,10000*m)
    assert all(dot(k,v)==0 and u[neg(k)]==neg(v) for k,v in u.items())
    assert all(dot(k,v)==0 and f[neg(k)]==neg(v) for k,v in f.items())
    E=lambda w:sum(w(k)*dot(v,v)/2 for k,v in u.items())
    D=lambda w:sum(w(k)*dot(k,k)*dot(v,v) for k,v in u.items())
    J=lambda w:sum(w(k)*dot(v,f.get(k,(0,0,0))) for k,v in u.items())
    one=lambda k:Q(1)
    W=lambda k:clip((Q(dot(k,k),K*K)-1)/3)
    sharp=lambda k:Q(dot(k,k)>=m*m)
    smooth=lambda k:clip((Q(dot(k,k),m*m)-1)/3)
    assert E(one)==Q(5,4) and J(one)==0
    assert J(lambda k:Q(k==p or k==neg(p)))==Q(m-1,4)
    assert J(lambda k:Q(k==r or k==neg(r)))==-Q(m-1,4)
    assert J(lambda k:Q(k==q or k==neg(q) or k==h or k==neg(h)))==0
    out={}
    for name,U,d in [('sharp',sharp,Q(31,32)),('smooth',smooth,Q(19,8))]:
        V=lambda k:W(k)-rho*U(k)
        B=E(U); F=E(W); Z=E(V); j=J(V); lam=d*nu*K*K; P=j-nu*D(V)+lam*Z
        assert F==Q(1,4) and Z>0 and Z==F-rho*B
        assert j==Q(m-1,64)*U(r)
        out[name]=dict(B=B,F=F,Z=Z,J=j,P=P,P_common_raw_lambda=j-nu*D(V)+Q(31,32)*nu*K*K*Z)
        if name=='smooth':
            x0=Q(19,16); R=sum((dot(k,k)-x0*K*K)*V(k)*dot(v,v) for k,v in u.items())
            assert all((dot(k,k)-x0*K*K)*V(k)>=0 for k in u)
            assert R>=Q(1215,128)*m*m and P==j-nu*R
        else: assert P>=j-nu*D(W)
    a,b=out['sharp'],out['smooth']; assert a['P']>0>b['P'] and a['P_common_raw_lambda']>0>b['P_common_raw_lambda']
    assert a['J']/b['J']==Q(3*m*m,2*m+5)
    return dict(m=m,K=K,nu=nu,E=E(one),rhs_modes=len(f),U_smooth_r=smooth(r),ratio=a['J']/b['J'],**out)

if __name__=='__main__':
    rows=[test(m) for m in [*range(16,257),512,1024,4096,16384]]
    for x in [rows[0],rows[16],rows[112],rows[-2],rows[-1]]:
        print(x['m'], 'J',float(x['sharp']['J']),float(x['smooth']['J']), 'P',float(x['sharp']['P']),float(x['smooth']['P']), 'ratio',float(x['ratio']))
    print(len(rows),'exact cases; full Fourier support, no time integration')
    (Path(__file__).parent/'results.json').write_text(json.dumps(rows,default=str,indent=2)+'\n')
