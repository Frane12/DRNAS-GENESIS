"""A radial projection bound and a smooth 3D periodic countercontrol; no DNS."""
from fractions import Fraction as F
from random import Random
import argparse, hashlib, json, math, zipfile
from pathlib import Path
import numpy as np

DIGEST='974c8d8084b61a7dcf13e89d835c0802c9a1490c94f8e21d1088edbb90efc835'


def exact():
    rng=Random(26121411); checks=0
    for _ in range(1000):
        d=[F(rng.randrange(0,20),rng.randrange(1,8)) for i in range(8)]
        a=[F(rng.randrange(-20,21),rng.randrange(1,8)) for i in d]
        p=[F(rng.randrange(-10,11),rng.randrange(1,8)) for i in d]
        D=sum(d)
        if not D: continue
        ma=sum(x*y for x,y in zip(d,a))/D; mp=sum(x*y for x,y in zip(d,p))/D
        V=sum(x*(y-ma)**2 for x,y in zip(d,a)); Q=sum(x*(y-mp)**2 for x,y in zip(d,p))
        b=sum(x*(y-ma)*(z-mp) for x,y,z in zip(d,a,p))
        assert b*b<=V*Q; checks+=1
        assert b==sum(x*y*z for x,y,z in zip(d,a,p))-D*ma*mp; checks+=1
        if Q:
            assert V-b*b/Q==sum(x*((y-ma)-b*(z-mp)/Q)**2 for x,y,z in zip(d,a,p)); checks+=1
        else:
            assert b==0; checks+=1
    return checks


def counterexample():
    K=8; nu=F(1,100); c=nu**2/(16*K); A0=F(319,32); C0=F(279,256); q=F(3391,640)
    eta=(q-4)*A0/(12*C0)
    rr=lambda z:A0/(10+z); ww=lambda z:A0/(A0+z/2); ss=lambda z:C0/(A0+z/2)
    PP=lambda z:rr(z)*ss(z)
    fun=lambda z:rr(z)+ww(z)-1-eta
    lo,hi=F(1,25),F(1,20)
    assert fun(lo)>0>fun(hi)
    assert F(1,10)<PP(hi)<=PP(lo)<F(1,5)
    assert ss(lo)*(1-ww(hi))<PP(hi)
    xstar=q*K*K
    assert (250+9*349)/10==float(xstar)
    assert 2*(xstar-250)==18*(349-xstar)
    lowerD=nu*(349-xstar)*18*ww(hi)*F(31,256)/(10+hi)
    upperL=2*nu*xstar*PP(lo)*(hi/(10+hi)+1-ww(hi))
    alpha=F(25,594)/nu
    assert lowerD>F(1,50) and upperL<F(6,1000) and alpha>4
    assert (2*alpha-1)*lowerD-upperL>0
    # Root is defined exactly by the monotone rational equation. Bisection
    # only computes its floating representation for the convolution check.
    for i in range(90):
        mid=(lo+hi)/2
        if fun(mid)>0:lo=mid
        else:hi=mid
    z=float((lo+hi)/2); nu=float(nu); a=float(c)/z
    A=float(A0)*a; B=10*a; C=float(C0)*a; M=B+float(c)
    w=A/(A+float(c)/2); s=C/(A+float(c)/2); P=A/M*s; d=s*(1-w)
    root=float(xstar)
    G=lambda x:w*min(1,max(0,(x/(4*K*K)-1)/3))+d*min(1,max(0,(x/(K*K)-1)/3))-P*min(1,max(0,(4*x/(K*K)-1)/3))
    b={}
    def wave(k,v):
        b[k]=np.array(v,dtype=complex);b[tuple(-x for x in k)]=np.conj(b[k])
    wave((3,0,0),[0,.5j,0]);wave((0,0,3),[.05,0,0]);wave((15,5,0),[0,0,math.sqrt(a)]);wave((18,5,0),[0,0,3*math.sqrt(a)])
    N={}
    for p,up in b.items():
        assert abs(np.dot(p,up))<1e-14
        for l,ul in b.items():
            k=tuple(x+y for x,y in zip(p,l));N[k]=N.get(k,np.zeros(3,complex))-1j*np.dot(up,l)*ul
    for k,v in N.items():
        x=int(np.dot(k,k))
        if x:v-=np.array(k)*np.dot(k,v)/x
    T={};U={}
    for k,v in b.items():
        x=int(np.dot(k,k));U[x]=U.get(x,0)+np.vdot(v,v).real;T[x]=T.get(x,0)+np.vdot(v,N.get(k,np.zeros(3))).real
    assert abs(sum(T.values()))<1e-14 and abs(T[250]+15*a)<1e-14 and abs(T[349]-15*a)<1e-14
    ds={x:nu*(x-root)*G(x)*u/M for x,u in U.items()};js={x:G(x)*T[x]/M for x in U};D=sum(ds.values());J=sum(js.values());mean=J/(2*D)
    V=sum(ds[x]*(js[x]/(2*ds[x])-mean)**2 for x in ds if ds[x]>0)
    S=0.
    for k,v in N.items():
        x=int(np.dot(k,k));m=(x-root)*G(x)
        if m>0:S+=G(x)**2*np.vdot(v,v).real/(4*nu*M*m)
    L=2*nu*root*P*(float(c)/M+1-w);dp=J-D-L
    assert .1<P<.2 and dp>0 and V<1e-20 and S>0
    return dict(K=K,nu=nu,zeta=z,a=a,P=P,D=D,J=J,L=L,dp=dp,alpha=mean,radial_variance=V,source=S,energy=sum(U.values())/2,transfer=T,scope='one exact 3D periodic initial field, full sparse convolution; no assertion about an interval or R3')


def replay(path):
    with path.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==DIGEST
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None
        o=json.loads(z.read('signed10.json'))
    assert len(o['fields'])==len(o['shell_rows'])==9
    out=[]
    for f,r in zip(o['fields'],o['shell_rows']):
        assert f['tag']==r['tag'] and f['t']==r['t']
        a=r['rows'];D=np.array([v['D'] for v in a]);J=np.array([v['J'] for v in a]);G=np.array([v['G'] for v in a]);mu=J.sum()/(2*D.sum());alpha=np.divide(J,2*D,out=np.zeros_like(D),where=D>0);V=np.sum(D*(alpha-mu)**2)
        assert abs(V-f['radial'])<1e-10*max(1.,V)
        for eps in (.01,.05,.2):
            H=(D>0)&(abs(G)>=eps*abs(G).max());psi=np.divide(H.astype(float),G,out=np.zeros_like(G),where=H);avg=np.dot(D,psi)/D.sum();denom=np.dot(D,(psi-avg)**2);num=np.dot(J,psi)/2-mu*np.dot(D,psi);bound=num*num/denom if denom>0 else 0.
            assert bound<=V+1e-10
            out.append(dict(tag=f['tag'],t=f['t'],eps=eps,variance=float(V),bound=float(bound),fraction=float(bound/V) if V else 0.))
    return out

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    r=dict(exact_checks=exact(),counterexample=counterexample(),rows=replay(a.archive),global_R3='OPEN')
    a.out.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
    print('CONSERVATION01_FINAL',json.dumps(dict(exact_checks=r['exact_checks'],counterexample=r['counterexample'],nrows=len(r['rows']),fraction_range=[min(x['fraction'] for x in r['rows']),max(x['fraction'] for x in r['rows'])],global_R3='OPEN'),allow_nan=False))
