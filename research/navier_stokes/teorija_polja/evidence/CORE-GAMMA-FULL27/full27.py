"""Exact rational full periodic NSE local sign certificate, no spectral truncation of residual.
Uses sibling PROP25 exact Fourier convolution. See FULL27.md for analytic existence and error proof.
"""
from pathlib import Path
import sys,json
from math import comb,isqrt
HERE=Path(__file__).resolve().parent
for folder in ('CORE-GAMMA-PROP25','DRNAS_GAMMA_PROP25'):
    sys.path.insert(0,str(HERE.parent/folder))
import prop25 as m
Q=m.Q

def full(a,b):return m.add(m.conv(a,b),m.conv(a,b,'outside'))
def abs1(v):return sum(map(abs,v))
def moment(a,n):return sum(abs1(v)*sum(map(abs,k))**n for k,v in a.items())
def norm(a,order=0):
    z=sum((1+m.dot(k,k))**order*m.dot(v,v) for k,v in a.items())
    S=10**22;n=(z.numerator*S*S+z.denominator-1)//z.denominator;t=isqrt(n)
    return Q(t+(t*t<n),S)
def polyprod(a,b):
    return [sum(a[i]*b[n-i] for i in range(len(a)) if 0<=n-i<len(b)) for n in range(len(a)+len(b)-1)]
def polyval(a,t):return sum(x*t**i for i,x in enumerate(a))
def diff(a):return [(i+1)*v for i,v in enumerate(a[1:])]
def ep(p,W):return [sum(m.inner(p[i],p[n-i],W) for i in range(len(p)) if 0<=n-i<len(p))/2 for n in range(2*len(p)-1)]
def jet(u,nu):
    a=[u]
    for n in range(3):
        a.append(m.add(m.visc(a[n],nu),*(m.scale(full(a[i],a[n-i]),comb(n,i)) for i in range(n+1))))
    return a

def main():
    u=m.initial24();nu=Q(307194167423129,40651259904000000);a=jet(u,nu)
    p=[a[0],a[1],m.scale(a[2],Q(1,2)),m.scale(a[3],Q(1,6))]
    for v in p:assert all(m.dot(k,w)==0 and v.get(tuple(-x for x in k))==tuple(-x for x in w) for k,w in v.items())
    res=[]
    for n in range(7):
        r=m.add(m.scale(p[n+1],n+1) if n<3 else {},m.scale(m.visc(p[n],nu),-1) if n<4 else {},*(m.scale(full(p[i],p[n-i]),-1) for i in range(4) if 0<=n-i<4))
        res.append(r)
    assert all(not x for x in res[:3])
    R=[norm(x,1) for x in res];print('res H1',list(map(float,R)),flush=True)
    B=ep(p,m.V);F=ep(p,m.W)
    H=[a-b for a,b in zip(polyprod(diff(F),B),polyprod(F,diff(B)))]
    r0=Q(1,10);A0=sum(abs1(v)/(1-r0*sum(map(abs,k))) for k,v in u.items());U=m.norm(u)
    output=[]
    for h in (Q(1,100000),Q(1,10000),Q(1,5000),Q(1,1000)):
        if r0-2*A0*h<r0/2:continue
        P=polyval([norm(v) for v in p],h);P1=polyval([norm(v,1) for v in p],h)
        Pgrad=polyval([moment(v,1) for v in p],h);Phess=polyval([moment(v,2) for v in p],h)
        G=2*A0/r0+Pgrad+Phess
        if G*h>=1:continue
        Rbar=polyval(R[3:],h);E4=Rbar/(4*(1-G*h));e=E4*h**4
        Bmin=B[0]-sum(abs(v)*h**i for i,v in enumerate(B) if i);Bmax=P*P/2
        db4=(U+P)*E4/2;b=Bmin-db4*h**4
        if b<=0:continue
        qdiff4=db4/b
        gradU=P1+e; Nu=A0*gradU
        Np=polyval([moment(v,0) for v in p],h)*P1
        rateP=(P*Np+nu*P1*P1)/Bmin
        rateerr4=(E4*Nu+P*(A0+Pgrad)*E4+qdiff4*U*Nu+nu*((gradU+P1)*E4+qdiff4*gradU**2)+rateP*db4)/b
        patherr3=P*Rbar/Bmin
        assert H[0]>0
        Hslope=H[1]-sum(abs(v)*h**(i-1) for i,v in enumerate(H) if i>=2)
        slope=Hslope/Bmax**2-patherr3*h*h-rateerr4*h**3
        intercept=H[0]/Bmax**2
        dp=polyval(F,h)/polyval(B,h)-F[0]/B[0];qerr=qdiff4*h**4
        rec=dict(h=h,analytic_radius_lower=r0-2*A0*h,A0=A0,G=G,Rbar=Rbar,H1_error=e,Bmin=b,rate_intercept=intercept,rate_slope_lower=slope,endpoint_increment=dp,endpoint_q_error=qerr,endpoint_lower=dp-qerr,continuous_growth=(Hslope>0 and slope>0),p_support=[len(v) for v in p],residual_support=[len(v) for v in res]);output.append(rec)
        print('h',float(h),'error',float(e),'growth intercept',float(intercept),'slope',float(slope),'endpoint lower',float(dp-qerr),'pass',rec['continuous_growth'],flush=True)
    assert any(r['continuous_growth'] for r in output)
    (HERE/'full27_results.json').write_text(json.dumps(m.encode(dict(scope='full mean-zero periodic NSE, local analytic existence and H1 residual enclosure, no R3 or global claim',nu=nu,residual_H1_coefficients=R,results=output)),indent=2))
if __name__=='__main__':main()
