"""RAW-HEAT-WINDOW23: exact rational full viscous window certificates, T^3.
All numerical decisions rational. No finite spectral cutoff in the reference residual.
"""
from fractions import Fraction as F
from math import isqrt
from itertools import product
import json
from pathlib import Path
D=10**24
rho=F(1,16); c=1-rho; d=F(31,32); threshold=F(116,1000)
def up(x):
    x=F(x); return F(-((-x.numerator*D)//x.denominator),D)
def rt(x):
    x=F(x); n=isqrt(x.numerator*D*D//x.denominator);return F(n+(F(n,D)**2<x),D)
def expup(x):
    assert x>=0
    if x>=1:
        m=x.numerator//x.denominator+1
        return up(expup(x/m)**m)
    p=F(1); s=p
    for n in range(1,18):p*=x/n;s+=p
    return up(s+p*x/18/(1-x/19))
def J(rate,T):
    # integral of exp(-rate*t): upper via exp(x)<= (1-x/m)^(-m), x<m.
    x=rate*T;m=64
    assert 0<=x<m
    if x==0:return T
    return min(T,up((1-(1-x/m)**m)/rate))
def clip(x): return max(F(0),min(F(1),x))
def check_fourier(A,h,k):
    # i*a_q convention: N=i sum (a_p.q)a_q, then Leray.
    zero=(F(0),)*3
    modes={}
    for q,i,a in [((0,1,0),0,A),((0,0,k),1,h),((k+1,0,0),2,h)]:
        v=tuple(-a/2 if j==i else F(0) for j in range(3));modes[q]=v;modes[tuple(-x for x in q)]=tuple(-x for x in v)
    def dot(p,q):return sum(x*y for x,y in zip(p,q))
    # group by heat exponent r=|p|^2+|q|^2, so the check holds for all time.
    raw={}
    for p,v in modes.items():
        for q,w in modes.items():
            z=tuple(x+y for x,y in zip(p,q));r=dot(p,p)+dot(q,q);key=(r,z)
            b=dot(v,q);raw[key]=tuple(a+b*j for a,j in zip(raw.get(key,zero),w))
    raw={key:v for key,v in raw.items() if any(v)}
    assert all(dot(q,v)==0 and dot(q,q)==r for (r,q),v in raw.items()) # Leray is identity for heat center only
    groups={}
    for (r,q),v in raw.items():groups[r]=groups.get(r,F(0))+dot(v,v)
    expected={1+k*k:(A*h/2)**2,k*k+(k+1)**2:(h*h*k/2)**2,1+(k+1)**2:(A*h*(k+1)/2)**2}
    assert groups==expected and len(raw)==12
    return len(raw)
def trial(A,h,K,k,nu,soft=True):
    assert K>=3 and k>=K
    T=1/(nu*K*K)
    residual_modes=check_fourier(A,h,k)
    # v: three mutually orthogonal shear modes, heat evolution.
    G=up(A*J(nu,T)+h*k*J(nu*k*k,T)+h*(k+1)*J(nu*(k+1)**2,T))
    H=up(A*J(nu,T)+h*k*k*J(nu*k*k,T)+h*(k+1)**2*J(nu*(k+1)**2,T))
    rr=[(1+k*k,A*h/2),(k*k+(k+1)**2,h*h*k/2),(1+(k+1)**2,A*h*(k+1)/2)]
    I0=up(sum(amp*J(nu*r,T) for r,amp in rr)); I1=up(sum(rt(r)*amp*J(nu*r,T) for r,amp in rr))
    B0=h*h/2 # both high modes U=1; low U=0, K>=3
    E0=up(I0*expup(G)); E1=up((I1+H*E0)*expup(2*G))
    V1=clip((F(k*k,K*K)-1)/3)-rho;V2=clip((F((k+1)**2,K*K)-1)/3)-rho
    assert V1<=V2 and 2*k*k>d*K*K
    # Z_+ heat reference has zero discounted positive action since V1<=V2, and any negative term decays more slowly than positives.
    Z0=h*h*(V1+V2)/4
    CU=1 if soft else 4
    EU=min(E0,rt(CU)*E1/K);Habs=min(rt(c)*EU,rt(max(c/4,rho*CU))*E1/K)
    BU=h # sqrt(2 B0), decreasing
    VU=rt(h*h*(abs(V1)+abs(V2))/2)
    old=up(2*c*(BU*E0+E0*E0/2)/B0)
    new=up(2*min(c*(BU*EU+EU*EU/2),VU*Habs+Habs*Habs/2)/B0)
    assert new<=old
    # threshold rigor: exp(d) > 5th Taylor partial => lower bound for 1-exp(-d)
    assert F(3,16)*(1-1/(1+d+d*d/2+d**3/6+d**4/24+d**5/120))>threshold
    boot=8*E1<nu
    return dict(A=str(A),h=str(h),K=K,k=k,nu=str(nu),T=str(T),soft=soft,bootstrap=boot,old_pass=boot and old<threshold,new_pass=boot and new<threshold,positive_initial=Z0>0,old=str(old),new=str(new),E0=str(E0),E1=str(E1),G=str(G),H=str(H),I0=str(I0),I1=str(I1),Z0_over_B0=str(Z0/B0),residual_modes=residual_modes)
def main():
    params=[(A,h,K,k,nu) for A,h,K,nu in product([F(1,100),F(1,10),F(1,2),F(1)],[F(1,10000),F(1,100),F(1,20)],[4,8,16],[F(1,50),F(2,25)]) for k in (K,3*K//2,2*K)]
    def panel(soft):
        rows=[trial(*p,soft=soft) for p in params]
        valid=[r for r in rows if r['bootstrap']]; old=[r for r in valid if r['old_pass']]; new=[r for r in valid if r['new_pass']]; rescue=[r for r in new if not r['old_pass']]
        return dict(trials=len(rows),full_window_bootstrap=len(valid),old_pass=len(old),new_pass=len(new),rescued=len(rescue),positive_new=sum(r['positive_initial'] for r in new),positive_rescued=sum(r['positive_initial'] for r in rescue),rows=rows)
    result={'distinct_PDE_parameters':len(params),'soft':panel(True),'sharp':panel(False)}
    Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2)+'\n')
    print({k:({i:j for i,j in v.items() if i!='rows'} if isinstance(v,dict) else v) for k,v in result.items()})
    for name in ('soft','sharp'):
        print(name,trial(F(1,100),F(1,10000),4,4,F(1,50),soft=(name=='soft')))
if __name__=='__main__':main()
