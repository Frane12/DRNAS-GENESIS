"""Full untruncated first-Picard heat reference, rational certificate on normalized T^3.
Requires unchanged WINDOW23 check.py. All certificate decisions are Fraction arithmetic.
"""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from math import factorial
from pathlib import Path
import json
from check import up,rt,expup,clip,rho,c,d,threshold,trial as heat_trial
ZERO=(F(0),)*3

def dot(x,y):return sum(a*b for a,b in zip(x,y))
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def mul(s,x):return tuple(s*a for a in x)
def q2(q):return dot(q,q)
def clean(a):return {key:v for key,v in a.items() if any(v)}
def verify(a):
    for (j,r,q),v in a.items():
        assert j>=0 and r>=0 and q2(q)>0 and dot(q,v)==0
        assert a[(j,r,mul(-1,q))]==mul(-1,v)

def conv(a,b):
    raw={}
    for (i,r,p),v in a.items():
        for (j,s,q),w in b.items():
            k=add(p,q); l=(i+j,r+s,k)
            raw[l]=add(raw.get(l,ZERO),mul(dot(v,q),w))
    out={}
    for l,v in clean(raw).items():
        q=l[2]; rr=q2(q); assert rr>0
        out[l]=add(v,mul(-dot(q,v)/rr,q))
    out=clean(out);verify(out);return out

def initial(A,h,k):
    out={}
    for q,i,a in [((0,1,0),0,A),((0,0,k),1,h),((k+1,0,0),2,h)]:
        v=tuple(-a/2 if j==i else F(0) for j in range(3));out[(0,q2(q),q)]=v;out[(0,q2(q),mul(-1,q))]=mul(-1,v)
    verify(out);return out

@lru_cache(None)
def decayup(x):
    assert x>=0
    # (1+x/64)^64 <= exp(x). Reciprocal is a rational upper bound.
    return up((1+x/64)**(-64))
@lru_cache(None)
def moment(j,rate,T):
    assert j>=0 and rate>0 and T>0
    # Integrate t^j exactly on each subinterval, bound decreasing exponential by left endpoint.
    m=32; dt=T/m
    S=sum(decayup(rate*i*dt)*(((i+1)*dt)**(j+1)-(i*dt)**(j+1))/(j+1) for i in range(m))
    return up(min(S,T**(j+1)/(j+1),F(factorial(j))/rate**(j+1)))
@lru_cache(None)
def peak(j,rate,T):
    if j==0:return F(1)
    t=min(T,F(j)/rate)
    return up(t**j*decayup(rate*t))

def groups(a,p):
    g={}
    for (j,r,q),v in a.items():g[j,r]=g.get((j,r),F(0))+q2(q)**p*dot(v,v)
    return g

def integral_norm(a,p,nu,T):return up(sum(rt(s)*moment(j,nu*r,T) for (j,r),s in groups(a,p).items()))
def derivative_integral(a,p,nu,T):return up(sum(rt(q2(q)**p*dot(v,v))*moment(j,nu*r,T) for (j,r,q),v in a.items()))

def weight(q,K,soft):
    x=F(q2(q),K*K); U=clip((4*x-1)/3) if soft else F(x>=F(1,4)); W=clip((x-1)/3);return U,W-rho*U

def calc(A,h,K,k,nu):
    T=1/(nu*K*K); a=initial(A,h,k); n=conv(a,a)
    # Resonant first Duhamel term: each generated exponent equals output squared frequency.
    assert all(j==0 and r==q2(q) for j,r,q in n) and len(n)==12
    b={(1,r,q):v for (_,r,q),v in n.items()};verify(b)
    assert set(q for _,_,q in a).isdisjoint(q for _,_,q in b)
    v={**a,**b}; verify(v)
    nonlinear=conv(v,v);assert {key:x for key,x in nonlinear.items() if key[0]==0}==n
    f={key:mul(-1,x) for key,x in nonlinear.items() if key[0]>0};verify(f)
    assert {j for j,_,_ in f}=={1,2}
    # Full residual includes EVERY Fourier output; no Galerkin cutoff.
    I0=integral_norm(f,0,nu,T);I1=integral_norm(f,1,nu,T)
    G=derivative_integral(v,1,nu,T);H=derivative_integral(v,2,nu,T)
    E0=up(I0*expup(G));E1=up((I1+H*E0)*expup(2*G));boot=8*E1<nu
    rows=[]
    for soft in (False,True):
        B0=h*h/2; V1=clip((F(k*k,K*K)-1)/3)-rho;V2=clip((F((k+1)**2,K*K)-1)/3)-rho
        assert V1<=V2 and 2*k*k>d*K*K
        # disjoint supports: Z_v=Z_a+Z_b. Reference heat clipped action is zero by WINDOW23.
        # sup bounds for positive and negative signed contributions of b, and quadratic norms of v.
        B2=h*h; Fabs=h*h*(abs(V1)+abs(V2))/2; zpos=zneg=F(0)
        for (j,r,q),x in b.items():
            U,V=weight(q,K,soft); power=dot(x,x)*peak(2,2*nu*r,T)
            B2+=U*power;Fabs+=abs(V)*power;zpos+=max(V,0)*power/2;zneg+=max(-V,0)*power/2
        Av=up(zpos+zneg)
        CU=1 if soft else 4; EU=min(E0,rt(CU)*E1/K);Habs=min(rt(c)*EU,rt(max(c/4,rho*CU))*E1/K)
        delta=min(c*(rt(B2)*EU+EU*EU/2),rt(Fabs)*Habs+Habs*Habs/2)
        new=up((Av+2*delta)/B0)
        old=heat_trial(A,h,K,k,nu,soft)
        rows.append(dict(A=str(A),h=str(h),K=K,k=k,nu=str(nu),T=str(T),soft=soft,bootstrap=boot,pass_action=boot and new<threshold,baseline_bootstrap=old['bootstrap'],baseline_pass=old['new_pass'],baseline_action=old['new'],action=str(new),reference_action_upper=str(up(Av/B0)),E0=str(E0),E1=str(E1),G=str(G),H=str(H),I0=str(I0),I1=str(I1),residual_groups=len(groups(f,0)),residual_terms=len(f),residual_modes=len({q for _,_,q in f}),positive_initial=V1+V2>0))
    return rows

def summarize(rows):
    return dict(n=len(rows),baseline_boot=sum(r['baseline_bootstrap'] for r in rows),boot=sum(r['bootstrap'] for r in rows),baseline_pass=sum(r['baseline_pass'] for r in rows),passed=sum(r['pass_action'] for r in rows),rescued=sum(r['pass_action'] and not r['baseline_pass'] for r in rows),lost=sum(r['baseline_pass'] and not r['pass_action'] for r in rows),positive_rescued=sum(r['pass_action'] and not r['baseline_pass'] and r['positive_initial'] for r in rows),max_A_pass=max((F(r['A']) for r in rows if r['pass_action']),default=F(0)).__str__())

def main():
    params=[(A,h,K,k,nu) for A,h,K,nu in product([F(1,100),F(1,10),F(1,2),F(1)],[F(1,10000),F(1,100),F(1,20)],[4,8,16],[F(1,50),F(2,25)]) for k in (K,3*K//2,2*K)]
    rows=[r for p in params for r in calc(*p)]
    # Strictly scoped matched ablation; not a new independent family or holdout.
    result={'sharp':summarize([r for r in rows if not r['soft']]),'soft':summarize([r for r in rows if r['soft']]),'rows':rows}
    Path(__file__).with_name('picard24_results.json').write_text(json.dumps(result,indent=2)+'\n')
    print({k:v for k,v in result.items() if k!='rows'})
    for soft in (False,True):
        x=[r for r in rows if r['soft']==soft and r['pass_action'] and not r['baseline_pass']]
        if x:
            y=max(x,key=lambda r:(F(r['A']),F(r['h']),F(r['T'])))
            print('rescued example',y)
if __name__=='__main__':main()
