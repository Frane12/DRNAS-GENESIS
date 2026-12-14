"""RAW-SPECTRAL-TUBE22: rational checks and full periodic PDE residual pilot.
No external solver. T^3=[0,2pi]^3, normalized spatial mean.
"""
from fractions import Fraction as F
from math import isqrt
from random import Random
import json
from pathlib import Path
RHO=F(1,16); C=1-RHO; D=F(31,32)
def clip(x): return max(F(0),min(F(1),x))
def weights(x,soft):
    U=clip((4*x-1)/3) if soft else F(x>=F(1,4)); W=clip((x-1)/3); V=W-RHO*U
    return U,max(V,0),max(-V,0)
def rootup(x):
    x=F(x); assert x>=0; q=10**14; n=isqrt(x.numerator*q*q//x.denominator)
    return F(n+(F(n,q)**2<x),q)
def rootlo(x):
    x=F(x); q=10**14; return F(isqrt(x.numerator*q*q//x.denominator),q)
def pos(x):return max(F(0),x)
def up(x):
    q=10**14;return F(-(-x.numerator*q//x.denominator),q)
def expup(x):
    assert 0<=x<1
    term=F(1); result=term
    for n in range(1,17):term*=x/n;result+=term
    return result+term*x/17/(1-x/18)
def interval(p2,m2,ep,em):
    pl,ph=rootlo(p2),rootup(p2);ml,mh=rootlo(m2),rootup(m2)
    return pos((pos(pl-ep)**2-(mh+em)**2)/2),pos(((ph+ep)**2-pos(ml-em)**2)/2)
def checks():
    rng=Random(202612140216);n=0
    for soft in (False,True):
        cU=1 if soft else 4
        for _ in range(3000):
            X=[F(rng.randrange(0,10000),400) for i in range(5)];v=[F(rng.randrange(-40,41),17) for i in X];e=[F(rng.randrange(-12,13),23) for i in X];u=[a+b for a,b in zip(v,e)]
            ws=[weights(x,soft) for x in X];B2=sum(w[0]*b*b for w,b in zip(ws,e));p2=sum(w[1]*b*b for w,b in zip(ws,e));m2=sum(w[2]*b*b for w,b in zip(ws,e));g2=sum(x*b*b for x,b in zip(X,e));a2=sum(b*b for b in e)
            assert all(0<=U<=min(1,cU*x) and 0<=p<=min(C*U,C*x/4) and 0<=m<=min(RHO*U,RHO*cU*x) for x,(U,p,m) in zip(X,ws))
            assert B2<=min(a2,cU*g2) and p2<=min(C*B2,C*g2/4) and m2<=min(RHO*B2,RHO*cU*g2)
            vp=sum(w[1]*b*b for w,b in zip(ws,v));vm=sum(w[2]*b*b for w,b in zip(ws,v));z=pos(sum((w[1]-w[2])*b*b for w,b in zip(ws,u))/2)
            ep=rootup(min(C*B2,C*g2/4));em=rootup(min(RHO*B2,RHO*cU*g2));L,H=interval(vp,vm,ep,em);assert L<=z<=H;n+=1
        for x in (F(0),F(1,4),F(1),F(19,16),F(4)):
            U,p,m=weights(x,soft);assert p<=C*x/4 and m<=RHO*cU*x
        assert weights(F(4),soft)[1]==C
        x=F(1) if soft else F(1,4);assert weights(x,soft)[2]==RHO
    return n
# Real odd vector fields: Fourier coeff = i*a_k, a_k rational and antisymmetric.
ZERO=(F(0),)*3
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def mul(c,a):return tuple(c*x for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def sq(k):return dot(k,k)
def fieldadd(a,b):return {k:add(a.get(k,ZERO),b.get(k,ZERO)) for k in set(a)|set(b)}
def fieldmul(c,a):return {k:mul(c,v) for k,v in a.items()}
def clean(a):return {k:v for k,v in a.items() if any(v)}
def checkfield(a):
    assert all(sq(k)>0 and dot(k,v)==0 and a.get(tuple(-x for x in k),ZERO)==mul(-1,v) for k,v in a.items())
def conv(a,b):
    out={}
    for p,v in a.items():
        for q,w in b.items():
            k=add(p,q); d=dot(v,q)
            if d:out[k]=add(out.get(k,ZERO),mul(d,w))
    assert not any(out.get((0,0,0),ZERO))
    return clean({k:add(v,mul(-dot(k,v)/sq(k),k)) for k,v in out.items() if sq(k)})
def visc(a,nu):return {k:mul(-nu*sq(k),v) for k,v in a.items()}
def normsq(a,p=0,w=None):return sum((sq(k)**p if w is None else w(k))*dot(v,v) for k,v in a.items())
def norm(a,p=0):return rootup(normsq(a,p))
def linf(a,p):return sum(rootup(F(sq(k)**p)*dot(v,v)) for k,v in a.items())
def initial(lo,hi,k):
    a={}
    for q,i,A in [((0,1,0),0,lo),((0,0,k),1,hi),((k+1,0,0),2,hi)]:
        z=tuple(-A/2 if j==i else F(0) for j in range(3));a[q]=z;a[tuple(-x for x in q)]=mul(-1,z)
    checkfield(a);return a
def trial(lo,hi,k,K,nu,T,soft=True):
    a=initial(lo,hi,k);n=conv(a,a);assert normsq(n)>0
    b=clean(fieldadd(n,visc(a,nu)));checkfield(b)
    f1=clean(fieldadd(fieldmul(-1,fieldadd(conv(a,b),conv(b,a))),fieldmul(-1,visc(b,nu))))
    f2=fieldmul(-1,conv(b,b));checkfield(f1);checkfield(f2)
    G=linf(a,1)+T*linf(b,1);H=linf(a,2)+T*linf(b,2)
    if 2*G*T>=1:return None
    I0=T*T*norm(f1)/2+T**3*norm(f2)/3;I1=T*T*norm(f1,1)/2+T**3*norm(f2,1)/3
    e0=I0*expup(G*T);e1=(I1+T*H*e0)*expup(2*G*T)
    # M<=8 for mean-zero T^3 (sum |k|^-4<64), small y bootstrap.
    if e1>=nu/8:return None
    def w(i):return lambda q:weights(F(sq(q),K*K),soft)[i]
    def wabs(q):return w(1)(q)+w(2)(q)
    def wV(q):return w(1)(q)-w(2)(q)
    def inner(x,y,w):return sum(w(q)*dot(v,y.get(q,ZERO)) for q,v in x.items())
    B0=normsq(a,w=w(0))/2;assert B0>0
    # Z(v(t)) is a signed quadratic; bound its absolute derivative and positive maximum.
    z0=normsq(a,w=wV)/2;z1=inner(a,b,wV);z2=normsq(b,w=wV)/2
    lam=D*nu*K*K; p0=z1+lam*z0; p1=2*z2+lam*z1; p2=lam*z2
    # Bernstein upper envelope of P_v=Z_v' + lambda Z_v.
    Pmax=max(F(0),p0,p0+T*p1/2,p0+T*p1+T*T*p2)
    Av=min(T,1/(nu*K*K))*Pmax
    BU=rootup(normsq(a,w=w(0)))+T*rootup(normsq(b,w=w(0)))
    VU=rootup(normsq(a,w=wabs))+T*rootup(normsq(b,w=wabs))
    cU=1 if soft else 4
    eU=min(e0,rootup(cU)*e1/K);h=min(rootup(C)*eU,rootup(max(C/4,RHO*cU))*e1/K)
    old=C*(BU*e0+e0*e0/2);new=min(C*(BU*eU+eU*eU/2),VU*h+h*h/2)
    # exact initial donor denominator, same for old/new. q<=1, hence factor 2.
    oldS=(Av+2*old)/B0;newS=(Av+2*new)/B0
    # exact conservative threshold 0.116 (strictly below RAW08 threshold by Taylor rational bound)
    threshold=F(116,1000);assert F(3,16)*(1-1/ (1+D+D*D/2+D**3/6+D**4/24+D**5/120))>threshold
    assert newS<=oldS
    assert up(newS)<=up(oldS)
    return dict(lo=str(lo),hi=str(hi),k=k,K=K,nu=str(nu),T=str(T),soft=soft,full_residual_modes=len(set(f1)|set(f2)),N0_L2=float(norm(n)),e0=float(e0),e1=float(e1),eU=float(eU),h=float(h),B0=float(B0),Av_over_B0=float(Av/B0),Z0_over_B0=float(z0/B0),Pmax=float(Pmax),old=float(oldS),new=float(newS),old_upper=str(up(oldS)),new_upper=str(up(newS)),error_L2_upper=str(up(e0)),error_H1_upper=str(up(e1)),old_pass=up(oldS)<threshold,new_pass=up(newS)<threshold,bootstrap_pass=True)
def main():
    n=checks();rows=[]
    # Frozen pilot grid: low-frequency-dominated fields, three high-mode scales and two viscosities.
    for k in (4,8,16):
        for nu in (F(1,20),F(2,25)):
            for hi in (F(1,100),F(1,1000),F(1,10000)):
                for T in (F(1,1000),F(1,500),F(1,250)):
                    r=trial(F(1),hi,k,k,nu,T)
                    if r is not None:rows.append(r)
    base=rows; extra=[]
    # Exploratory stress grid chosen after the first pilot, not a holdout.
    for K in (4,8,16):
        for k in (K,3*K//2):
            for hi in (F(1,100000),F(1,1000000),F(1,10000000)):
                for T in (F(1,250),F(1,100),F(1,50)):
                    r=trial(F(1),hi,k,K,F(2,25),T)
                    if r is not None:extra.append(r)
    def summarize(r):return dict(bootstrapped=len(r),old_pass=sum(x['old_pass'] for x in r),new_pass=sum(x['new_pass'] for x in r),rescued=sum(x['new_pass'] and not x['old_pass'] for x in r),rescued_positive=sum(x['new_pass'] and not x['old_pass'] and x['Z0_over_B0']>0 for x in r))
    out=dict(rational_fixtures=n,pde_trials=108,base=summarize(base),exploratory=summarize(extra),rescued=[r for r in extra if r['new_pass'] and not r['old_pass']],rows=base+extra)
    Path(__file__).with_name('exact.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items() if k not in ('rows','rescued')});print('rescued',out['rescued'][:8])
if __name__=='__main__':main()
