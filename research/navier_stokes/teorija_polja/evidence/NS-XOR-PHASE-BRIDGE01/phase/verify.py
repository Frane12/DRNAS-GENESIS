from fractions import Fraction as Q
from itertools import product
from collections import Counter, defaultdict
from math import prod
import json
K=((1,0,0),(0,1,0),(0,0,1),(1,1,0),(0,1,1),(1,1,1))
U=((0,1,0),(1,0,1),(1,1,0),(1,-1,1),(1,1,-1),(1,2,-3))
T=((0,1,3),(3,2,5),(1,2,4),(0,4,5))
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def neg(a): return tuple(-x for x in a)
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def cross(a,b): return tuple(a[(j+1)%3]*b[(j+2)%3]-a[(j+2)%3]*b[(j+1)%3] for j in range(3))
def mul(s,a): return tuple(s*x for x in a)
def cm(a,b): return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def cj(a): return (a[0],-a[1])
def cd(a,b):
    v=(0,0)
    for x,y in zip(a,b): v=add(v,cm(x,y))
    return v
def kd(k,u):
    v=(0,0)
    for x,y in zip(k,u): v=add(v,mul(x,y))
    return v
def direct_cubic(z):
    modes={}
    for k,u,zj in zip(K,U,z):
        w=tuple(mul(x,cm((0,1),zj)) for x in u)
        modes[k]=w
        modes[neg(k)]=tuple(cj(x) for x in w)
    p=(0,0)
    for k,u in modes.items():
        for l,v in modes.items():
            r=add(k,l)
            if neg(r) not in modes: continue
            p=add(p,mul(dot(r,r),cm(cm((0,-1),kd(l,u)),cd(modes[neg(r)],v))))
    assert p[1]==0
    return p[0]
def triad_transfers():
    ans=[]
    for i,j,h in T:
        k,l,r=K[i],K[j],K[h]
        a,b,c=U[i],U[j],U[h]
        assert add(k,l)==r
        x=dot(c,l)*dot(a,b)-dot(b,r)*dot(a,c)
        y=dot(c,k)*dot(b,a)-dot(a,r)*dot(b,c)
        z=dot(a,l)*dot(c,b)+dot(b,k)*dot(c,a)
        assert x+y+z==0
        ans.append((x,y,z))
    return ans
def polynomial_quartic():
    modes=[]
    for j,(k,u) in enumerate(zip(K,U)):
        e=tuple(int(j==h) for h in (3,4,5))
        w=neg(cross(k,u))
        modes.extend([(k,u,w,e),(neg(k),neg(u),w,neg(e))])
    zero=(0,0,0)
    pressure=defaultdict(Q); strain=defaultdict(Q)
    for ka,ua,wa,ea in modes:
      for kb,ub,wb,eb in modes:
        k=add(ka,kb); k2=dot(k,k)
        n=dot(ua,kb)*dot(ub,ka)
        if not k2 or not n: continue
        for kc,uc,wc,ec in modes:
          for kd_,ud,wd,ed in modes:
            if add(add(kc,kd_),k)!=zero: continue
            pressure[add(add(ea,eb),add(ec,ed))]+=Q(n*dot(wc,k)*dot(wd,k),k2)
    for ka,ua,wa,ea in modes:
      for kb,ub,wb,eb in modes:
        ab=neg(add(mul(dot(ka,wb),ua),mul(dot(ua,wb),ka)))
        for kc,uc,wc,ec in modes:
          for kd_,ud,wd,ed in modes:
            if add(add(ka,kb),add(kc,kd_))!=zero: continue
            cd_=neg(add(mul(dot(kc,wd),uc),mul(dot(uc,wd),kc)))
            strain[add(add(ea,eb),add(ec,ed))]+=Q(dot(ab,cd_),4)
    clean=lambda m:{k:v for k,v in m.items() if v}
    return clean(pressure),clean(strain)
def main():
    assert all(dot(k,u)==0 for k,u in zip(K,U))
    assert (sum(dot(u,u) for u in U),sum(dot(k,k)*dot(u,u) for k,u in zip(K,U)),2*sum(dot(k,k)**2*dot(u,u) for k,u in zip(K,U)),2*sum(dot(k,k)**3*dot(u,u) for k,u in zip(K,U)))==(25,59,310,862)
    signed=K+tuple(neg(k) for k in K)
    found=set()
    for a,b,c in product(signed,repeat=3):
        if add(add(a,b),c)==(0,0,0):
            found.add(tuple(sorted(K.index(v if v in K else neg(v)) for v in (a,b,c))))
    assert found=={tuple(sorted(t)) for t in T}
    transfers=triad_transfers()
    assert transfers==[(1,-2,1),(8,-3,-5),(-1,-1,2),(-3,-5,8)]
    b=[2*sum(dot(K[j],K[j])*r for j,r in zip(t,v)) for t,v in zip(T,transfers)]
    assert b==[2,-4,4,22]
    vp=[-sum(dot(K[j],K[j]) for j in t)*c for t,c in zip(T,b)]
    gd=[4*sum(dot(K[j],K[j])**2*r for j,r in zip(t,v)) for t,v in zip(T,transfers)]
    assert vp==[-8,24,-16,-132] and gd==[12,-64,24,196]
    hist=Counter(); classes=Counter()
    for s in product((-1,1),repeat=6):
        w=tuple(prod(s[j] for j in t) for t in T)
        assert prod(w)==1
        classes[w]+=1
        p=direct_cubic([(v,0) for v in s])
        assert p==dot(b,w)
        hist[p]+=1
    assert len(classes)==8 and set(classes.values())=={8}
    kernel={s for s in product((-1,1),repeat=6) if all(prod(s[j] for j in t)==1 for t in T)}
    translations={tuple((-1)**dot(k,t) for k in K) for t in product((0,1),repeat=3)}
    assert kernel==translations
    assert hist=={-28:8,-24:16,-12:8,12:8,24:16,28:8}
    assert sum(abs(v) for v in b)==32 and max(hist)==28
    phases=((5,0),(0,5),(-5,0),(0,-5),(3,4),(-3,4),(4,-3),(-4,-3))
    for seed in range(256):
        z=[phases[((seed*(j*2+1)+j*j*5)^(seed>>j))%8] for j in range(6)]
        assert all(dot(x,x)==25 for x in z)
        pp=sum(c*cm(cm(z[i],z[j]),cj(z[h]))[0] for c,(i,j,h) in zip(b,T))
        assert direct_cubic(z)==pp
        assert 11*pp**2<=8640*125**2
    pr,w=polynomial_quartic()
    assert pr=={(0,0,0):Q(-4808,45),(1,-1,0):Q(-4,3),(-1,1,0):Q(-4,3),(1,1,-1):Q(-32),(-1,-1,1):Q(-32)}
    assert w=={(0,0,0):Q(616),(0,0,1):Q(10),(0,0,-1):Q(10),(1,-1,0):Q(-8),(-1,1,0):Q(-8),(1,1,-1):Q(8),(-1,-1,1):Q(8)}
    assert 11*20+500==720 and 11*(-16)+176==0
    x=Q(10,11); aa=20-16*x; bb=500+176*x
    assert aa==Q(60,11) and bb==121*aa and 144*aa==Q(8640,11)
    assert Q(8640,11)<29**2<31**2
    qmax=pr[(0,0,0)]+sum(abs(v) for k,v in pr.items() if any(k))
    pn=defaultdict(Q,pr)
    for k,v in w.items(): pn[k]+=v
    pnmin=pn[(0,0,0)]-sum(abs(v) for k,v in pn.items() if any(k))
    hprim=pnmin-Q(1,10)*sum(abs(a-b_) for a,b_ in zip(vp,gd))+2*Q(1,10)**2*862
    assert qmax==Q(-1808,45) and pnmin==Q(19012,45) and hprim==Q(88229,225)>392
    assert 392*59-2*60**2==15928>0
    print(json.dumps(dict(sign_cases=64,phase_checks=256,classes=len(classes),histogram=dict(sorted(hist.items())),P_max_squared="8640/11",Qp_upper=str(qmax),Hprime_lower=str(hprim),F_tau_lower="15928/59^4",scope="specified fixed-amplitude periodic initial phase orbit only"),indent=2))
if __name__=="__main__": main()
