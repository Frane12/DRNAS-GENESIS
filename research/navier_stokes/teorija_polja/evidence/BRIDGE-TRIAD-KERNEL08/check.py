from fractions import Fraction as F
from itertools import product
import random,json
from pathlib import Path
# x=K/r; integral of V from x to infinity.
def G(x):
    if x>=2:return F(0)
    if x>=1:return F(1,12)-1/(12*x)-x/48
    if x>=F(1,2):return 1/(3*x)+19*x/48-F(3,4)
    return F(7,12)-15*x/16
# independent piecewise integrator via antiderivatives, clipping endpoints
def integ(r,a,b):
    y=a/r; z=b/r
    primitives=[(F(0),F(1,2),lambda x:F(15,16)*x),(F(1,2),F(1),lambda x:-1/(3*x)-19*x/48),(F(1),F(2),lambda x:1/(12*x)+x/48)]
    total=F(0)
    for lo,hi,p in primitives:
        l=max(lo,y); h=min(hi,z)
        if h>l:total+=p(h)-p(l)
    return r*total
rng=random.Random(41608); cases=5000; comparable=0; separated=0
for _ in range(cases):
    a,b=sorted([F(rng.randrange(1,100),10) for i in range(2)])
    c=b+a*F(rng.randrange(0,100),100)
    radii=[a,b,c]; k=F(rng.randrange(0,200),10); T=min(4*a,5*c/18); U=max(k,T)
    transfers=[F(rng.randrange(-100,101),20),F(rng.randrange(-100,101),20)];transfers.append(-sum(transfers))
    end=max(k,2*c,T)
    for r in radii:
        assert r*G(U/r)==integ(r,U,end)
        assert r*G(k/r)==integ(r,k,end)
        assert r*(G(k/r)-G(U/r))==integ(r,k,U)
    weights=[r*G(U/r) for r in radii]
    assert all(abs(weights[i]-weights[j])<=F(7,12)*abs(radii[i]-radii[j]) for i in range(3) for j in range(3))
    direct=sum(t*integ(r,U,end) for r,t in zip(radii,transfers))
    kernel=sum(t*r*G(U/r) for r,t in zip(radii,transfers))
    assert direct==kernel
    assert abs(kernel)<=F(7,12)*((b-a)*abs(transfers[0])+(c-b)*abs(transfers[2]))
    if 2*U<=a:
        comparable+=1
        assert kernel==F(7,12)*sum(r*t for r,t in zip(radii,transfers))
    if a<=U/2 and b>=2*U:
        separated+=1
        # low weight vanishes, common high offset can be moved to low transfer
        assert kernel==F(7,12)*(b*transfers[1]+c*transfers[2])+F(15,16)*U*transfers[0]
# independent convolution on exact complex pairs; use Python complex-free pairs
Z=(F(0),F(0)); I=(F(0),F(1));
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def conj(a):return (a[0],-a[1])
def scale(a,s):return (a[0]*s,a[1]*s)
def dot(k,v):return tuple(sum(k[i]*v[i][j] for i in range(3)) for j in range(2))
def vec(real,imag=(0,0,0)):return tuple((F(x),F(y)) for x,y in zip(real,imag))
def work(k,field):
    if k not in field:return F(0)
    raw=[Z]*3
    for p,v in field.items():
        q=tuple(x-y for x,y in zip(k,p))
        if q not in field:continue
        d=dot(q,v)
        for j in range(3):raw[j]=add(raw[j],mul(d,field[q][j]))
    div=dot(k,raw); norm=sum(i*i for i in k)
    N=[mul((F(0),F(-1)),add(x,scale(div,-F(k[j],norm)))) for j,x in enumerate(raw)]
    return sum(mul(conj(v),n)[0] for v,n in zip(field[k],N))
# Pythagorean triads, full convolution for restricted fields. Include both signs.
fields=0; comparisons=0; nonzero=0
for a,b,c in [(3,4,5),(5,12,13),(8,15,17),(7,24,25),(20,21,29)]:
  for phase in [-1,1]:
    p=(a,0,0);q=(0,b,0);r=(a,b,0)
    field={p:vec((0,2,0)),q:vec((3,0,0)),r:vec((0,0,0),(phase*b,-phase*a,0))}
    field.update({tuple(-j for j in k):tuple(conj(v) for v in x) for k,x in list(field.items())})
    rad={p:F(a),q:F(b),r:F(c)};rad.update({tuple(-j for j in k):v for k,v in list(rad.items())})
    full={k:work(k,field) for k in field};assert sum(full.values())==0;nonzero+=any(full.values());fields+=1
    for k0 in map(F,[0,1,2,5,10,20,50]):
        # integrate J_a+J_c in disjoint K slabs by evaluating exact restricted nonlinear RHS
        cuts=sorted({k0,max(k0,2*c)}|{x for rr in rad.values() for x in (4*rr,5*rr/18) if k0<x<max(k0,2*c)})
        direct=F(0)
        for l,h in zip(cuts,cuts[1:]):
            mid=(l+h)/2; bf={k:v for k,v in field.items() if rad[k]>=mid/4};cf={k:v for k,v in bf.items() if rad[k]<18*mid/5}
            direct+=sum(integ(rad[k],l,h)*(full[k]-work(k,bf)+work(k,cf)) for k in field)
        U=max(k0,min(4*min(a,b),F(5*c,18)))
        assert direct==sum(v*rad[k]*G(U/rad[k]) for k,v in full.items());comparisons+=1
out=dict(scope='exact rational antiderivative, synthetic conservative triads and actual periodic Fourier convolution at initial states; not DNS or PDE certificate',scalar_cases=cases,comparable_cases=comparable,separated_cases=separated,actual_fields=fields,nonzero_fields=nonzero,actual_cut_comparisons=comparisons, sharp_lipschitz="7/12")
Path(__file__).with_name('result.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
