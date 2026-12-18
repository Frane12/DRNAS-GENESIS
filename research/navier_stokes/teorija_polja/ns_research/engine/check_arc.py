"""Standalone rational replay. Pure Python standard library. No generator imports.

A certificate carries an arbitrary exact polynomial v. Rebuild its entire
residual in rotational form, retaining every product mode. Check the stated
bounds by integer comparisons. No reliance on Taylor cancellation.
"""
import json
import math
import sys
from fractions import Fraction as F

def check(ok):
    if not ok: raise ValueError('invalid arc certificate')

def cross(x,y):
    return (x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0])

def sq(v):
    return sum(a*a for a in v)

def add_to(a,k,x):
    prev=a.get(k,(0,0,0))
    a[k]=tuple(p+q for p,q in zip(prev,x))

def norm(a,j,hi=True):
    total=0
    base=1<<60
    for k,x in a.items():
        if not any(x): continue
        check(sq(k)>0)
        q=F(sq(x)*base**2,sq(k) if j==-1 else 1)
        n=math.isqrt(q.numerator//q.denominator)
        check(n*n<=q<(n+1)**2)
        total+=n+int(hi)
    return F(total,base)

def verify(cert):
    s=cert['spec']
    nu,d,amp,h=[F(s[k]) for k in ('nu','d','amp','h')]
    check(min(nu,d,amp,h)>0 and 1<=s['order']<=4)
    coeff=[]
    for block in cert['polynomial']:
        a={}
        for i,j,k,x,y,z in block:
            v=(F(x),F(y),F(z))
            key=(i,j,k)
            check(key not in a and sq(key)>0 and all(type(e)==int for e in key))
            check(i*v[0]+j*v[1]+k*v[2]==0)
            a[key]=v
        for k,v in a.items():
            check(a[tuple(-x for x in k)]==tuple(-x for x in v))
        coeff.append(a)
    check(len(coeff)==s['order']+1)
    init={}
    for b in (-1,1):
        c=b*amp/2
        init[0,b,0]=(c,0,0)
        init[0,0,b]=(0,c*d,0)
        init[b,0,0]=(0,0,c)
        for i in (-1,1):
            init[i,b,0]=(0,0,-c/2)
    check(init==coeff[0])
    # Sum v_p cross (q cross v_q) with integer numerators.
    den=math.lcm(*(x.denominator for a in coeff for v in a.values() for x in v))
    vs=[{k:tuple(int(x*den) for x in w) for k,w in a.items()} for a in coeff]
    ws=[{k:cross(k,x) for k,x in a.items()} for a in vs]
    residual=[{} for _ in range(2*len(vs)-1)]
    for i,a in enumerate(vs):
        for j,b in enumerate(ws):
            for p,x in a.items():
                for q,y in b.items():
                    k=(p[0]+q[0],p[1]+q[1],p[2]+q[2])
                    add_to(residual[i+j],k,cross(x,y))
    for block in residual:
        for k,w in list(block.items()):
            if sq(k)==0:
                check(not any(w))
                del block[k]
            else:
                block[k]=tuple(F(-x,den**2*sq(k)) for x in cross(k,cross(w,k)))
    end={}
    V=F(0)
    for i,a in enumerate(coeff):
        V+=h**i*norm(a,0)
        for k,v in a.items():
            add_to(end,k,[h**i*x for x in v])
            add_to(residual[i],k,[nu*sq(k)*x for x in v])
            if i: add_to(residual[i-1],k,[i*x for x in v])
    integral=sum(norm(r,-1)*h**(i+1)/(i+1) for i,r in enumerate(residual))
    rho=2*h*V**2/nu
    if s.get('weighted',False):
        p=s['order']
        check(all(not any(any(x) for x in block.values()) for block in residual[:p]))
        V=F(0)
        for j in range(p+1):
            point={}
            for i in range(j+1):
                weight=h**i*F(math.comb(p-i,j-i),math.comb(p,j))
                for k,v in coeff[i].items():
                    add_to(point,k,[weight*x for x in v])
            V=max(V,norm(point,0))
        rho=2*h*V**2/nu
        err=integral*(p+2)/(p+2-rho) if rho<p+2 else None
    else:
        err=integral/(1-rho) if rho<1 else None
    target=norm(end,-1)
    upper=None if err is None else target+err
    direct=norm(init,-1)<nu
    entry=err is not None and 4*err<nu and upper<nu
    fields=dict(start_lo=norm(init,-1,False),start_hi=norm(init,-1),V=V,
        residual_integral=integral,rho=rho,error=err,end_v=target,
        end_upper=upper,direct=direct,entry=entry)
    check(cert['bounds']=={k:str(v) if type(v)==F else v for k,v in fields.items()})
    check(cert['modes_by_degree']==list(map(len,coeff)))
    check(cert['residual_modes_by_degree']==[sum(bool(any(v)) for v in r.values()) for r in residual])
    verdict='SMALL_DATA' if direct else 'RESIDUAL_ENTRY' if entry else 'UNKNOWN'
    check(cert['status']==verdict)
    return verdict

if __name__=='__main__':
    with open(sys.argv[1]) as f: print(verify(json.load(f)))
