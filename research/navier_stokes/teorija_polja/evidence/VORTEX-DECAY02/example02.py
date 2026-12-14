"""Rational initial-time derivatives. No Fourier truncation of either derivative."""
from fractions import Fraction as F
import itertools,json
from pathlib import Path
nu=F(1,100)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))
def plus(a,b):return tuple(x+y for x,y in zip(a,b))
def mul(s,v):return tuple(s*x for x in v)
zero=(F(0),)*3
def deriv(v,pairs):
    out={k:mul(-nu*dot(k,k),x) for k,x in v.items()}
    for A,B in pairs:
        for p,a in A.items():
            for q,b in B.items():
                k=plus(p,q);m=dot(k,k)
                if m==0:continue
                P=plus(b,mul(-dot(k,b)/m,k))
                out[k]=plus(out.get(k,zero),mul(dot(a,q),P))
    out={k:x for k,x in out.items() if x!=zero}
    for k,x in out.items():
        assert dot(k,x)==0 and out[mul(-1,k)]==mul(-1,x)
    return out
def omega(v,corner):
    out=zero
    for k,b in v.items():
        out=plus(out,mul(1 if dot(k,corner)%2 else -1,cross(k,b)))
    return out
def test(eps):
    v={}
    for i,(k,coef) in enumerate([((0,0,1),eps),((1,0,0),1),((-1,1,0),1)]):
        for sign in (-1,1):
            v[mul(sign,k)]=tuple(-F(sign,2)*coef if i==j else F(0) for j in range(3))
    d=deriv(v,[(v,v)])
    dd=deriv(d,[(d,v),(v,d)])
    rows=[]
    for c in itertools.product((0,1),repeat=3):
        w,f,h=(omega(a,c) for a in (v,d,dd))
        D=dot(w,w)
        if D!=2+(1+eps)**2:continue
        slope=dot(w,f)/D
        acc=(dot(f,f)+dot(w,h))/D-slope**2
        rows.append(dict(corner=list(c),omega=w,dot=f,ddot=h,rho2=D,log_slope=slope,acc_over_rho=acc,chi=-acc/D))
    largest=max(z['log_slope'] for z in rows)
    top=[x for x in rows if x['log_slope']==largest]
    if eps==0:assert top[0]['acc_over_rho']==(2-32*nu+29*nu**2)/9
    return dict(eps=eps,nu=nu,modes=[len(x) for x in (v,d,dd)],maxima=rows,leaders=top)
if __name__=='__main__':
    data=[test(eps) for eps in (F(0),F(1,100),F(1,10))]
    for d in data:
        print(d['eps'],[(x['corner'],str(x['log_slope']),str(x['acc_over_rho']),float(x['acc_over_rho']))for x in d['leaders']])
    Path('example02.json').write_text(json.dumps(data,default=str,indent=2)+'\n')
