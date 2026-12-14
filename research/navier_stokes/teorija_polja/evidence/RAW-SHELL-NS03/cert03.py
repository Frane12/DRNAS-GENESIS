"""Integer a posteriori ODE enclosure of two smooth 2D3C periodic NS solutions.
No FFT grid or floating point in verification. See the accompanying derivation.
Run normally, not with Python -O (assertions are part of the proof checks).
"""
from fractions import Fraction as F
import json
from pathlib import Path
assert __debug__
Q=10**22
D=2000
DEG=7
N=28

def ceil(a,b):return -((-a)//b)

def advance(a,zset,err_a,errors,p,nu):
    # Polynomial in tau = D(t-t_i), integer coefficients divided by Q.
    den=D*nu.denominator
    num=nu.numerator
    aa=[a]
    residual=0
    for j in range(DEG):
        div=den*(j+1)
        rhs=-num*p*p*aa[j]
        coeff=rhs//div
        residual+=abs(coeff*div-rhs)
        aa.append(coeff)
    residual+=abs(num*p*p*aa[-1])
    err_a+=ceil(residual,den)
    def magnitude(b,coeff,err):
        pos=neg=0
        for y in coeff:
            if y>=0:pos+=y
            else:neg+=y
        left,right=b+neg-err,b+pos+err
        return max(0,left,-right),max(abs(left),abs(right))
    al,au=magnitude(a,aa[1:],err_a)
    bounds={}
    ze={}
    for ell,((s,q),z) in enumerate(zset.items()):
        xx=[(s+n*p)**2+q*q for n in range(-N,N+1)]
        Z=[z]
        def skew(v):
            a=[0]+v+[0]
            return [x-y for x,y in zip(a[2:],a[:-2])]
        K=[skew(z)]
        res=0
        # Exact integer residual coefficients for powers 0,...,DEG-1.
        for j in range(DEG):
            div=(j+1)*den*Q
            out=[]
            for i,x in enumerate(xx):
                rhs=q*nu.denominator*sum(aa[m]*K[j-m][i] for m in range(j+1))-num*x*Q*Z[j][i]
                c=rhs//div
                res+=abs(c*div-rhs)
                out.append(c)
            Z.append(out)
            K.append(skew(out))
        # Uncancelled diffusion and advection degrees >= DEG.
        res+=num*Q*sum(x*abs(b) for x,b in zip(xx,Z[-1]))
        norms=[sum(map(abs,v)) for v in Z]
        res+=2*q*nu.denominator*sum(abs(c)*sum(norms[DEG-i:]) for i,c in enumerate(aa))
        # The two first omitted equations, at every polynomial degree.
        res+=q*nu.denominator*sum(map(abs,aa))*sum(abs(v[0])+abs(v[-1]) for v in Z)
        # Exact shear versus polynomial shear acting on the approximate solution.
        res+=2*q*nu.denominator*err_a*sum(norms)
        errors[ell]+=ceil(res,den*Q)
        err=errors[ell]
        lo=[];hi=[]
        for i,b in enumerate(z):
            l,h=magnitude(b,(v[i] for v in Z[1:]),err)
            lo.append(l*l)
            hi.append(h*h)
        bounds[s,q]=(xx,lo,hi,err)
        ze[s,q]=[sum(v) for v in zip(*Z)]
    def energy(k):
        d=3*k*k
        def weight(x):return min(d,max(0,x-k*k))
        lower=4*al*al*weight(p*p)
        upper=4*au*au*weight(p*p)
        for xx,l,h,err in bounds.values():
            lower+=sum(weight(x)*v for x,v in zip(xx,l))
            # The entire exterior squared l2 mass is <= err^2 / Q^2.
            upper+=sum(weight(x)*v for x,v in zip(xx,h))+d*err**2
        return F(lower,4*Q**2*d),F(upper,4*Q**2*d)
    b,r,s=map(energy,(4,8,16))
    def ratio(u,v,k):
        c=nu**2/(16*k)
        return u[0]/(v[1]+c),u[1]/(v[0]+c)
    R=ratio(r,b,8)
    S=ratio(s,r,16)
    # Avoid counting the same A8 interval twice in the product.
    pair=ratio(s,b,8)
    P=(pair[0]*r[0]/(r[0]+nu**2/256),pair[1]*r[1]/(r[1]+nu**2/256))
    return sum(aa),ze,err_a,errors,dict(A8=r,A16=s,r8=R,r16=S,P=P)

def enclose(case):
    if case=='reverse':
        p,nu=7,F(1,100)
        fields={(3,2):F(12,13),(0,7):F(5,13)}
    else:
        p,nu=4,F(3,1000)
        fields={(1,7):F(1)}
    z={key:[0]*N+[int(val*Q)]+[0]*N for key,val in fields.items()}
    a=Q
    ea=0
    errors=[1]*len(z)
    data=[]
    for i in range(2*D):
        a,z,ea,errors,d=advance(a,z,ea,errors,p,nu)
        data.append(d)
    R=10**8
    out=dict(case=case,nu=str(nu),steps=2*D,shear_error_Q=ea,ladder_errors_Q=errors,
             scale=str(Q),maxima={},global_R3='OPEN')
    for key in data[0]:
        low=max(d[key][0] for d in data)
        high=max(d[key][1] for d in data)
        # Every global maximizer must belong to a cell not excluded by the lower bound.
        hit=[i for i,d in enumerate(data) if d[key][1]>=low]
        out['maxima'][key]=dict(lower_units=int(low*R),upper_units=ceil(high.numerator*R,high.denominator),
                                 earliest_tick=min(hit),latest_tick=max(hit)+1)
    out.update(value_unit='1/100000000',time_unit='1/'+str(D))
    M=out['maxima']
    if case=='reverse':
        for name in ('A','r'):
            assert M[name+'16']['latest_tick']<M[name+'8']['earliest_tick']
        assert M['r16']['lower_units']>M['r8']['upper_units']
    else:
        assert M['P']['lower_units']>3*R//10
    return out

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    d=dict(Q=str(Q),D=D,N=N,degree=DEG,domain='T3, 2D3C, [0,2]',cases=[enclose(c) for c in ('reverse','overlap')])
    Path('cert03.json').write_text(json.dumps(d,indent=2)+'\n')
    print(json.dumps(d))
