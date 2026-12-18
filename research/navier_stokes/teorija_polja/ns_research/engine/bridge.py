"""One rational polynomial arc on T³ with residual in ALL modes.

No grid, time integration, formal-series convergence or floating-point math
is assumed. See MATEMATIKA.md for the precise conditional analytic argument.
"""
from fractions import Fraction as Q
import math
from common import require
from exact import add, family, scale, bilinear, lap, dot

def mul(c,v):
    return {k:scale(c,x) for k,x in v.items()}

def sqrt_bounds(x,bits=60):
    # floor(2^bits sqrt(x)) by integer square root of the floored radicand.
    s=1<<bits
    m=math.isqrt((x.numerator*s*s)//x.denominator)
    return Q(m,s),Q(m+1,s)

def norm(v,j,upper=True):
    return sum((sqrt_bounds(dot(x,x)*Q(dot(k,k))**j)[int(upper)]
                for k,x in v.items() if any(x)),Q(0))

def arc(d,amp,nu,order):
    coeff=[mul(amp,family(d))]
    for n in range(order):
        rhs=add(mul(nu,lap(coeff[n])),
                *(bilinear(coeff[j],coeff[n-j]) for j in range(n+1)))
        coeff.append(mul(Q(1,n+1),rhs))
    # Re-expand every coefficient of v' - nu Delta v - N(v,v).
    res=[]
    for n in range(2*order+1):
        terms=[mul(-1,bilinear(coeff[j],coeff[n-j]))
               for j in range(max(n-order,0),min(n,order)+1)]
        if n<=order: terms.append(mul(-nu,lap(coeff[n])))
        if n<order: terms.append(mul(n+1,coeff[n+1]))
        r=add(*terms)
        require(n>=order or not r,'inexact Taylor cancellation')
        res.append(r)
    return coeff,res

def evaluate_arc(coeff,res,nu,h,weighted=False):
    v=add(*(mul(h**i,z) for i,z in enumerate(coeff)))
    v0=sum(h**i*norm(z,0) for i,z in enumerate(coeff))
    if weighted:
        p=len(coeff)-1
        # Bernstein control points on [0,h] bound a convex norm.
        v0=max(norm(add(*(mul(Q(math.comb(j,i),math.comb(p,i))*h**i,coeff[i])
                 for i in range(j+1))),0) for j in range(p+1))
    intR=sum(h**(i+1)*norm(z,-1)/(i+1) for i,z in enumerate(res))
    contraction=2*v0*v0*h/nu
    # All coefficients of R below order p vanish. A scalar supersolution
    # proportional to (t/h)^(p+1) gains the divisor p+2 after integration.
    ratio=contraction/(p+2) if weighted else contraction
    err=intR/(1-ratio) if ratio<1 else None
    start=norm(coeff[0],-1)
    target=norm(v,-1)
    ok=err is not None and err<nu/4 and target+err<nu
    return dict(start_lo=norm(coeff[0],-1,False),start_hi=start,V=v0,
                residual_integral=intR,rho=contraction,error=err,end_v=target,
                end_upper=target+err if err is not None else None,
                direct=start<nu,entry=ok)

def certificate(spec):
    d,a,nu,h=[Q(spec[k]) for k in ('d','amp','nu','h')]
    order=spec['order']
    require(0<d<=4 and a>0 and nu>0 and h>0 and type(order)==int and 1<=order<=4,
            'bridge domain')
    c,r=arc(d,a,nu,order)
    return assemble(spec,c,r)

def assemble(spec,c,r):
    nu,h=Q(spec['nu']),Q(spec['h'])
    bounds=evaluate_arc(c,r,nu,h,spec.get('weighted',False))
    status=('SMALL_DATA' if bounds['direct'] else
            'RESIDUAL_ENTRY' if bounds['entry'] else 'UNKNOWN')
    return dict(spec=spec,status=status,
        polynomial=[[[*k,*map(str,v)] for k,v in sorted(f.items())] for f in c],
        bounds={k:(str(v) if isinstance(v,Q) else v) for k,v in bounds.items()},
        modes_by_degree=[len(z) for z in c],residual_modes_by_degree=[len(z) for z in r],
        scope='Rational sufficient test for the specified periodic datum only. Analytic steps in MATEMATIKA.md.')
