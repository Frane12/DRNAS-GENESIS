"""Exact audit: covariant kernel in conformal time, Boole quadrature for tails.
Shares input validation/distance/encoding, not antiderivative or transport formulas.
"""
from fractions import Fraction as Q
from causal4 import parse,distance,encode

def w(t,a,b,A,shape):
    if not a<t<b:return Q(0)
    if shape=='box':return A
    return 30*A*(t-a)**2*(b-t)**2/(b-a)**4

def audit(t,cert,budget=2000):
    try:
        b,H,pp,ee=parse(t,budget);rows=[]
        for name,x,eta in ee:
            ch={c:[Q(0),Q(0)] for c,*_ in pp};parts=[]
            for c,y,a,z,A,shape in pp:
                r=distance(x,y);s=eta-r;end=min(s,z)
                p=w(s,a,z,A,shape)
                if end<=a:area=Q(0)
                elif shape=='box':area=A*(end-a)
                else:area=(end-a)*sum(k*w(a+i*(end-a)/4,a,z,A,shape) for i,k in enumerate([7,32,12,32,7]))/90
                direct=p/r if b=='flat' else H**2*eta*s*p/r
                tail=H**2*area if b=='ds_minimal' else Q(0)
                g=Q(1) if b=='flat' else eta/s
                # solve linear system: transported u dot transported ray conserved,
                # u^2=-1 => vt-vp=1/g; vt+vp=g.
                part={'direct':str(direct),'tail':str(tail),'retarded_time':str(s),'ray_frequency_ratio':str(g),'transported_u_t':str((g*g+1)/(2*g)),'transported_u_parallel':str((g*g-1)/(2*g)),'ray_direction':[str((i-j)/r) for i,j in zip(x,y)]}
                ch[c][0]+=direct;ch[c][1]+=tail;parts.append(part)
            rows.append({'event':name,'channels':{c:{'direct':str(v[0]),'tail':str(v[1]),'total':str(v[0]+v[1])} for c,v in sorted(ch.items())},'parts':parts})
        return encode(t,rows)==cert
    except (ValueError,TypeError,KeyError,ArithmeticError,AttributeError):return False
