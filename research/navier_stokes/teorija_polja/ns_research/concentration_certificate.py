"""Independent rational checks of constants and polynomial reductions, no GN optimiser fit."""
from fractions import Fraction as Q
import json
from pathlib import Path
import sys
import sympy as sp

def require(test,label):
    if not test:
        raise ArithmeticError(label)

def pi_interval():
    # Machin and alternating partial sums (radians)
    def atan(n):
        terms=[Q((-1)**k,(2*k+1)*n**(2*k+1)) for k in range(32)]
        return sum(terms),sum(terms[:-1])
    a,b=atan(5)
    c,d=atan(239)
    return 16*a-4*d,16*b-4*c

def certify():
    lo,hi=pi_interval()
    gamma3=lambda p:6**3*2**16*p*p
    require(Q('518.892996492')**3<gamma3(lo)<gamma3(hi)<Q('518.892996493')**3,'Gamma0')
    # Normalized exp and the residual of its H-Riesz representation
    q=Q(13,100)
    rho=Q(91236,100000)
    delta=Q(12751,100000)
    vnorm=4*(Q(8,9)*(Q(1,9)-Q(1,16))-Q(2,3)*Q(2,64))
    mean2=Q(64,729)
    scale=Q(27,256)
    require(mean2/scale<rho**2 and (vnorm-mean2)/scale==Q(320,19683)<delta**2,'dual norm')
    # t^3 <= 1-1.49u^2 on [0,q] by convex chord
    c=Q(149,100)
    require((1-c*q*q)>0 and (1-q*q)**3<=(1-c*q*q)**2,'chord')
    require(3-c*rho>0 and 1-3*delta>0,'nonnegative polynomial')
    at_q=rho*(1-c*q*q)+3*delta*q*(1-q*q)+3*q*q+q**3
    require(at_q**2<1-q*q,'strict overlap')
    g3=gamma3(lo)/(1-q*q)**2
    require(Q('524.82278113')**3<g3 and gamma3(hi)/(1-q*q)**2<Q('524.82278114')**3,'improved GN')
    log2lo=2*sum(Q(1,(2*k+1)*3**(2*k+1)) for k in range(20))
    require(gamma3(lo)*log2lo**3>Q('359.6692')**3,'old doubling')
    require(g3*log2lo**3>Q('363.77')**3,'new doubling')
    # Bracket maximal signed square and cubic using exact symbols.
    z,h,b,u,B,Z,nu=sp.symbols('z h b u B Z nu',positive=True)
    sqrt=sp.sqrt
    require(sp.simplify(2*h*z/(3*sqrt(6))-b*z**2-h**2/(54*b)
                        +b*(z-h/(3*sqrt(6)*b))**2)==0,'square')
    p=4*(Z**sp.Rational(3,2))*u**3/(3*sqrt(6))-2*nu*B*Z*u**4
    opt=sqrt(Z)/(2*sqrt(6)*B*nu)
    require(sp.simplify(sp.diff(p,u).subs(u,opt))==0 and
            sp.simplify(p.subs(u,opt)-Z**3/(864*B**3*nu**3))==0,'reciprocal energy')
    a,l,m,r,s,t,x,y,w=sp.symbols('a l m r s t x y w',real=True)
    S=sp.Matrix([[a,l,m],[l,r,t],[m,t,-a-r]])
    O=sp.Matrix([[0,-w,y],[w,0,-x],[-y,x,0]])/2
    v=sp.Matrix([x,y,w])
    require(sp.expand((S+O).det()-S.det()-(v.T*S*v)[0]/4)==0,'Betchov')
    require(sp.expand((S**3).trace()-3*S.det())==0,'trace cube')
    H=(S**2).trace()
    dev=S**2-H*sp.eye(3)/3
    require(sp.expand(6*sp.trace(dev**2)-H**2)==0,'unit deviator')
    require(sp.expand(2*sp.trace(S.cofactor_matrix())+H)==0,'isotropic trace')
    # lambda_2=l >=0, lambda_3=m >=l
    require(sp.expand(2*l*((l+m)**2+l*l+m*m)-4*(l+m)*l*m-4*l**3)==0,'middle')
    require(sp.factor((a*a+r*r+(a+r)**2)**3-54*(a*r*(a+r))**2
                      -2*(a-r)**2*(2*a+r)**2*(a+2*r)**2)==0,'discriminant')
    require(6*Q(27,256)*Q(4,3)**4/Q(5,9)**3==Q(1458,125),'sixth moment')
    require(16*1728==27648 and (1-Q(1,4))**2==Q(9,16),'energy clock')
    require(Q(4,5)-Q(3,4)==Q(1,20),'countertest')
    # In-plane and normal polarisations of a compatible Fourier triad.
    # Rotate first wave vector to (1,0,0). The other two directions have
    # coordinates (a,l,0) and (m,r,0).
    def polar(i,j):
        n=sp.Matrix([i,j,0])
        def strain(v):return (n*v.T+v*n.T)/sp.sqrt(2)
        return strain(sp.Matrix([-j,i,0])),strain(sp.Matrix([0,0,1]))
    A0,A1=polar(1,0)
    B0,B1=polar(a,l)
    C0,C1=polar(m,r)
    poly=sp.expand(2*sp.sqrt(2)*sp.trace((x*A0+A1)*(y*B0+B1)*(w*C0+C1)))
    require(sp.expand(poly-x*(a*r+l*m)-y*((a*a-l*l)*r-2*a*l*m)
                      -w*((m*m-r*r)*l-2*m*r*a))==0,'triad contraction')
    # The signed sine factors sa,sb,sc have angles summing to zero.
    # Substitute ca=cb*cc-sb*sc and ca^2=1-sa^2.
    sb,sc,cb,cc,X,Y=sp.symbols('sb sc cb cc X Y')
    ca=cb*cc-sb*sc
    gap=ca**2+cb**2*X**2+cc**2*Y**2-2*sb*sc*X*Y+X**2*Y**2
    require(sp.expand(gap-(X*Y+ca)**2-(cb*X-cc*Y)**2)==0,'triad squares')
    require(g3*Q(16,9)>Q('635.77752211')**3,'triad threshold')
    return dict(status='PASS',scope='exact scalar and polynomial reductions conditional on cited analytic lemmas',
                gamma0=['518.892996492','518.892996493'],overlap_limit_squared=str(1-q*q),
                cubic_upper_at_cut=str(at_q),explicit_threshold=['524.82278113','524.82278114'],
                doubling_lower='363.77',triad_threshold_lower='635.77752211',
                triad_x_lower=str((g3*Q(16,9)*1728/54**3)//1),x_lower=str(g3/54**3*1728//1),regularity='OPEN',proof_global=False)

if __name__=='__main__':
    d=certify()
    print(json.dumps(d,indent=2))
    if len(sys.argv)>1:
        Path(sys.argv[1]).write_text(json.dumps(d,indent=2)+'\n')
