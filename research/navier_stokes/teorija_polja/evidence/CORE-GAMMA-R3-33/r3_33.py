"""R3-33: rational dissipative bootstrap for heat/Picard Gaussian references.
Whole-space unforced incompressible NS, initial width 1. No DNS or universal claim.
"""
from fractions import Fraction as Q
from math import isqrt, factorial
from pathlib import Path
import json, argparse
S=10**22
PI_LO=Q(314159,100000); PI_HI=Q(22,7); NU=Q(2,25)

def atan_bounds(x):
    p=sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(12))
    return p,p+x**25/25
l,h=atan_bounds(Q(1,5)); l2,h2=atan_bounds(Q(1,239))
assert PI_LO<16*l-4*h2 and 16*h-4*l2<PI_HI
D=(Q('.444'),Q('.993'),Q('2.627'))
M=(Q('.377'),Q(1),Q('3.01'))
B0=Q('2.362'); B1=Q('3.735')
for j,d in enumerate(D):
    mult=[1,5,35][j]
    assert d**4>mult**2*PI_HI**3/800
assert M[0]**2>Q(4,9)/PI_LO and M[2]**2>Q(256,9)/PI_LO
assert B0**4>PI_HI**3 and B1**4>Q(25,4)*PI_HI**3
assert sum(Q(1,factorial(i)) for i in range(8))>Q('2.718')>Q(8,3)
assert Q('.607')**2*Q('2.718')>1
assert Q('1.733')**2>3 and Q('1.415')**2>2
assert (2*Q('1.415')+Q('1.733'))*Q('.607')+3*Q('1.733')*Q('.607')**3<4

def up(x):
    x=Q(x); return Q(-(-x.numerator*S//x.denominator),S)

def root_interval(x,n):
    x=Q(x); assert x>=0 and n in (1,2,4)
    if n==1:return x,x
    z=x.numerator*S**n//x.denominator
    t=isqrt(z) if n==2 else isqrt(isqrt(z))
    lo=Q(t,S); hi=lo if lo**n==x else Q(t+1,S)
    assert lo**n<=x<=hi**n
    return lo,hi

def power_interval(x,p):
    p=Q(p); x=Q(x); assert x>0 and p.denominator in (1,2,4)
    lo,hi=root_interval(x**abs(p.numerator),p.denominator)
    if p<0:
        assert lo>0
        return 1/hi,1/lo
    return lo,hi

def negpow(w,p):return up(power_interval(w,-Q(p))[1])

def ex(x):
    assert 0<=x<16
    return up((1-x/16)**(-16))

def bounds(A,l,r,ref,nu):
    w=1+2*nu*l; z=1+2*nu*r
    # Every negative power bounded at left; increasing J at right.
    pow=lambda n:negpow(w,n)
    s=Q(3,8)*A*pow(Q(5,2)); H=4*A*pow(3)
    P=B0*A*pow(Q(5,4)); P1=B1*A*pow(Q(7,4))
    if ref=='heat':return tuple(map(up,(s,H,D[0]*A*A*pow(Q(15,4)),D[1]*A*A*pow(Q(17,4)),P,P1)))
    assert ref=='picard'
    J=up((1-power_interval(z,-Q(3,2))[0])/(3*nu))
    dl=[up(A*A*D[j]*J*pow(Q(5+2*j,4))) for j in range(3)]
    dm=[up(A*A*M[j]*J*pow(Q(4+j,2))) for j in range(3)]
    V=Q('.607')*A*pow(2); G=Q('1.733')*A*pow(Q(5,2))
    r0=V*dl[1]+G*dl[0]+dm[0]*dl[1]
    r1=2*G*dl[1]+V*dl[2]+H*dl[0]+dm[1]*dl[1]+dm[0]*dl[2]
    # Odd real vector fields have imaginary odd Fourier coefficients; solenoidal
    # symmetric-gradient coefficients have eigenvalues ± |k||dhat|/2,0.
    return tuple(map(up,(s+dm[1]/2,H+dm[2],r0,r1,P+dl[0],P1+dl[1])))

def step(A,l,h,a,b,ref,nu):
    s,H,r0,r1,_,_=bounds(A,l,l+h,ref,nu)
    aw=up(ex(s*h)*(a+h*r0))
    c=up(H*aw+r1); k=2*s
    bw=up(ex(k*h)*(b+h*c))
    limit=2*PI_LO*nu*nu
    if aw*bw>=limit:return None
    # Entire-window undamped bound certifies strict absorption by first exit.
    theta=up(root_interval(aw*bw/limit,2)[1])
    if theta>=1:return None
    if aw==0:be=Q(0)
    else:
        d=nu*(1-theta)/aw**2
        # Concave cubic f(z)=kz+c-dz^3 lies below its tangent at b.
        f=k*b+c-d*b**3; L=k-3*d*b*b
        # Linear comparison: for f>=0 use upper integral; for f<0 use lower.
        I=h*ex(max(L,0)*h) if f>=0 else h/(1+max(-L,0)*h)
        be=up(min(bw,b+f*I)); assert be>=0
    return aw,be,bw,theta,dict(s=s,H=H,r0=r0,r1=r1)

def run(A,eps,ref,nu=NU,T=Q(100),step_ratio=Q(1,25)):
    # u0=A Jx g + eps J2(x-c)g_c, J2 rotation about x-axis, c=(1,0,0).
    # Reference built from base swirl only; perturbation enters initial norm bounds.
    a=up(B0*eps); b=up(B1*eps);t=Q(0);limit=2*PI_LO*nu*nu;maxratio=Q(0);n=0;rows=[]
    while True:
        _,_,_,_,P,P1=bounds(A,t,t,ref,nu)
        ratio=up((a+P)*(b+P1)/limit)
        if ratio<1:
            return dict(A=A,eps=eps,ref=ref,status='GLOBAL_SWITCH',T=t,steps=n,a=a,b=b,total_ratio=ratio,max_window_ratio=maxratio,rows=rows)
        if t>=T:
            return dict(A=A,eps=eps,ref=ref,status='FINITE_ONLY',T=t,steps=n,a=a,b=b,total_ratio=ratio,max_window_ratio=maxratio,rows=rows)
        # rational rounded time step, grows with diffusion width; adaptive halving only on failed bootstrap.
        h=min(T-t,Q(max(1,int(step_ratio*(1+2*nu*t)*10000)),10000)); attempts=0
        while True:
            z=step(A,t,h,a,b,ref,nu)
            if z is not None:break
            attempts+=1;h/=2
            if attempts>=10:
                return dict(A=A,eps=eps,ref=ref,status='BOUND_FAILED',T=t,steps=n,a=a,b=b,total_ratio=ratio,max_window_ratio=maxratio,rows=rows)
        aw,be,bw,theta,co=z
        maxratio=max(maxratio,up(aw*bw/limit));n+=1;t+=h;a=aw;b=be
        rows.append(dict(t=t,h=h,a=a,b=b,b_window=bw,theta=theta,**co))

def enc(x):
    if isinstance(x,Q):return {'rational':str(x),'approx':float(x)}
    if isinstance(x,list):return [enc(y) for y in x]
    if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
    return x

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--quick',action='store_true');args=p.parse_args()
    cases=[(Q(A),Q(eps),r) for A,eps,r in [('.23','0','heat'),('.24','0','heat'),('.28','0','heat'),('.30','0','heat'),('.32','0','heat'),('.30','.001','heat'),('.28','.005','heat'),('.23','0','picard'),('.25','0','picard'),('.26','0','picard'),('.27','0','picard'),('.25','.001','picard'),('.26','.001','picard'),('.25','.005','picard')]]
    if args.quick:cases=cases[:2]
    out=[]
    for A,eps,r in cases:
        row=run(A,eps,r);out.append(row)
        print(r,float(A),float(eps),row['status'],'T',float(row['T']),'n',row['steps'],'ratio',float(row['total_ratio']),'max window',float(row['max_window_ratio']),flush=True)
    if not args.quick:
        (Path(__file__).parent/'r3_33_results.json').write_text(json.dumps(enc(dict(scope='rational whole-space dissipative bootstrap; special Gaussian data and perturbations only',nu=NU,rows=out)),indent=2))
