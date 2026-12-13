"""Composite R3 certificate: R3-33/34, BRIDGE31/32, SIGNED30.
Full-space sufficient analytic majorants, not a DNS. Standard-library Fraction.
"""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import json, argparse
import r3_33 as old
import r3_34 as geo
up=old.up; root=old.root_interval; power=old.power_interval; ex=old.ex
NU=old.NU
PI_LO=16*old.atan_bounds(Q(1,5))[0]-4*old.atan_bounds(Q(1,239))[1]
PI_HI=16*old.atan_bounds(Q(1,5))[1]-4*old.atan_bounds(Q(1,239))[0]

def exp_bracket(x,n=40):
    p=sum(x**j/factorial(j) for j in range(n+1)); r=x**(n+1)/factorial(n+1)
    return p,p+r/(1-x/(n+2))
xl,xh=Q('1.25643120'),Q('1.25643122')
assert exp_bracket(xl)[1]<1+2*xl and exp_bracket(xh)[0]>1+2*xh
zeta_hi=sum(1/(k*k*root(Q(k),2)[0]) for k in range(1,201))+Q(2,3)/(200*root(Q(200),2)[0])
PI32_LO=PI_LO*root(PI_LO,2)[0]; PI32_HI=PI_HI*root(PI_HI,2)[1]
GATE=Q('294.8679'); assert GATE<45*PI32_LO*xl*xl/zeta_hi
assert Q('2.7')>(3+Q('1.415'))*Q('.607')
assert 3*Q('1.733')<2*Q('2.718')
assert Q('.565')**2*PI_LO>1 and Q('4.52')**2*PI_LO>64
mstar=Q('.638173'); assert mstar>2*root(xh,2)[1]/(1+2*xl)
yl,yh=Q('.45986453'),Q('.45986455')
assert (1+yl)**7<(1+6*yl)**2 and (1+yh)**7>(1+6*yh)**2
gstar=Q('.901968'); assert gstar>(1-power(1+yh,-Q(5,2))[0])/root(yl,2)[0]
LIMIT=2*PI_LO*NU**2

def sq(x): return root(x,2)[1]

def bounds(A,l,r,ref):
    w=1+2*NU*l;z=1+2*NU*r; pw=lambda p: old.negpow(w,p)
    s=Q('.36788')*A*pw(Q(5,2)); H=Q('1.8')*A*pw(3)
    P=old.B0*A*pw(Q(5,4)); P1=old.B1*A*pw(Q(7,4))
    # p=v+d, exactly defined first Duhamel correction, or p=v+t N(v,v)
    if ref=='heat':return tuple(map(up,(s,H,old.D[0]*A*A*pw(Q(15,4)),old.D[1]*A*A*pw(Q(17,4)),Q('.257')*A*A*pw(Q(13,4)),P,P1,Q(0),Q(0))))
    if ref=='picard':
        J=up((1-power(z,-Q(3,2))[0])/(3*NU))
        D=[up(A*A*old.D[j]*J*pw(Q(5+2*j,4))) for j in range(3)]
        M=[up(A*A*old.M[j]*J*pw(Q(4+j,2))) for j in range(3)]
        lin0=lin1=linm=Q(0)
    elif ref=='tangent':
        D=[up(A*A*old.D[j]*r*pw(Q(15+2*j,4))) for j in range(3)]
        M=[up(A*A*k*r*pw(Q(9+j,2))) for j,k in enumerate(map(Q,['.565','1.5','4.52']))]
        # (t n)_t-νΔ(t n)-n = t(n_t-νΔn). Dual moment E[(y/2-5)^2/y]=5/4-5+25/3=55/12.
        lin0=r*Q('1.314')*NU*A*A*pw(Q(19,4));lin1=r*Q('2.381')*NU*A*A*pw(Q(21,4))
        # Verify constants with parent exact n norm and radial moments.
        assert Q('1.314')**2>old.D[0]**2*Q(35,4) and Q('2.381')**2>old.D[0]**2*Q(115,4)
        linm=r*Q('.951')*NU*A*A*pw(Q(17,4)); assert Q('.951')**2>old.D[0]**2*Q(55,12)
    else: raise ValueError(ref)
    V=Q('.607')*A*pw(2);G=Q('1.733')*A*pw(Q(5,2))
    # Axisymmetry: mixed term azimuthal, d·∇d and linear defect poloidal.
    mix0=min(V*D[1]+G*D[0],2*A*pw(Q(5,2))*D[0]);self0=M[0]*D[1]
    mix1=min(2*G*D[1]+V*D[2]+H*D[0],2*A*pw(Q(5,2))*D[1]+Q('2.7')*A*pw(3)*D[0]);self1=M[1]*D[1]+M[0]*D[2]
    r0=sq(mix0**2+(lin0+self0)**2);r1=sq(mix1**2+(lin1+self1)**2)
    # ||Λ^-1 P div T||2 <= ||T||2; v·d=0 pointwise, so cross and self tensors orthogonal.
    rm=linm+D[0]*sq(2*V**2+M[0]**2)
    # p=v+d, vhat perpendicular dhat at each frequency. Norm and spectral square add.
    return tuple(map(up,(s+M[1]/2,H+M[2],r0,r1,rm,sq(P**2+D[0]**2),sq(P1**2+D[1]**2),D[0],D[1])))

def window(A,t,h,a,b,ref):
    s,H,r0,r1,rm,*_=bounds(A,t,t+h,ref)
    a0=up(ex(s*h)*(a+h*r0));a1=up(sq(ex(2*s*h)*(a*a+h*rm*rm/(2*NU))));aw=min(a0,a1)
    k=2*s;c=up(H*aw+r1);bw=up(ex(k*h)*(b+h*c))
    if aw*bw>=LIMIT:return None
    theta=up(sq(aw*bw/LIMIT));
    if theta>=1:return None
    if aw==0:be=Q(0)
    else:
        d=NU*(1-theta)/aw**2;f=k*b+c-d*b**3; L=k-3*d*b*b
        I=h*ex(max(L,0)*h) if f>=0 else h/(1+max(-L,0)*h)
        be=up(min(bw,b+f*I)); assert be>=0
    return aw,be,dict(t=t+h,h=h,a=aw,b=be,theta=theta,window_ratio=aw*bw/LIMIT,bwindow=bw,dual=rm,a_dual=a1,a_direct=a0,r0=r0,r1=r1)

def gate(A,t,a,b,ref):
    *_,d0,d1=bounds(A,t,t,ref)
    w=1+2*NU*t
    refcap=up(PI32_HI*A*A*gstar/(2*NU**2*w**3)+mstar*d0*d1/(2*NU**2))
    errcap=up(mstar*a*b/(2*NU**2))
    total=up((sq(refcap)+sq(errcap))**2)
    return total,refcap,errcap

def run(A,eps,ref,h=Q('.005'),T=Q('.6')):
    a=up(old.B0*eps);b=up(old.B1*eps);t=Q(0);rows=[];best=None
    while True:
        total,pc,ec=gate(A,t,a,b,ref)
        if best is None or total<best[0]:best=(total,t)
        if total<GATE:status='ENTRY';break
        if t>=T:status='HORIZON';break
        step=min(h,T-t);rec=None
        for _ in range(10):
            rec=window(A,t,step,a,b,ref)
            if rec is not None:break
            step/=2
        if rec is None:status='ABSORPTION_FAILED';break
        a,b,info=rec;t+=step;rows.append(info)
    return dict(A=A,eps=eps,ref=ref,status=status,T=t,gate=total,reference=pc,error=ec,a=a,b=b,best=best[0],best_t=best[1],steps=len(rows),peak_ratio=max((x['window_ratio'] for x in rows),default=Q(0)),rows=rows)

def monitor(A,eps,K,h=Q('.005'),T=Q('.1')):
    # Separate heat-reference proof of signed smooth donor P=J-νR and Z'.
    # V=W_K-ρ W_{K/2}, rho=1/16, r=(|xi|²-19K²/16)V.
    a=up(old.B0*eps);b=up(old.B1*eps);U=old.B0*(A+eps);t=Q(0);out=[]
    D_L=up(4*sq(K**5)/(PI_LO*root(Q(5),2)[0]));c=Q(15,16)
    while t<T:
        h1=min(h,T-t);rec=window(A,t,h1,a,b,'heat')
        if rec is None:break
        a,b,info=rec;bw=info['bwindow'];w=1+2*NU*t;z=w+2*NU*h1
        P=old.B0*A*old.negpow(w,Q(5,4));P1=old.B1*A*old.negpow(w,Q(7,4))
        p2lo=A*A*PI32_LO*power(z,-Q(5,2))[0];g2lo=Q(5,2)*A*A*PI32_LO*power(z,-Q(7,2))[0]
        # L=V-c supported in |xi|<=2K and |L|<=1. J(p)=0 by swirl/poloidal orthogonality.
        jerr=up(D_L*(P*(U+P)+U*U)*a)
        rlo=c*max(Q(0),g2lo-4*K*K*P*P)-c*(2*P1+bw)*bw
        zlo=(c*p2lo-A*A*4*PI_HI*(2*K)**5/5)/2-c*(U+P)*a/2
        Phi=jerr-NU*rlo;Zd=Phi-Q(19,8)*NU*K*K*max(Q(0),zlo)
        out.append(dict(t=t+h1,J_upper=jerr,R_lower=rlo,Z_lower=zlo,P_upper=Phi,Zdot_upper_if_Z_positive=Zd,pass_sign=(zlo>0 and Phi<0)))
        t+=h1
    return dict(A=A,eps=eps,K=K,T=t,windows=len(out),passed=sum(x['pass_sign'] for x in out),rows=out)

def main():
    cli=argparse.ArgumentParser();cli.add_argument('--quick',action='store_true');args=cli.parse_args()
    cases=[(Q(A),Q(e),r) for r in ('heat','picard','tangent') for A,e in [(' .8876','0'),('.90','0'),('.92','0'),('.94','0'),('.96','0'),('1','0'),('.90','.005'),('.92','.01'),('.90','.02')]]
    if args.quick:cases=[(Q('.92'),Q(0),r) for r in ('heat','picard','tangent')]
    fine=[(Q(A),Q(e),r) for r in ('picard','tangent') for A,e in [('.90','.01'),('.905','0'),('.91','0'),('.915','0'),('.905','.003'),('.90','.005')]] if not args.quick else []
    rows=[]
    for A,e,r in cases:
        v=run(A,e,r);v['h']=Q('.005');rows.append(v);print(r,float(A),float(e),v['status'],'T',float(v['T']),'best',float(v['best']),'n',v['steps'],flush=True)
    for A,e,r in fine:
        v=run(A,e,r,h=Q('.0025'));v['h']=Q('.0025');rows.append(v);print(r,float(A),float(e),v['status'],'T',float(v['T']),'best',float(v['best']),'n',v['steps'],flush=True)
    monitors=[monitor(Q('.90'),Q(e),Q(K)) for e in ('0','.005') for K in ('.25','.5','.75','1')]
    for x in monitors:print('donor',float(x['eps']),float(x['K']),x['passed'],x['windows'],flush=True)
    assert all(w['theta']<1 and w['window_ratio']<1 for v in rows for w in v['rows'])
    assert all(v['gate']<GATE for v in rows if v['status']=='ENTRY')
    Path(__file__).with_name('composite35_results.json').write_text(json.dumps(old.enc(dict(gate=GATE,nu=NU,rows=rows,monitors=monitors)),indent=2))
if __name__=='__main__':main()
