"""EXIT65: rational scalar checks and analytic temporal/high-frequency adapters.
No claim that the EXIT64 FFT nodes or spatial quadrature are certified.
Only Python standard library. Fractions and explicit upward rational rounding.
"""
from fractions import Fraction as F
from math import isqrt, comb, factorial
import json
S=10**22
T=F(12,5); nu=F(2,25); K=F(77,200); b=F(3,2000); eta=F(1,10000); a=nu-K*b-eta
PI_LO=F(333,106); PI_HI=F(22,7)
def up(x):
    x=F(x); return F(-(-x.numerator*S//x.denominator),S)
def sq(x):
    x=F(x); q=isqrt(x.numerator*S*S//x.denominator); return F(q+1,S)
def exp_up(x,n=60):
    x=F(x); assert 0<=x<n+2
    term=F(1); total=term
    for k in range(1,n+1): term*=x/k; total+=term
    term*=x/(n+1)
    return up(total+term/(1-x/(n+2)))
def exp_neg_up(x,n=100):
    x=F(x); assert x>=0
    term=F(1); total=term
    for k in range(1,n+1): term*=x/k; total+=term
    return up(1/total)
def mom(n): # upper E|Z|^n for standard 3d Gaussian
    if n==0: return F(1)
    if n==1: return 2*sq(2/PI_LO)
    return (n+1)*mom(n-2)
def inv_pow(x,m): # x^(-m/2), upper
    x=F(x); return up(x**(-(m//2))*(sq(1/x) if m%2 else 1))
def heat(j,t):
    return up(F(1,5)*PI_HI/4*mom(j+1)*sum(s**3*inv_pow(s*s+2*nu*t,j+4) for s in [F(1),F(1),F(3,2)]))
def bil(j,x,y):
    return up(sum(F(comb(j+1,l),2)*x[l]*y[j+1-l] for l in range(j+2)))
def deriv_bil(j,n,x):
    return up(sum(comb(n,k)*bil(j,x[k],x[n-k]) for k in range(n+1)))
def temporal(panel,order):
    # panel is interpolation width; coarse slabs are same width. Cubic nodes at thirds.
    count=int(T/panel); assert count*panel==T
    c=F(1,8) if order==2 else F(1,1944)
    leb=1 if order==2 else 2
    J=2*order+2
    acc={j:F(0) for j in range(0,J+1)}
    # error for first reference p1, and second reference p2 (NOT d2).
    E1={j:F(0) for j in [0,1]}; E2={j:F(0) for j in [-1,0]}
    iF=iG=iM=F(0)
    maxE=F(0)
    # EXIT63 global endpoint upper D0+D2, valid on whole interval by monotone construction;
    # use our own (possibly wider) independent P2 bounds if better.
    # H_j of the exact Gaussian heat field is independently bounded here.
    Mglobal=up(heat(0,F(0))+F(112036,10**6)+F(259657,10**6))
    for i in range(count):
        t=i*panel
        H=[{j:up(nu**n*heat(j+2*n,t)) for j in range(0,J+2-2*n)} for n in range(order+1)]
        # S_n,j = derivatives of N(H), up to n=order.
        Sder=[{j:deriv_bil(j,n,H) for j in range(0,J+1-2*n)} for n in range(order+1)]
        for j in acc: acc[j]=up(acc[j]+panel*Sder[0][j])
        P=[{j:up(H[0][j]+acc[j]) for j in acc}]
        for n in range(1,order+1):
            P.append({j:up(nu*P[n-1][j+2]+Sder[n-1][j]) for j in range(0,J+1-2*n)})
        for j in E1: E1[j]=up(E1[j]+panel*c*panel**order*Sder[order][j])
        for j in E2:
            # interpolation of exact N(p1); for j=-1 only p1 chi^0 needed.
            exact=deriv_bil(j,order,P)
            transfer=2*bil(j,P[0],E1)+bil(j,E1,E1)
            E2[j]=up(E2[j]+panel*(c*panel**order*exact+leb*transfer))
        # inherited EXIT63 endpoint M bound plus exact heat envelope; valid conditional on EXIT63.
        M=up(min(Mglobal,heat(0,t)+F(371693,10**6)))
        errF=up(M*E2[0]+E2[0]**2/2+P[0][0]*E1[0]+E1[0]**2/2)
        errG=up(F(109,200)/a*(M+E2[0])*E2[0])
        iF=up(iF+panel*errF); iG=up(iG+panel*errG)
        iM=up(iM+panel*(2*M*E2[0]+E2[0]**2))
    return dict(order=order, panel=str(panel), panels=count, E1_0=E1[0],E1_1=E1[1],E2_0=E2[0],E2_m1=E2[-1], int_F_error=iF,int_Gamma_error=iG,int_M2_error=iM)
def outer(panel):
    """Analytic interpolation remainder for OUTER time integrals, independent of node quadrature."""
    count=int(T/panel); assert count*panel==T
    order=4; J=2*order+4; acc1={j:F(0) for j in range(J+1)}; acc2=acc1.copy()
    rF=rG=F(0); max_dp2=max_dr=F(0)
    for i in range(count):
        t=i*panel
        H=[{j:up(nu**n*heat(j+2*n,t)) for j in range(J+2-2*n)} for n in range(order+1)]
        Sder=[{j:deriv_bil(j,n,H) for j in range(J+1-2*n)} for n in range(order+1)]
        for j in acc1:acc1[j]=up(acc1[j]+panel*Sder[0][j])
        P1=[{j:up(H[0][j]+acc1[j]) for j in acc1}]
        for n in range(1,order+1):
            P1.append({j:up(nu*P1[n-1][j+2]+Sder[n-1][j]) for j in range(J+1-2*n)})
        # Need one fewer spatial moment of p2 than of p1.
        S1=[{j:deriv_bil(j,n,P1) for j in range(J-2*n)} for n in range(order+1)]
        for j in range(J):acc2[j]=up(acc2[j]+panel*S1[0][j])
        P2=[{j:up(H[0][j]+acc2[j]) for j in range(J)}]
        for n in range(1,order+1):
            P2.append({j:up(nu*P2[n-1][j+2]+S1[n-1][j]) for j in range(J-2*n)})
        d=up(panel**4*P2[4][0]/1944)
        q=up(panel**4*(deriv_bil(-1,4,P2)+deriv_bil(-1,4,P1))/1944)
        M=up(min(P2[0][0],heat(0,t)+F(371693,10**6)))
        rG=up(rG+panel*F(109,200)/a*(M+d)*d)
        rF=up(rF+panel*q); max_dp2=max(max_dp2,d); max_dr=max(max_dr,q)
    return dict(panel=str(panel),panels=count,integral_F_remainder=rF,integral_Gamma_remainder=rG,max_p2_remainder=max_dp2,max_residual_remainder=max_dr)

def correlated_budget():
    # Conditional verified error allowances for the spatial reconstruction.
    e1=F(1,1000); e2=F(1,10000); M1=F(45,100); Z=F(5,1000); E=e1+e2
    ef=T*(e1*Z+(M1+Z)*e2+e1*e2+e2**2/2)
    eg=T*F(109,200)/a*(M1+Z+E)*E
    return dict(e1=e1,e_d2=e2,M1_upper=M1,d2_upper=Z,int_F_error=ef,int_Gamma_error=eg,endpoint_chi_m1_error=F(1,1000))

# Positive full-space Gauss envelopes: key=(variance,degree), value=coefficient.
def add(*terms):
    z={}
    for t in terms:
        for k,v in t.items(): z[k]=up(z.get(k,F(0))+v)
    return z
def scale(z,c): return {k:up(v*c) for k,v in z.items()}
def convol(a,b,der=1):
    z={}
    for (s,m),x in a.items():
        for (v,n),y in b.items():
            w=s+v; al=s/w; be=v/w; vv=s*v/w
            for i in range(m+1):
                for j in range(n+1):
                    # i,j powers of r; remaining powers of Gaussian Z
                    l=m+n-i-j; cm=up(mom(l)*vv**(l//2)*(sq(vv) if l%2 else 1))
                    c=up(x*y*F(comb(m,i)*comb(n,j),2)*al**i*be**j*cm)
                    k=(w,i+j+der); z[k]=up(z.get(k,F(0))+c)
    return z
def radial_tail(z,j,R):
    out=F(0)
    for (s,m),coef in z.items():
        ex=exp_neg_up(R*R/(2*s)); J={0:up(s/R*ex),1:up(s*ex)}
        n=m+j+2
        for l in range(2,n+1): J[l]=up(s*R**(l-1)*ex+(l-1)*s*J[l-2])
        out=up(out+coef*sq(2/PI_LO)*inv_pow(s,3)*J[n])
    return out

def tails():
    H={(F(1),1):F(2,5),(F(4,9),1):F(1,5)}
    N=convol(H,H); P1=add(H,scale(N,T)); D2=add(scale(convol(H,N),T*T),scale(convol(N,N),T**3/3)); P2=add(P1,D2)
    FR=add(scale(convol(P1,D2,0),2),convol(D2,D2,0))
    return [dict(R=R,p1_0=radial_tail(P1,0,F(R)),p1_1=radial_tail(P1,1,F(R)),p2_m1=radial_tail(P2,-1,F(R)),p2_0=radial_tail(P2,0,F(R)),p2_1=radial_tail(P2,1,F(R)),F=radial_tail(FR,0,F(R))) for R in [6,8,12,16,20,24,28]]
def envelope_l2_squared(z):
    # Integral of the square of a positive radial Gaussian-polynomial envelope.
    acc=F(0)
    for (s,m),x in z.items():
        for (v,n),y in z.items():
            w=s+v; vv=s*v/w; ell=m+n
            fac=inv_pow(2*PI_LO*w,3)
            acc=up(acc+x*y*fac*mom(ell)*vv**(ell//2)*(sq(vv) if ell%2 else 1))
    return acc

def origin():
    H={(F(1),1):F(2,5),(F(4,9),1):F(1,5)}
    N=convol(H,H); P1=add(H,scale(N,T)); D2=add(scale(convol(H,N),T*T),scale(convol(N,N),T**3/3))
    h2=envelope_l2_squared(H); p12=envelope_l2_squared(P1); d22=envelope_l2_squared(D2)
    C_H=up(F(43,40)*inv_pow(2*PI_LO,3))
    C1=up(C_H+T*h2/2); C2=up(C_H+T*p12/2); CF=up(sq(p12*d22)+d22/2)
    out=[]
    for eps in [F(1,100),F(1,200),F(1,500)]:
        out.append(dict(epsilon=str(eps),p1_0=up(PI_HI*C1*eps**4),p2_0=up(PI_HI*C2*eps**4),p2_m1=up(F(4,3)*PI_HI*C2*eps**3),F_integral=up(T*F(4,3)*PI_HI*CF*eps**3)))
    return dict(C1=C1,C2=C2,CF=CF,rows=out)

def truncation(rows):
    """Separate continuum input/output truncation (not the FFT quadrature)."""
    by={r['R']:r for r in rows}; l=by[16]; f=by[24]
    m10=up(heat(0,F(0))+F(112036,10**6)); m11=up(heat(1,F(0))+F(177144,10**6)); m20=up(m10+F(259657,10**6))
    # p2^L = H + heat * N(P_L p1). Difference from exact p2.
    e0=up(T*(m11*l['p1_0']+m10*l['p1_1']))
    em1=up(T*m10*l['p1_0'])
    # Error from cutting p2^L at R=16, compared to exact p2 (projection contraction).
    e0total=up(e0+l['p2_0']); em1total=up(em1+l['p2_m1'])
    # Residual evaluated with P_16 p1 and P_16 p2^L; then P_24 output.
    ferror=up(T*(m20*e0total+e0total**2/2+m10*l['p1_0']+l['p1_0']**2/2+f['F']))
    gerror=up(T*F(109,200)/a*(m20+e0total)*e0total)
    return dict(input_cut=16,output_p2_cut=16,output_residual_cut=24,p2_0_error=e0total,endpoint_m1_error=em1total,int_F_error=ferror,int_Gamma_error=gerror)

def combined_time_allowance(time,outerrow):
    """Uniform node error passed through cubic Bernstein conversion (max l1 row=17/3)."""
    lebB=F(17,3); e1=time['E1_0']; e2=time['E2_0']; m1=heat(0,F(0))+F(112036,10**6); m2=m1+F(259657,10**6)
    # Approximation errors in p2 and R at nodes, then control field error.
    r=up(m2*e2+e2**2/2+m1*e1+e1**2/2)
    f=up(T*lebB*r+outerrow['integral_F_remainder'])
    # Compare exact and approximate Bernstein controls. Their norm is at most
    # (17/3) times maximum node norm, not assumed equal to p2's own norm.
    D=up(lebB*e2); M=up(lebB*m2+D)
    g=up(T*F(109,200)/a*M*D+outerrow['integral_Gamma_remainder'])
    return dict(panel=time['panel'],int_F_error=f,int_Gamma_error=g,endpoint_chi_m1_error=time['E2_m1'])

def fmt(x):
    if isinstance(x,F): return {'rational':str(x),'decimal':float(x)}
    if isinstance(x,list):return [fmt(y) for y in x]
    if isinstance(x,dict):return {k:fmt(v) for k,v in x.items()}
    return x
if __name__=='__main__':
    ef=exp_up(F(4,5)); y=F(3,5000)*ef; total=F(1031,5000)+y; margin=nu/K-total
    assert y<b and margin>0
    out={'scalar':dict(a=a,exp_08_upper=ef,bootstrap_upper=y,b=b,exit_upper=total,threshold=nu/K,margin=margin), 'temporal':[], 'tails':tails(), 'outer':[], 'conditional_spatial_budget':correlated_budget()}
    for v in out['tails']: print('tail',v['R'],{k:float(x) for k,x in v.items() if k!='R'},flush=True)
    for order,h in [(2,F(1,10)),(2,F(1,20)),(4,F(1,25)),(4,F(1,50)),(4,F(1,100))]:
        v=temporal(h,order);out['temporal'].append(v);print('time',order,h,{k:float(x) for k,x in v.items() if isinstance(x,F)},flush=True)
    for h in [F(1,25),F(1,50),F(1,100)]:
        v=outer(h);out['outer'].append(v);print('outer',h,{k:float(x) for k,x in v.items() if isinstance(x,F)},flush=True)
    out['origin']=origin()
    print('origin',fmt(out['origin']),flush=True)
    out['truncation']=truncation(out['tails'])
    out['combined_time']=[combined_time_allowance(v,w) for v in out['temporal'] for w in out['outer'] if v['order']==4 and v['panel']==w['panel']]
    for k in ['truncation','conditional_spatial_budget','combined_time']:print(k,fmt(out[k]),flush=True)
    with open('/mnt/data/exit65_certificate.json','w') as f:json.dump(fmt(out),f,indent=2)
