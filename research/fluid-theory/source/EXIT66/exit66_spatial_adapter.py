"""EXIT66: rational low-frequency and compact smooth Leray adapter on R^3.
Conditional only on the stated uniform EXIT63 bounds and standard bilinear symbol.
No FFT, no claim of full spatial or PDE certificate. Standard library only.
"""
from fractions import Fraction as F
import json
from pathlib import Path
T=F(12,5); nu=F(2,25); K=F(77,200); a=nu-K*F(3,2000)-F(1,10000)
piL=F(333,106); piU=F(22,7); eL=F(65,24)
A=F(1,5); H0=F(669,1000); H1=F(1153,1000); Hi=F(33,1000)
# H0=A sqrt(pi/2) sum sigma^-1, H1=A*(3 pi/4)*sum sigma^-2
assert A*A*piU/2*F(8,3)**2 < H0**2
assert A*3*piU/4*F(22,9)<H1
# sup r exp(-sigma^2 r^2/2)=1/(sigma sqrt(e))
assert A*A*F(17,4)**2/((2*piL)**3*eL)<Hi**2
S=F(3873,1000); assert S*S>T/(2*nu)
# EXIT63, page 372: monotone accumulated upper bounds on [0,T].
D0=F(112036,10**6); D1=F(177144,10**6); D2=F(259657,10**6)
M10=H0+D0; M11=H1+D1
# r * integral exp(-nu*(t-s)*r^2) ds <= sqrt(T/(2nu)):
# derivative of (1-exp(-x))^2 <= 1/2 for x>=0.
D1i=S*H0*Hi/2
D2i=S*D0*(Hi+D1i/2)
M1i=Hi+D1i
C_HH=H0*Hi
C_11=M10*M1i
C_12=min(M10*D2i,D2*M1i)
C_22=D2*D2i
CF=C_12+C_22/2
# Exact source: |N(H)|/r <= C_HH/2. For d2 source <= D0*(Hi+D1i/2).
# Hhat/r <= A*(43/8)*(2*pi)^(-3/2) < 0.069.
Hdiv=F(69,1000); assert A*A*F(43,8)**2/((2*piL)**3)<Hdiv**2
P2div=Hdiv+T*(C_HH/2+D0*(Hi+D1i/2))

def moment(p,m):
    # integral_0^1 x^p (1-x^2)^m dx; integration by parts.
    if m==0:return F(1,p+1)
    return F(2*m,p+1)*moment(p+2,m-1)
def I(j,eps,m):return 4*piU*eps**(j+4)*moment(j+3,m)

def adapter(eps,m):
    # P_eps=I-kk^T q; q=(1-(1-r^2/eps^2)^m)/r^2 in ball, 1/r^2 outside.
    # Unprojected symmetric stress bound uses coefficient 1 (not 1/2).
    e1={j:T*C_HH*I(j,eps,m) for j in [-1,0,1]}
    # compare Q_eps(p1_eps,p1_eps) to Q_eps(p1,p1), then to Q(p1,p1).
    e2m=T*(C_11*I(-1,eps,m)+2*M10*e1[0]+e1[0]**2)
    e20=T*(C_11*I(0,eps,m)+2*(M11*e1[0]+M10*e1[1]+e1[0]*e1[1]))
    ed=e1[0]+e20
    # R=2Q(p1,d2)+Q(d2,d2). Smooth projector contraction, unprojected factor 1.
    f=T*(2*CF*I(-1,eps,m)+2*(M10*ed+D2*e1[0]+e1[0]*ed)+2*D2*ed+ed**2)
    g=T*F(109,200)/a*(M10+D2+e20)*e20
    return dict(epsilon=eps,m=m,p1_chi0_error=e1[0],p1_chi1_error=e1[1],p2_chi0_error=e20,p2_chim1_error=e2m,residual_integral_error=f,Gamma_integral_error=g)

def encode(x):
    if isinstance(x,F): return {'rational':str(x),'decimal':float(x)}
    if isinstance(x,list):return [encode(y) for y in x]
    if isinstance(x,dict):return {k:encode(v) for k,v in x.items()}
    return x

def run():
    cubes=[]
    for dk in [F(1,8),F(1,12),F(1,16),F(1,20),F(1,32)]:
        cubes.append(dict(dk=dk,F_integral=T*CF*dk**3,p2_chim1=P2div*dk**3))
    rows=[adapter(ep,m) for ep in [F(1,20),F(1,10),F(1,5)] for m in [4,8,12]]
    return dict(status='conditional analytic adapter, not complete spatial certificate',H0=H0,H1=H1,H_inf=Hi,D1_inf=D1i,D2_inf=D2i,CF=CF,P2_div=P2div,cubes=cubes,adapters=rows)
if __name__=='__main__':
    out=run(); print(json.dumps(encode(out),indent=2));Path(__file__).with_name('exit66_spatial_adapter.json').write_text(json.dumps(encode(out),indent=2)+'\n')
