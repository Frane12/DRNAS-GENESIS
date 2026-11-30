import sympy as s
import json
import numpy as np
from scipy.integrate import solve_ivp

t=s.symbols('t', real=True); a=s.sqrt(1+t*t); H=t/(1+t*t); th=1/a
I=(t*a+s.asinh(t))/2
C=2*I/a**2
P0=-2*s.diff(H,t)-3*H**2
q=2*(th-H)
p1=2*s.diff(H,t)-3*H*q
p2=-th**2-p1+3*H**2
B1=(C-1)/2
N,z,al,beta=s.symbols('N z al beta', real=True)
P=P0+p1*(N-1)+p2*(N-1)**2; Q=q*(N-1); B=s.Rational(1,2)+B1*(N-1)
# Homogeneous lapse and scale perturbations: z=delta H, alpha=delta N.
L=N*P+3*(H+z)*Q-3*(H+z)**2/N
coeff=lambda i,j:s.simplify(s.diff(L,N,i,z,j).subs({N:1,z:0})/s.factorial(i)/s.factorial(j))
Sigma=coeff(2,0); Theta=coeff(1,1)/6
G=s.simplify(Sigma/Theta**2+3); F=s.simplify(s.diff(a*C/Theta,t)/a-1)
R=s.simplify(6*(s.diff(H,t)+2*H**2)); K=s.simplify(12*((s.diff(H,t)+H**2)**2+H**4))
checks={k:bool(v) for k,v in dict(lapse=coeff(1,0)==0,scale=s.simplify(P0+2*s.diff(H,t)+3*H**2)==0,theta=s.simplify(Theta-th)==0,sigma=s.simplify(Sigma+th**2)==0,gradient=F==1,kinetic=G==2,spatial_mixing=s.simplify(2*s.diff(N*B,N).subs(N,1)-C)==0,curvature_R=s.simplify(R-6/(1+t*t))==0,curvature_K=s.simplify(K-12*(1+t**4)/(1+t*t)**4)==0,asymptotic_minus=s.limit(C,t,-s.oo)==-1,asymptotic_plus=s.limit(C,t,s.oo)==1).items()}
assert all(checks.values()),checks
# actual propagation of linear scalar modes, zeta''+3H zeta'+k^2/(2a^2) zeta=0
runs=[]
for k in [0.1,1,10,30]:
 def rhs(t,y):return [y[1],-3*t/(1+t*t)*y[1]-k*k/(2*(1+t*t))*y[0]]
 ts=np.linspace(-20,20,4001)
 sols=[solve_ivp(rhs,(-20,20),[1,0],t_eval=ts,rtol=tol,atol=tol*.01,method='DOP853') for tol in [1e-9,1e-11]]
 assert all(v.success for v in sols)
 runs.append(dict(k=k,max_abs_zeta=float(np.max(np.abs(sols[1].y[0]))),max_difference=float(np.max(np.abs(sols[0].y-sols[1].y))),samples=len(ts)))
print(json.dumps(dict(checks=checks,coefficients={k:str(v) for k,v in dict(a=a,H=H,theta=Theta,C=C,P0=P0,p1=p1,p2=p2,q=q,B1=B1,Fs=F,Gs=G,R=R,K=K).items()},runs=runs,physical_validation=False,nhc_status='UNKNOWN',scope='Spatially flat FLRW, unitary-gauge GLPV ADM action, exact background and quadratic coefficients only. No full GR limit in past, constraint conditioning and nonlinear strong coupling not certified.'),indent=2))
