"""HYP10: exact scalar pump cancellation in the HYP09 ADM family.
Research only: quadratic FLRW sector, no NHC or physical certification.
"""
import json
import sympy as s
import numpy as np
from scipy.integrate import solve_ivp

def run():
    t,e,p=s.symbols('t eta p',real=True)
    a=s.sqrt(1+t*t); H=t/(1+t*t); th=1/a
    I=(t*a+s.asinh(t))/2
    G=2/a**2; F=1/a**2
    C=(I+s.asinh(t))/a**2
    P0=-2*s.diff(H,t)-3*H**2
    q=2*(th-H); p1=2*s.diff(H,t)-3*H*q
    p2=(G-3)*th**2-p1+3*H**2
    B1=(C-1)/2
    N,z=s.symbols('N z',real=True)
    P=P0+p1*(N-1)+p2*(N-1)**2; Q=q*(N-1); B=s.Rational(1,2)+B1*(N-1)
    L=N*P+3*(H+z)*Q-3*(H+z)**2/N
    def coeff(i,j):return s.simplify(s.diff(L,N,i,z,j).subs({N:1,z:0})/s.factorial(i)/s.factorial(j))
    Theta=coeff(1,1)/6; Sigma=coeff(2,0)
    Gcheck=s.simplify(Sigma/Theta**2+3); Fcheck=s.simplify(s.diff(a*C/Theta,t)/a-1)
    Z=s.cosh(e)**(1-p)
    pump=(1-p)/s.cosh(e)**2+(1-p)**2*s.tanh(e)**2
    checks=dict(lapse=coeff(1,0)==0,scale=s.simplify(P0+2*s.diff(H,t)+3*H**2)==0,theta=s.simplify(Theta-th)==0,kinetic=s.simplify(Gcheck-G)==0,gradient=s.simplify(Fcheck-F)==0,mixing=s.simplify(2*s.diff(N*B,N).subs(N,1)-C)==0,speed=s.simplify(Fcheck/Gcheck)==s.Rational(1,2),pump=s.simplify(s.diff(Z,e,2)/Z-pump)==0,zero_pump=pump.subs(p,1)==0,vanishing_kinetic=s.limit(G,t,s.oo)==0,asymptotic_mixing=s.limit(C,t,s.oo)==s.Rational(1,2) and s.limit(C,t,-s.oo)==-s.Rational(1,2))
    checks={k:bool(v) for k,v in checks.items()}; assert all(checks.values()),checks
    rows=[]; exact_error=0.
    for T in (20,100):
      E=np.arcsinh(T); es=np.linspace(-E,E,8001); aa=np.cosh(es)
      for pp in (0.,.25,.5,.75,1.):
        gains=[]
        for k in (.1,1.,10.,30.):
          w=k/np.sqrt(2)
          def rhs(x,y):return [y[1],-2*(1-pp)*np.tanh(x)*y[1]-w*w*y[0]]
          sol=solve_ivp(rhs,(-E,E),(1.,0.),t_eval=es,rtol=1e-11,atol=1e-13,method='DOP853'); assert sol.success
          if pp==1.:
            exact=np.cos(w*(es+E)); exact_error=max(exact_error,float(np.max(np.abs(sol.y[0]-exact))))
          if pp==0.:
            # v=a*zeta; v''+(w^2-1)v=0, v(-E)=cosh(E), v'(-E)=-sinh(E)
            d=es+E; nu=w*w-1; v0=np.cosh(E); v1=-np.sinh(E)
            if nu>0:
              rr=np.sqrt(nu); vv=v0*np.cos(rr*d)+v1*np.sin(rr*d)/rr
            else:
              rr=np.sqrt(-nu); vv=v0*np.cosh(rr*d)+v1*np.sinh(rr*d)/rr
            exact_error=max(exact_error,float(np.max(np.abs(sol.y[0]-vv/aa))))
          gains.append(dict(k=k,max_abs_zeta=float(np.max(np.abs(sol.y[0])))))
        rows.append(dict(T=T,p=pp,min_G=2/(1+T*T)**pp,max_gain=max(g['max_abs_zeta'] for g in gains),gains=gains))
    assert exact_error<1e-5,exact_error
    return dict(checks=checks,functions={k:str(s.factor(v)) for k,v in dict(P0=P0,p1=p1,p2=p2,q=q,B1=B1,Gs=G,Fs=F,C=C,pump=pump).items()},sweep=rows,max_exact_numerical_difference=exact_error,physical_validation=False,nhc_status='UNKNOWN',scope='Fixed HYP09 flat FLRW background; reconstructed ADM quadratic sector for p=1; other p tested at quadratic mode level only. Unit initial zeta and zero derivative, sampled maxima; no nonlinear stability, GR limit or strong-coupling certificate.')
if __name__=='__main__':print(json.dumps(run(),indent=2))
