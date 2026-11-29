"""HYP16: coupled scalar constraints and finite linear evolution in HYP15.
Newtonian gauge, nonzero Fourier modes, flat FLRW, normalized units 8*pi*G=1.
Research only; no nonlinear, NHC or physical certificate.
"""
import json
import sympy as s
import numpy as np
from scipy.integrate import solve_ivp

def run():
    t,z,kappa,d,h=s.symbols('t z kappa d h',real=True)
    e=s.Matrix([1,-1]); M=s.Matrix([[kappa,h-kappa*d],[h-kappa*d,kappa*d*d-h*(d+1)]])
    C=M+s.diag(-z/d,z); B=C-s.Rational(3,2)*e*e.T
    H=t/(3*(1+t*t)); rho=1/(3*(1+t*t)); j=4/(3*(1+t*t)**2)
    bg={d:1+j,h:3*s.diff(H,t)}
    fact=s.factor(B.det()); expected=-(z-h+s.Rational(3,2)*(d-1))*(z+d*(kappa*(d-1)-h))/d
    q,P,v,k=s.symbols('q P v k',real=True)
    # momentum S=Psi_dot+H*Psi; Hamiltonian z*Psi=-v*(pi+3H*q)/2
    # q=delta psi, pi=delta psi_dot-v*Psi, v=psi_dot.
    S=v*q/2*(z-3*s.diff(H,t))/(z+3*rho)
    Pdot=S-H*P; qdot=-3*H*q+(v-2*z/v)*P
    pi=-2*z*P/v-3*H*q
    def td(f):return s.diff(f,t)+s.diff(f,z)*(-2*H*z)+s.diff(f,v)*(-3*H*v)+s.diff(f,q)*qdot+s.diff(f,P)*Pdot
    matter=s.factor(td(pi)+3*H*pi+z*q-3*v*Pdot)
    # v^2=2rho on the isotropic stiff matter background.
    matter=s.factor(matter.subs(v*v,2*rho))
    checks={
      'fixed_bounce':s.factor(C.det().subs({d:s.Rational(7,3),h:1,kappa:1})+(z-1)*(9*z+7)/21)==0,
      'coupled_bounce':s.factor(B.det().subs({d:s.Rational(7,3),h:1,kappa:1})+(z+1)*(9*z+7)/21)==0,
      'general_factor':s.factor(fact-expected)==0,
      'first_factor':s.simplify((-h+s.Rational(3,2)*(d-1)).subs(bg)-3*rho)==0,
      'second_factor':s.simplify((kappa*(d-1)-h).subs(bg)-(4*kappa/3-1+t*t)/(1+t*t)**2)==0,
      'inverse_projection':s.factor((e.T*B.adjugate()*e)[0]+B.det()*(d-1)/(z-h+s.Rational(3,2)*(d-1)))==0,
      'matter_constraint_consistency':matter==0,
    }
    checks={a:bool(b) for a,b in checks.items()}; assert all(checks.values()),(checks,matter)
    rows=[]
    for T in (10.,50.,100.):
      for kk in (.01,.1,1.,10.):
        def mat(t):
          a=(1+t*t)**(1/6); hh=t/(3*(1+t*t)); rr=1/(3*(1+t*t)); hd=(1-t*t)/(3*(1+t*t)**2); vv=np.sqrt(2*rr); zz=kk*kk/a**2
          return np.array([[-3*hh,vv-2*zz/vv],[vv/2*(zz-3*hd)/(zz+3*rr),-hh]])
        ts=np.linspace(-T,T,2001)
        sols=[solve_ivp(lambda t,y:(mat(t)@y.reshape(2,2)).ravel(),(-T,T),np.eye(2).ravel(),t_eval=ts,rtol=tol,atol=tol/100,method='DOP853') for tol in (1e-8,1e-10)]
        assert all(vv.success for vv in sols)
        U=sols[1].y.T.reshape(-1,2,2); U0=sols[0].y.T.reshape(-1,2,2); gain=np.linalg.svd(U,compute_uv=False)[:,0]
        # trace=-4H; determinant=(a_initial/a)^4
        target=((1+T*T)/(1+ts*ts))**(2/3)
        rows.append(dict(T=T,k=kk,max_state_gain=float(gain.max()),max_relative_matrix_difference=float(np.max(np.abs(U-U0))/max(1.,np.max(np.abs(U)))),max_relative_det_error=float(np.max(np.abs(np.linalg.det(U)/target-1))),samples=len(ts)))
    return dict(checks=checks,fixed_bounce_det=str(s.factor(C.det().subs({d:s.Rational(7,3),h:1,kappa:1}))),coupled_bounce_det=str(s.factor(B.det().subs({d:s.Rational(7,3),h:1,kappa:1}))),general_det=str(fact),rows=rows,physical_validation=False,nhc_status='UNKNOWN',scope='Nonzero scalar Fourier modes in Newtonian gauge on isotropic HYP15 background. Coupled momentum, Hamiltonian, regulator and matter constraints; no reduced action, ghost test, full causal analysis, anisotropic perturbations or nonlinear stability.')

if __name__=='__main__': print(json.dumps(run(),indent=2))
