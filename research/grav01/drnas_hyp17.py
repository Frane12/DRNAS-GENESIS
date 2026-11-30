"""HYP17: gauge-invariant comoving curvature reduction of HYP16.
Positive ODE integrating-factor energy is not a covariant physical Hamiltonian.
Research only, no NHC or physical certificate.
"""
import json
import sympy as s
import numpy as np
from scipy.integrate import solve_ivp

def run():
    t,z=s.symbols('t z',real=True)
    H=t/(3*(1+t*t)); rho=1/(3*(1+t*t)); hd=s.diff(H,t)
    a=(1+t*t)**s.Rational(1,6)
    dt=lambda x:s.diff(x,t)-2*H*z*s.diff(x,z)
    A=s.Matrix([[0,1-z/rho],[rho*(z-3*hd)/(z+3*rho),-H]])
    T=s.Matrix([[H,1],[z*(hd+rho)/(z+3*rho),-H*z/rho]])
    D=s.factor(H**2/rho+(hd+rho)/(z+3*rho))
    B=((T.applyfunc(dt)+T*A)*T.inv()).applyfunc(s.factor)
    M=s.factor(a**3/D); W=s.factor(-B[1,0]); num,den=map(s.expand,s.fraction(W/z))
    num,den=map(s.expand,s.fraction(s.factor(W/z)))
    def positive_even_poly(expr):
        pol=s.Poly(expr,t,z)
        return all(i%2==0 and j>=0 and c>0 for (i,j),c in pol.terms()) and pol.coeff_monomial(1)>0
    checks={
        'nonzero_transform':s.factor(T.det()+z*D)==0,
        'positive_D':positive_even_poly(s.fraction(D)[0].expand()) and positive_even_poly(s.fraction(D)[1].expand()),
        'second_order_reduction':B[0,0]==0 and B[0,1]==1,
        'integrating_factor':s.simplify(dt(M)/M+B[1,1])==0,
        'positive_frequency_all_finite_t_nonzero_k':positive_even_poly(num) and positive_even_poly(den),
        'bounce_frequency':s.factor(W.subs(t,0)-z*(9*z+1)/(3*(z+1)))==0,
        'trace_original':s.simplify(s.trace(A)+H)==0,
        'energy_balance':s.simplify(dt(M)*W+M*dt(W)-dt(M*W))==0,
    }
    checks={k:bool(v) for k,v in checks.items()}; assert all(checks.values()),checks
    af=s.lambdify((t,z),A,'numpy'); tf=s.lambdify((t,z),T,'numpy'); mf=s.lambdify((t,z),M,'numpy'); wf=s.lambdify((t,z),W,'numpy')
    rows=[]
    for end in (10.,50.,100.):
        ts=np.linspace(-end,end,2001)
        for k in (.01,.1,1.,10.):
            def zz(t):return k*k/(1+t*t)**(1/3)
            def mat(t):return af(t,zz(t))
            def Emap(t):
                z=zz(t); m=mf(t,z); w=wf(t,z)
                return np.diag([np.sqrt(m*w),np.sqrt(m)])@tf(t,z)
            # Start in unit energy coordinates, avoiding initial-state conditioning.
            ini=np.linalg.inv(Emap(-end))
            sols=[solve_ivp(lambda t,y:(mat(t)@y.reshape(2,2)).ravel(),(-end,end),ini.ravel(),t_eval=ts,rtol=tol,atol=tol/100,method='DOP853') for tol in (1e-8,1e-10)]
            assert all(x.success for x in sols)
            out=[]
            for sol in sols:
                u=sol.y.T.reshape(-1,2,2); maps=np.array([Emap(t)@x for t,x in zip(ts,u)])
                gain=np.linalg.svd(maps,compute_uv=False)[:,0]**2
                out.append(gain)
            g=out[1]; rows.append(dict(T=end,k=k,samples=len(ts),max_energy_ratio=float(g.max()),at_bounce=float(g[len(ts)//2]),at_end=float(g[-1]),max_relative_gain_difference=float(np.max(abs(out[0]-g))/max(1.,g.max()))))
    return dict(checks=checks,expressions=dict(D=str(D),M=str(M),omega_squared=str(W)),rows=rows,physical_validation=False,nhc_status='UNKNOWN',scope='Gauge-invariant comoving curvature ODE derived from HYP16 isotropic nonzero scalar Fourier sector. Positive integrating-factor action only; not independent derivation from full covariant action, no ghost/causality or nonlinear stability certification. Energy ratios depend on chosen time-dependent positive norm.')
if __name__=='__main__':print(json.dumps(run(),indent=2))
