"""HYP15: inverse two-cuscuton reconstruction and fixed-metric constraint test.
Research only. No coupled perturbation, NHC, or physical certificate.
"""
import json
import sympy as s
import numpy as np


def run():
    t,phi,chi,z=s.symbols('t phi chi z',real=True)
    k=s.symbols('k',real=True)
    a=(1+t*t)**s.Rational(1,6)
    H=t/(3*(1+t*t)); rho=1/(3*(1+t*t)); V0=-rho*rho*3
    q=s.Rational(2,3)*(s.atan(t)+t/(1+t*t))
    y=phi-chi-q.subs(t,chi)
    V=V0.subs(t,chi)+3*H.subs(t,chi)*y+k*y*y/2
    bg={phi:t+q,chi:t}; j=s.diff(q,t); d=1+j; h=3*s.diff(H,t)
    on=lambda f:s.simplify(f.subs(bg,simultaneous=True))
    grad=s.Matrix([s.diff(V,phi),s.diff(V,chi)])
    M=s.hessian(V,(phi,chi)).applyfunc(on)
    C=s.factor((M+s.diag(-1/d,1)*z).det())
    C0=s.factor(C.subs({k:1,t:0}))
    # Algebraic compatibility slope at y=0; k=1 is the concrete candidate.
    compat=s.factor(on(s.diff(s.diff(V,phi)+s.diff(V,chi),phi)))
    checks={
        'friedmann':s.simplify(3*H*H-rho-on(V))==0,
        'raychaudhuri':s.simplify(s.diff(H,t)+rho-j/2)==0,
        'matter_conservation':s.simplify(s.diff(rho,t)+6*H*rho)==0,
        'negative_regulator_constraint':on(grad[0]-0)==3*H or s.simplify(on(grad[0])-3*H)==0,
        'positive_regulator_constraint':s.simplify(on(grad[1])+3*H)==0,
        'timelike_velocities':s.factor(j)==4/(3*(t*t+1)**2),
        'GR_background_limit':s.limit(3*H*H/rho,t,s.oo)==1,
        'smooth_hessian_on_path':M.subs(k,1).applyfunc(lambda x:s.limit(x,t,s.oo))==s.Matrix([[1,-1],[-1,1]]),
        'compatibility_slope':s.simplify(compat-(h-k*j))==0,
        'fixed_metric_bounce_matrix':M.subs({k:1,t:0})==s.Matrix([[1,-s.Rational(4,3)],[-s.Rational(4,3),s.Rational(19,9)]]),
        'fixed_metric_mode_polynomial':s.expand(C0+(z-1)*(9*z+7)/21)==0,
        'general_bounce_zero_mode_det':s.simplify(M.det().subs(t,0)-(4*k/3-1))==0,
        'general_high_k_coefficient':s.simplify(s.Poly(C,z).coeff_monomial(z*z)+1/d)==0,
        'universal_fixed_metric_null_mode':( (M+s.diag(-1/d,1)*h)*s.Matrix([d,1])).applyfunc(s.simplify)==s.zeros(2,1),
        'universal_root_factor':s.simplify(C.subs(z,h))==0,
    }
    checks={key:bool(v) for key,v in checks.items()};assert all(checks.values()),checks
    # numerical independent determinant and Hessian evaluations on the exact background
    fun=s.lambdify((t,k),M,'numpy'); ts=np.linspace(-100,100,2001)
    rows=[]
    for kk in [.5,.75,1.,2.,5.]:
        mat=fun(0,kk); poly=[-3/7, mat[0,0]-3*mat[1,1]/7, np.linalg.det(mat)]
        roots=np.roots(poly); pos=[float(x.real) for x in roots if abs(x.imag)<1e-10 and x.real>1e-10]
        rows.append(dict(kappa=kk,positive_kphys_squared_roots=pos,homogeneous_compatibility_zero_t=float(np.sqrt(1-4*kk/3)) if kk<=.75 else None,bounce_hessian_det=float(np.linalg.det(mat))))
    max_hess=max(float(np.linalg.norm(fun(tt,1),2)) for tt in ts)
    return dict(checks=checks,expressions=dict(q=str(q),V=str(V),hessian=str(M),compatibility=str(compat),fixed_metric_bounce_determinant=str(C0)),sweep=rows,sampled_max_hessian_norm=max_hess,samples=len(ts),physical_validation=False,nhc_status='UNKNOWN',scope='Homogeneous two opposite-sign cuscutons, stiff matter, normalized units. Fixed metric constraint symbol only; full coupled metric and matter perturbations not derived. No causality or stability certification.')

if __name__=='__main__':print(json.dumps(run(),indent=2))
