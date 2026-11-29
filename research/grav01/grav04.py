"""GRAV04: inverse scalar-tensor reconstruction and conformal-frame obstruction.
Exact symbolic checks; no physical or NHC certification.
"""
import json
import sympy as s

def run():
    r,m,a=s.symbols('r m a',positive=True)
    t,th,ph=s.symbols('t theta phi',real=True)
    x=(t,r,th,ph); n=range(4)
    S=1+a/r**3; f=1-m/r; F=1/S
    g=s.diag(-S*f,S/f,S*r*r,S*r*r*s.sin(th)**2)
    gi=g.inv().applyfunc(s.factor)
    C={(i,j,k):s.factor(sum(gi[i,l]*(s.diff(g[l,j],x[k])+s.diff(g[l,k],x[j])-s.diff(g[j,k],x[l]))/2 for l in n)) for i in n for j in n for k in n}
    Ric=s.Matrix(4,4,lambda i,j:s.factor(sum(s.diff(C[k,i,j],x[k])-s.diff(C[k,i,k],x[j])+sum(C[k,k,l]*C[l,i,j]-C[k,j,l]*C[l,i,k] for l in n) for k in n)))
    R=s.factor(s.trace(gi*Ric)); G=Ric-g*R/2
    grad=s.Matrix([s.diff(F,z) for z in x]); norm=s.factor((grad.T*gi*grad)[0]); Hess=s.Matrix(4,4,lambda i,j:s.factor(s.diff(F,x[i],x[j])-sum(C[k,i,j]*grad[k] for k in n)))
    box=s.factor(s.trace(gi*Hess))
    E=(F*G+g*box-Hess+3/(2*F)*(grad*grad.T-g*norm/2)).applyfunc(s.factor)
    scalar=s.factor(R-3*box/F+3*norm/(2*F**2))
    k=s.Matrix([1/(S*f),1/S,0,0]); N=s.factor((k.T*Ric*k)[0]); res=s.factor((k.T*(F*Ric-Hess)*k)[0]); Z=s.factor(res/(k.dot(grad))**2)
    kinetic=s.factor(Z/F+3/(2*F**2))
    ratio=s.factor((gi[0,0]*Ric[0,0]-gi[2,2]*Ric[2,2])/(-gi[0,0]*C[1,0,0]+gi[2,2]*C[1,2,2]))
    q=r*s.sqrt(S); qdd=s.factor((s.diff(q,r,2)/S**2-s.diff(S,r)*s.diff(q,r)/S**3)/q)
    W=12*m*m/(r**6*S**2)
    checks={
      'mixed_equation_forces_F':s.simplify(ratio-s.diff(F,r)/F)==0,
      'reconstructed_Z':s.simplify(Z+3/(2*F))==0,
      'all_metric_equations':E==s.zeros(4),
      'scalar_equation':scalar==0,
      'Einstein_frame_kinetic_zero':kinetic==0,
      'Einstein_metric_is_Schwarzschild':(F*g-s.diag(-f,1/f,r*r,r*r*s.sin(th)**2)).applyfunc(s.factor)==s.zeros(4),
      'bounded_Jordan_Weyl':s.limit(W,r,0)==12*m*m/a**2,
      'invariant_Weyl_still_diverges':s.simplify(W/F**2-12*m*m/r**6)==0,
      'null_focusing_identity':s.simplify(N+2*qdd)==0,
      'negative_null_at_areal_minimum':s.simplify(N.subs(a,2*r**3)+s.Rational(2,9)/r**2)==0,
    }
    checks={k:bool(v) for k,v in checks.items()}
    if not all(checks.values()):raise AssertionError(checks)
    return {'checks':checks,'values':{'F':str(F),'Z':str(Z),'Einstein_kinetic':str(kinetic),'metric_residual':str(E),'scalar_residual':str(scalar),'Weyl_invariant':str(s.factor(W/F**2)),'null_Ricci_at_areal_minimum':str(s.factor(N.subs(a,2*r**3)))},'nhc_status':'UNKNOWN','physical_validation':False,'scope':'Static vacuum two-derivative scalar-tensor gravity with radial scalar, F>0 and F->1; prescribed conformal Schwarzschild. Exact Weyl compensator solution is gauge-equivalent to GR for r>0; does not demonstrate physical regularization.'}

if __name__=='__main__': print(json.dumps(run(),indent=2))
