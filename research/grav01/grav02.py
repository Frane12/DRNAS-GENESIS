"""GRAV-02: vacuum metric f(R) obstruction for a prescribed conformal metric."""
import json
import sympy as s


def run():
    r,m,a=s.symbols('r m a', positive=True)
    t,th,ph=s.symbols('t theta phi', real=True)
    x=(t,r,th,ph); n=range(4)
    S=1+a/r**3; f=1-m/r; w=s.log(S)/2
    g=s.diag(-S*f,S/f,S*r*r,S*r*r*s.sin(th)**2)
    gi=g.inv().applyfunc(s.factor)
    G={(i,j,k):s.factor(sum(gi[i,l]*(s.diff(g[l,j],x[k])+s.diff(g[l,k],x[j])-s.diff(g[j,k],x[l]))/2 for l in n)) for i in n for j in n for k in n}
    Ric=s.Matrix(4,4,lambda i,j:s.factor(sum(s.diff(G[k,i,j],x[k])-s.diff(G[k,i,k],x[j])+sum(G[k,k,l]*G[l,i,j]-G[k,j,l]*G[l,i,k] for l in n) for k in n)))
    Rt=s.factor(gi[0,0]*Ric[0,0]); Rr=s.factor(gi[1,1]*Ric[1,1]); Rth=s.factor(gi[2,2]*Ric[2,2]); R=s.factor(s.trace(gi*Ric))
    F=s.Function('F')(r)
    def h(i,H): return s.factor(gi[i,i]*(s.diff(H,x[i],2)-G[1,i,i]*s.diff(H,r)))
    C=s.factor(-gi[0,0]*G[1,0,0]+gi[2,2]*G[1,2,2]); ratio=s.factor((Rt-Rth)/C)
    F0=1/S
    # Radial null tangent in the exterior, affine energy E=1.
    k=s.Matrix([1/(S*f),1/S,0,0]); Rkk=s.factor((k.T*Ric*k)[0]); Hess=s.factor(s.diff(F0,r,2)/S**2-s.diff(S,r)*s.diff(F0,r)/S**3)
    residual=s.factor(F0*Rkk-Hess); expected=s.factor(-6*F0*s.diff(w,r)**2/S**2)
    # Necessary trace balance for f(R)=R+gamma*(-R)**(8/5), R<0.
    gamma=s.Rational(5,8)*a/(18*a)**s.Rational(3,5)
    cF=s.factor(-s.Rational(8,5)*gamma*(18*a)**s.Rational(3,5))
    checks={
        'metric_null_tangent':s.simplify((k.T*g*k)[0])==0,
        'mixed_difference_ratio':s.simplify(ratio+s.diff(S,r)/S)==0,
        'normalized_F_solution':s.simplify(s.diff(F0,r)-ratio*F0)==0,
        'null_Ricci':s.simplify(Rkk-2*(s.diff(w,r)**2-s.diff(w,r,2))/S**2)==0,
        'nonzero_null_residual':s.simplify(residual-expected)==0 and residual.subs({a:1,r:2})<0,
        'trace_candidate_leading_F':s.simplify(cF+a)==0,
        'trace_candidate_leading_balance':s.simplify(18*a+18*cF)==0,
    }
    checks={key:bool(value) for key,value in checks.items()}
    if not all(checks.values()): raise AssertionError(checks)
    return {'checks':checks,'execution_kind':'independent_symbolic_research','nhc_status':'UNKNOWN','physical_validation':False,'values':{'R':str(R),'F_log_derivative':str(ratio),'F_normalized':str(F0),'radial_null_residual_E1':str(residual),'gamma_trace_candidate':str(gamma)},'scope':'Static exterior r>m, a=L^3>0, vacuum metric f(R), F=f_prime(R) sufficiently smooth and F tends to 1 at infinity. The t-theta difference forces F=1/S on open intervals away from the photon sphere; radial null projection contradicts vacuum. Excludes analytic and nonanalytic candidates under these assumptions. No general modified gravity exclusion.'}

if __name__=='__main__': print(json.dumps(run(),indent=2))
