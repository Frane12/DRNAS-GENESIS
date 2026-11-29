"""GRAV-01: scoped symbolic checks, not a physical or NHC certificate."""
import json
import sympy as s

def run():
    r,L,m,ell=s.symbols('r L m ell', positive=True)
    S=1+L**3/r**3; f=1-m/r; w=s.log(S)/2
    A=S*f; B=S/f; q=r*s.sqrt(S)
    u=s.diff(A,r)/A; v=s.diff(B,r)/B; z=s.diff(q,r)/q
    X=s.factor((s.diff(u,r)/2+u*u/4-u*v/4)/B)
    Y=s.factor(u*z/(2*B)); Z=s.factor((s.diff(z,r)+z*z-v*z/2)/B)
    W=s.factor(1/q**2-z*z/B)
    K=s.factor(4*(X**2+2*Y**2+2*Z**2+W**2))
    Klim=s.limit(K,r,0,dir='+')
    R=s.factor(-6/S*(s.diff(r*r*f*s.diff(w,r),r)/r**2+f*s.diff(w,r)**2))
    N=s.factor(2/S**2*(s.diff(w,r)**2-s.diff(w,r,2)))
    expected=3*L**3*r**4*(L**3-8*r**3)/(2*(r**3+L**3)**4)
    def box(h): return s.factor(s.diff(S*r*r*f*s.diff(h,r),r)/(S**2*r*r))
    Rlead=s.limit(r**5*R,r,s.oo)
    boxlead=s.limit(r**7*box(R),r,s.oo)
    checks={
      'K_limit':s.simplify(Klim-291*m*m/(4*L**6))==0,
      'seed_response':s.simplify((ell**2*s.sqrt(12*m*m/r**6))-(s.sqrt(12)*ell**2*m/r**3))==0,
      'mass_independent_limit':s.simplify(Klim.subs(L**6,12*ell**4*m**2)-97/(16*ell**4))==0,
      'null_contraction':s.simplify(N-expected)==0,
      'negative_null_at_L':s.simplify(N.subs(r,L)+s.Rational(21,32)/L**2)==0,
      'ricci_r5':s.simplify(Rlead+18*L**3)==0,
      'box_ricci_r7':s.simplify(boxlead+360*L**3)==0,
    }
    if not all(checks.values()): raise AssertionError(checks)
    return {'execution_kind':'independent_symbolic_research','physical_validation':False,'nhc_status':'UNKNOWN','checks':checks,'values':{'K_limit':str(Klim),'R_r5_limit':str(Rlead),'box_R_r7_limit':str(boxlead),'Rkk_at_L_E1':str(s.simplify(N.subs(r,L)))},'scope':'Fixed conformal Schwarzschild metric; vacuum analytic metric f(R) with f(0)=0 and f\' (0)=1 cannot satisfy trace at large r; seed relation is not a dynamical action.'}
if __name__=='__main__': print(json.dumps(run(),indent=2))
