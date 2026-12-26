"""Exact conditional DSS dynamics; never reconstruct an absent profile."""
import json
from pathlib import Path
import sys
import sympy as sp

ROOT=Path(__file__).resolve().parents[2]
ENGINE=ROOT/'research/navier_stokes/teorija_polja/ns_research/engine'
sys.path.insert(0,str(ENGINE))
import theory
from exact import coefficients, evaluate, independent
from fractions import Fraction as Q

checks={}
def verify(name,left,right=0):
    d=left-right
    entries=list(d) if isinstance(d,sp.MatrixBase) else [d]
    if not all(sp.simplify(sp.expand(x))==0 for x in entries):
        raise ArithmeticError(name)
    checks[name]="EXACT"

y=sp.symbols('y1:4')
nu=sp.symbols('nu',positive=True)
def grad(x):return sp.Matrix([sp.diff(x,z) for z in y])
def lap(a):
    if isinstance(a,sp.MatrixBase):return a.applyfunc(lap)
    return sum(sp.diff(a,z,2) for z in y)
def div(a):return sum(sp.diff(a[i],z) for i,z in enumerate(y))
def curl(a):
    return sp.Matrix([sp.diff(a[(i+2)%3],y[(i+1)%3])-sp.diff(a[(i+1)%3],y[(i+2)%3]) for i in range(3)])
def dy(a,v):return sum((a.diff(z)*v[i] for i,z in enumerate(y)),sp.zeros(*a.shape)) if isinstance(a,sp.MatrixBase) else grad(a).dot(v)
def sym(a):return (a+a.T)/2
def quad(w,S):return w.dot(S*w)

# Fully symbolic similarity chain rule. delta=T-t, dt/ds=delta.
delta=sp.symbols('delta',positive=True)
q=sp.symbols('weight')
A,Ss,Adv=sp.symbols('A A_s y_dot_grad_A')
verify("similarity_time_and_space_scaling",
       -sp.diff(delta**(-q),delta)*A+delta**(-q)*(Ss+Adv/2)/delta,
       delta**(-q-1)*(q*A+Ss+Adv/2))

# Exact differential-polynomial test on a generic local velocity jet created as a curl.
# pi is deliberately left free: curl and strain identities precede imposing
# the pressure trace. This is a local algebra test, not a purported solution/profile.
c=sp.symbols('c0:7')
x1,x2,x3=y
U=curl(sp.Matrix([c[0]*x1*x2*x3+c[1]*x2**3,c[2]*x3*x1**2+c[3]*x3**3,c[4]*x1*x2**2+c[5]*x1**3+c[6]*x1*x3**2]))
pi=sp.Function('pi')(*y)
G=U.jacobian(y); S=sym(G); O=(G-G.T)/2
W=curl(U); w2=W.dot(W); b=quad(W,S); z=w2/2; A4=w2**2; v=U+sp.Matrix(y)/2
Ut=nu*lap(U)-dy(U,v)-U/2-grad(pi)
Wmat=sp.simplify(curl(Ut)+dy(W,v))
Smat=sym(Ut.jacobian(y))+dy(S,v)
Hp=sp.hessian(pi,y)
verify("velocity_jet_solenoidal",div(U))
verify("similarity_drift_divergence",div(v),sp.Rational(3,2))
verify("vorticity_material_equation",Wmat,S*W-W+nu*lap(W))
verify("strain_material_equation",Smat,-S-S*S-O*O-Hp+nu*lap(S))
verify("antisymmetric_part_annihilates_vorticity",O*W,sp.zeros(3,1))
# Retain a separate local viscous source after extracting nu*Delta b into flux.
vk=-2*nu*sum(quad(W.diff(j),S)+2*W.diff(j).dot(S.diff(j)*W) for j in y)
bmat=2*Wmat.dot(S*W)+quad(W,Smat)
verify("stretching_conservative_density",
       bmat+b*div(v)-nu*lap(b),
       -sp.Rational(3,2)*b+(S*W).dot(S*W)-quad(W,Hp)+vk)
gradW2=sum(W.diff(j).dot(W.diff(j)) for j in y)
verify("enstrophy_conservative_density",
       W.dot(Wmat)+z*div(v)-nu*lap(z),-z/2+b-nu*gradW2)
e=U.dot(U)/2
verify("kinetic_energy_conservative_density",
       U.dot(Ut+dy(U,v))+e*div(v)+div(pi*U)-nu*lap(e),
       e/2-nu*sum(G[i,j]**2 for i in range(3) for j in range(3)))
differential=sum(W.diff(j).dot(Wmat.diff(j)-dy(W,v.diff(j))) for j in y)
diss2=sum(W.diff(j).diff(k).dot(W.diff(j).diff(k)) for j in y for k in y)
production_gradient=2*sum(W.diff(j).dot((S*W).diff(j)-dy(W,U.diff(j))) for j in y)
verify("palinstrophy_conservative_density",
       2*differential+gradW2*div(v)-nu*lap(gradW2),
       -sp.Rational(3,2)*gradW2+production_gradient-2*nu*diss2)
v4=4*w2*gradW2+8*sum(W.dot(W.diff(j))**2 for j in y)
verify("quartic_concentration_density",
       4*w2*W.dot(Wmat)+A4*div(v)-nu*lap(A4),
       -sp.Rational(5,2)*A4+4*w2*b-nu*v4)
verify("quartic_directional_split",
       v4,4*w2*(gradW2-sum(W.dot(W.diff(j))**2 for j in y)/w2)
          +12*sum(W.dot(W.diff(j))**2 for j in y))
h=sp.trace(Hp)
H0=Hp-h*sp.eye(3)/3
trace_value=w2/2-sp.trace(S*S)
verify("pressure_trace_deviatoric_split",
       -quad(W,H0)-w2*h/3,
       -quad(W,Hp))
verify("pressure_trace_after_poisson",
       -w2*trace_value/3,w2*sp.trace(S*S)/3-w2*w2/6)

# Normalized direction identity on W != 0, checked via the quotient version.
# Choose one explicit generic nonzero vector, arbitrary symmetric strain and
# Hessian, and arbitrary viscous jets; never assign periodicity or existence to it.
sv=sp.symbols('s0:6');hv=sp.symbols('p0:6')
def mat(a):return sp.Matrix([[a[0],a[1],a[2]],[a[1],a[3],a[4]],[a[2],a[4],a[5]]])
S0=mat(sv);H=mat(hv); w=sp.Matrix([2,-1,2]);l=sp.Matrix(sp.symbols('l0:3'))
r2=w.dot(w); ksi=w/sp.sqrt(r2);Pi=sp.eye(3)-ksi*ksi.T;al=quad(ksi,S0)
ds=mat(sp.symbols('d0:6'))
M=S0*w-w+nu*l
S_m=-S0-S0**2-H+nu*ds # the Omega term vanishes in this contraction
quotient=(2*M.dot(S0*w)+quad(w,S_m))/r2-2*al*w.dot(M)/r2
verify("local_normalized_stretch",
       quotient,-al+(S0*ksi).dot(S0*ksi)-2*al**2-quad(ksi,H)
       +nu*(quad(ksi,ds)+2*(Pi*l).dot(S0*ksi)/sp.sqrt(r2)))

# Periodic/rotated recurrence cancels storage, not flux. Full-period signed
# integrated rows are eliminated over Q; no quadrature/profile input is used.
B,Z,D,Fz,Fb,Sb=sp.symbols('I_B I_Z I_nuP Phi_Z Phi_B I_source_B')
ez=B-D-Z/2-Fz
eb=Sb-sp.Rational(3,2)*B-Fb
verify("full_period_required_supply",eb+sp.Rational(3,2)*ez,
       Sb-Fb-sp.Rational(3,2)*Fz-sp.Rational(3,2)*D-sp.Rational(3,4)*Z)
s,L=sp.symbols('s L',positive=True)
for degree in (0,1,3):
    pot=(s*(L-s))**degree
    verify("period_storage_endpoint_"+str(degree),sp.integrate(sp.diff(pot,s),(s,0,L)))
R=sp.Matrix([[sp.Rational(3,5),-sp.Rational(4,5),0],[sp.Rational(4,5),sp.Rational(3,5),0],[0,0,1]])
n=sp.Matrix(sp.symbols('n0:3')); j=sp.Matrix(sp.symbols('j0:3'))
verify("rotated_ball_flux_invariance",(R*n).dot(R*j),n.dot(j))

# Existing CAPTURE/B-mechanism jet control + GENESIS elimination + NEMESIS/NHC.
# This control is not data for, or a proposed stand-in for, the DSS profile.
d=Q(1); c0=coefficients(d); nu0=c0['P']/c0['X']
jet=evaluate(c0,nu0)
if independent(d,nu0)!=(jet['Y'],jet['Ydot']):
    raise ArithmeticError("existing CAPTURE B-decomposition mismatch")
checks['existing_capture_B_jet_control']='EXACT'
prior=theory.eliminate()
if prior['result']!={'Ht':1,'G':-1,'S':4}:raise ArithmeticError('GENESIS')
checks['existing_genesis_signed_B_elimination']='EXACT'
x=sp.symbols('x')
# Normalize positive total of nu*I_P + I_Z, with x its dissipative fraction.
attack=theory.attack(sp.Poly(sp.Rational(3,2)*x+sp.Rational(3,4)*(1-x)-sp.Rational(3,4),x),0,1)
if attack['candidate']['status']!='CERTIFIED_NONNEGATIVE':raise ArithmeticError('NEMESIS/NHC')
checks['nemesis_NHC_normalized_supply_lower_bound']='EXACT'

print(json.dumps(dict(status='CONDITIONAL_IDENTITIES_VERIFIED',checks=checks,
    source_profile='NOT_AVAILABLE_IN_AUTHORS_REPOSITORY',numerical_profile_integrals=None,
    nominal_reported_period='approximately 0.36; no exact numerical period assumed',
    range_of_validity='smooth unforced recurrent similarity profile on a rotation-invariant ball',
    required_supply='I_source_B - Phi_B - (3/2)*Phi_Z = (3/2)*nu*I_gradW2 + (3/4)*I_Z',
    sufficient_exclusion='signed supply minus required dissipation <= 0 on a ball with I_Z>0',
    actual_violation='UNKNOWN_WITHOUT_PROFILE_OR_GENERAL_BOUND',
    universal_exclusion='OPEN',scope='No reconstruction, no Appendix B verification, no blow-up verdict')))
