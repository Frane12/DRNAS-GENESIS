"""Trusted verifier adapter. Only predeclared claims and proof fields are published."""
import sys,json
from pathlib import Path
from nhc import strict_json,digest,MAX_BYTES
from nhc_schema import project
from autonomous_modules import ENGINE_SCRIPTS

def _check(e,t,c):
 if not __debug__:return {'accepted':False}
 if not isinstance(t,dict) or not isinstance(c,dict):return {'accepted':False}
 method=e
 if e=='transform_portfolio':
  method=c.get('method');c=c.get('proof')
  if method not in ('transform','discovery') or not isinstance(c,dict):return {'accepted':False}
 if c.get('task_sha256')!=digest(t):return {'accepted':False}
 if method in ENGINE_SCRIPTS:
  from autonomous_modules.audit import check as check_module
  return check_module(method,t,c)
 if method=='core_native':
  from audit_core_native import verify
  claim=c.get('status')
  if claim not in ('SAT','UNSAT','PROVED','THEOREM_APPLIED','COUNTEREXAMPLE'):return {'accepted':False}
  scope='CORE original input only: checked CNF model/refutation or exact operator certificate. THEOREM_APPLIED checks arithmetic premises of an existing analytic theorem, not its formal proof. No continuum or empirical claim.'
  if t.get('mode')=='rup-hall':
   scope='UNSAT of the exact original CNF via an independently checked RUP mutex prefix and a disjoint-demand Hall capacity contradiction.'
 elif method=='structure':
  from audit_structure import verify
  claim=c.get('status')
  if claim not in ('AFFINE_INCONSISTENT','AFFINE_EQUALITY_DERIVED','AFFINE_FEASIBLE_MODEL'):return {'accepted':False}
  scope='Exact rational affine premises: contradiction, equality consequence, or feasible point as specified. Equality consequence is conditional on the premises; not a conservation theorem for a PDE. No unit, model, continuum or empirical validation.'
 elif method=='navier_stokes':
  sys.path.insert(0,str(Path(__file__).resolve().parents[3]))
  from integration.ns_fourier import CERTIFICATE_CLAIM, PLANAR_CLAIM
  from integration.ns_reconstruction import verify
  claim=c.get('status')
  scope={
   PLANAR_CLAIM: 'For the supplied finite, divergence-free, mean-zero data on the periodic torus: verified coordinate invariance, allowing the classical 2D flow and passive-component reduction with positive viscosity.',
   CERTIFICATE_CLAIM: 'For the supplied rational finite-mode datum on the unforced, incompressible 2π-periodic torus: exact arithmetic verifies a sufficient Fourier bootstrap and continuation bound for this datum.',
  }.get(claim)
  if scope is None:return {'accepted':False}
 elif method=='transform':
  from audit_transform import verify
  claim=c.get('claim');scope='Planar rational polynomial ODE; origin-preserving polynomial conjugacy; no time rescaling.'
  if claim not in ('GLOBAL_ASYMPTOTIC','UNSTABLE_ORIGIN','EQUIVALENCE_ONLY'):return {'accepted':False}
 elif method=='discovery':
  from audit_discovery import verify
  if c.get('kind')=='invariant':
   claim='POLYNOMIAL_FIRST_INTEGRAL'
  elif c.get('kind')=='lyapunov' and c.get('claim') in ('global_stable','global_asymptotic'):
   claim=c['claim'].upper()
  else:return {'accepted':False}
  scope='Exact rational polynomial ODE in the supplied dimension; invariant or Lyapunov claim only.'
 elif method=='reasoning':
  from audit_reasoning import verify
  claim=c.get('status');kind=t.get('kind')
  allowed={'linear':('CERTIFIED_STABLE','CERTIFIED_NOT_STRICTLY_STABLE'),'nonnegative':('CERTIFIED_COUNTEREXAMPLE','CERTIFIED_NONNEGATIVE'),'algebra':('CERTIFIED_INCONSISTENT',),'nonlinear':('CERTIFIED_LOCAL_ASYMPTOTIC',)}
  if claim not in allowed.get(kind,()):return {'accepted':False}
  scope={'linear':'Strict linear stability criterion for supplied system; failure of strict stability need not mean instability.','nonnegative':'Polynomial on the specified rational box only.','algebra':'Inconsistency of supplied polynomial equations.','nonlinear':'Local asymptotic stability of origin; not global stability.'}[kind]
 elif method=='universal':
  from audit_universal import verify
  claim=c.get('status')
  if claim not in ('CERTIFIED_STABLE','CERTIFIED_NOT_STRICTLY_STABLE'):return {'accepted':False}
  scope='Strict linear stability of supplied continuous/discrete/lifted system only.'
 elif method=='ym_dimension':
  from audit_ym_dimension import verify
  claim=c.get('status');scope='Exact SI exponent arithmetic conditional on supplied dimension assignments; no physical law, magnitude, domain or empirical validation.'
  if claim not in ('DIMENSION_MATCH','DIMENSION_MISMATCH'):return {'accepted':False}
 elif method=='ym_hamiltonian':
  from audit_ym_hamiltonian import verify
  claim=c.get('status');scope='Exact conservation of the stated autonomous polynomial Hamiltonian by its derived canonical vector field; not numerical trajectory, physical device, or efficiency validation.'
  if claim!='HAMILTONIAN_CONSERVATION':return {'accepted':False}
 elif method=='ym_tidal':
  from audit_ym_tidal import verify
  claim=c.get('status');scope='Exact squared bound for YM139 normalized restricted objective on the nonnegative simplex; not a gravitational coupling or physical conversion efficiency proof.'
  if claim not in ('TIDAL_BOUND_VALID','TIDAL_BOUND_COUNTEREXAMPLE'):return {'accepted':False}
 elif method=='ym_su2':
  from audit_ym_su2 import verify
  claim=c.get('status');scope='Exact local SU(2) curvature for supplied rational first jets, Hermitian generators sigma/2 and D=partial-i*g*A; not continuum quantum theory or Yang-Mills mass gap.'
  if claim!='SU2_LOCAL_CURVATURE':return {'accepted':False}
 elif method=='ym_static_mixture':
  from audit_ym_static_mixture import verify
  claim=c.get('status');scope='Exact parameter arithmetic, normalization and positivity prerequisites for the stated YM128 static Poisson mixture. Formal moments are physical mixture moments only when prerequisites hold; not relativistic causality, unitarity or empirical validation.'
  if claim not in ('STATIC_MIXTURE_PARAMETERS_VALID','STATIC_MIXTURE_PARAMETERS_INVALID'):return {'accepted':False}
 elif method=='rg2':
  from audit_rg2 import verify
  claim=c.get('status')
  if claim not in ('RG2_COEFFICIENTS_CERTIFIED','RG2_SIGN_REFUTED','RG2_HYPERCHARGE_FIXED_POINT_EXCLUDED'):return {'accepted':False}
  scope='Exact two-loop gauge coefficients and affine reduced beta bounds for fixed chiral Weyl content, one Higgs doublet, identical copies and specified diagonal Yukawa pairs in x=g^2/(16*pi^2), z=y^2/(16*pi^2). Box bounds only; exclusion of nonzero hypercharge fixed point conditional on truncation and box. No full RG trajectory proof, thresholds, all-order UV completion or physical vacuum stability.'
 elif method=='rg':
  from audit_rg import verify
  claim=c.get('status')
  if claim not in ('RG_ONE_LOOP_CERTIFIED','RG_REQUIREMENT_REFUTED'):return {'accepted':False}
  scope='Exact rational one-loop gauge beta coefficients and formal fixed-content running in U(1)_Y, SU(2), SU(3) order, Y_H=1/2, one complex Higgs doublet, identical Weyl copies, tau=ln(mu/mu0)/(2*pi). AF refers only to negative leading coefficient. Window bound is stipulated inverse-alpha floor, not an accuracy certificate. Formal pole/extrapolation is not physical proof. No threshold matching, two-loop, Yukawa or scalar running, vacuum stability, UV completion or empirical validation.'
 elif method=='mass':
  from audit_mass import verify
  claim=c.get('status')
  if claim not in ('MASS_STRUCTURE_CERTIFIED','MASS_SPECTRUM_CERTIFIED','FULL_MASS_OBSTRUCTED'):return {'accepted':False}
  scope='Exact tree-level Yukawa mass matrices in the specified chiral Weyl spectrum, one colorless Higgs doublet with nonzero charge and m2<0, lambda>0; canonical kinetic terms and independent allowed real coefficients. Generic rank is maximal possible, not measured mass. Nonzero Gram polynomial roots times vev_squared are squared Dirac masses, with color multiplicities; zero Weyl components are counted separately. Obstruction is conditional on this field content and renormalizable Yukawa sector. No radiative masses, physical stability beyond specified scalar minimum, empirical exclusion or full theory validation.'
 elif method=='spectrum':
  from audit_spectrum import verify
  claim=c.get('status')
  if claim not in ('FINITE_SPECTRUM_SET_CERTIFIED','SPECTRUM_CERTIFIED','SPECTRUM_REFUTED'):return {'accepted':False}
  scope='Exact finite multiset enumeration or assignment/refutation for left Weyl SU(3) fundamental/dual/singlet and SU(2) doublet/singlet, supplied integer charge grid and filters. Includes local triangle anomaly coefficients, SU(2) Witten parity and internal cubic Higgs contractions. Bare mass filter only as specified. No claim beyond this grid, no full dynamics, all-orders consistency, empirical existence or global group quotient.'
 elif method=='anomaly':
  from audit_anomaly import verify
  claim=c.get('status')
  if claim not in ('CHARGE_FAMILY_CERTIFIED','CHARGE_ASSIGNMENT_CERTIFIED','CHARGE_ASSIGNMENT_REFUTED'):return {'accepted':False}
  scope='Exact rational linear kernel and residual cubic (with verified full linear factorization when provided), or exact charge assignment/refutation, for fixed one-generation left Weyl SU(3)xSU(2)xU(1) spectrum with optional singlet neutrino and stipulated couplings. Family basis alone is not the anomaly-free solution if residual cubic is nonzero. No derivation of representations, normalization, global gauge group, quantum consistency beyond specified anomalies, or measured charges.'
 elif method=='product_gauge':
  from audit_product import verify
  claim=c.get('status')
  if claim not in ('GAUGE_SECTOR_BASIS','GAUGE_POLYNOMIAL_INVARIANT','GAUGE_POLYNOMIAL_REFUTED','HIGGS_POTENTIAL_MINIMUM'):return {'accepted':False}
  scope='Exact finite polynomial sector of commuting independent fundamental/dual representation components of SU(3)xSU(2)xU(1), or algebraic minimum of stipulated single-doublet potential. Infinitesimal internal group only; no Lorentz/Grassmann, derivative operators, anomalies, full SM, quantum or empirical claim.'
 elif method=='nonabelian':
  from audit_nonabelian import verify
  claim=c.get('status')
  if claim not in ('YM_PAIR_CERTIFIED','YM_PAIR_REFUTED','YM_FAMILY_CERTIFIED'):return {'accepted':False}
  scope='Exact local infinitesimal SU(2)/SU(3) adjoint covariance of a first-jet curvature ansatz and strict invariance of a quadratic trace action density per coordinate pair (or exact refutation). The fixed signed sum extends to 2 or 4 spacetime dimensions. Fixed-coupling synthesis includes exact coefficient ranks; family mode certifies a polynomial identity for arbitrary real coupling, not a uniqueness claim. No uniqueness outside the ansatz, global topology, dynamics, quantization, mass gap or empirical validation.'
 elif method=='gauge':
  from audit_gauge import verify
  claim=c.get('status')
  if claim not in ('VARIATIONAL_SYMMETRY_CERTIFIED','VARIATIONAL_SYMMETRY_REFUTED'):return {'accepted':False}
  scope='Exact strict first-jet polynomial variational symmetry (or explicit refutation), with local Noether current identity for two real scalars or off-shell Noether II identity for local Abelian U(1) in 1+1 dimensions. Synthesis conditional on supplied basis/anchors. No global charge, uniqueness, dynamics/stability or empirical validation.'
 elif method=='noether':
  from audit_noether import verify
  claim=c.get('status')
  if claim not in ('NOETHER_IDENTITY_CERTIFIED','NOETHER_IDENTITY_REFUTED'):return {'accepted':False}
  scope='Exact off-shell local divergence identity D_t Jt + D_x Jx + Q Euler(L)=0, or refutation of the specified identity, for the supplied rational scalar first-jet Lagrangian in 1+1 dimensions. No global charge without boundary conditions, PDE existence, physical stability or empirical validation.'
 elif method=='invariant':
  from audit_invariant import verify
  claim=c.get('status')
  if claim not in ('INVARIANT_CERTIFIED','INVARIANT_REFUTED'):return {'accepted':False}
  if t.get('kind')=='ode':scope='Exact polynomial first integral, or refutation by nonzero Lie derivative, for the supplied autonomous rational ODE only. No stability, empirical or global-existence claim.'
  elif t.get('kind')=='operator':scope='Exact commutator of a real symmetric observable with supplied rational real symmetric Hamiltonian or real skew generator. No full quantum, spectral or empirical validation.'
  else:return {'accepted':False}
 elif method=='observer':
  from observer_engine import audit as verify
  if c.get('status')!='DERIVED':return {'accepted':False}
  claim='LOCAL_TENSOR_DIAGNOSTIC';scope='Exact tensor contractions at supplied point and orthonormal frame; not global geometry or physical singularity proof.'
 else:return {'accepted':False}
 # Proof metadata is not a trusted conclusion. No extra narrative may enter.
 p=project(method,t,c)
 if verify(t,p) is not True:return {'accepted':False}
 return {'accepted':True,'claim':claim,'scope':scope,'verifier':method,'proof':p}

def check(e,t,c):
 try:return _check(e,t,c)
 except (ValueError,TypeError,KeyError,IndexError,OverflowError,ArithmeticError,RecursionError):return {'accepted':False}

if __name__=='__main__':
 try:
  b=sys.stdin.buffer.read(MAX_BYTES+1)
  if len(b)>MAX_BYTES:raise ValueError('oversize')
  x=strict_json(b);v=check(x['engine'],x['task'],x['certificate']);print(json.dumps(v,allow_nan=False))
 except Exception:print('{"accepted":false}')
