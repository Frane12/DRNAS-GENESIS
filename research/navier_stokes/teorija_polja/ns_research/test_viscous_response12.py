from math import isclose
from viscous_response12 import integrate
def make(Q,Qfar=0.,g=0.):
    return [dict(R=R,t=float(i),Z=1.,Q=q,Qfar=Qfar,g_projected=g,g_full_frozen=g,
                 core_quadrature_residual=0.) for i,q in enumerate(Q) for R in (.25,.5)]
a=integrate(make([-1.,1.]))['0.5']
assert len(a['episodes'])==1 and a['episodes'][0]['t0']==.5
assert a['episodes'][0]['right_censored'] and not a['episodes'][0]['left_censored']
assert isclose(a['Jnear'],1/6,abs_tol=1e-14)
s=integrate(make([1.,1.],Qfar=-1.))['0.25']
assert s['Jnear']==1 and s['cross_far']==-1 and s['projected_identity_residual']==0
print("signed cross term, crossing onset, exact interpolant integral, censoring: PASS")
# Symmetric closed wave Q=0,1,0 on [0,2], Z=1, Q_far=0: J=2/3.
s=integrate(make([0.,1.,0.],g=2/3))['0.5']
assert len(s['episodes'])==1 and not s['episodes'][0]['left_censored'] and not s['episodes'][0]['right_censored']
assert isclose(s['signed_projected'],2*s['Jnear'],abs_tol=1e-14)
# Unit Fourier shear, viscosity alone; compare exact global D response.
import numpy as np
from viscous_response12 import measure
v=np.zeros((3,8,8,8),complex);v[1,1,0,0]=v[1,-1,0,0]=.5
x=measure(v,.125,1,.2)[0]
assert isclose(x['D'],.0625,abs_tol=1e-14) and isclose(x['Dprime_viscous_total'],-.015625,abs_tol=1e-14)
assert x['omega_unresolved_fraction']>0
assert all(abs(x[k])<1e-12 for k in ('Dprime_nonlinear_full_total','Dprime_nonlinear_projected_total'))
print('closed wave identity and zero-safe shear gradient response: PASS')
assert all(abs(x[k])<1e-12 for k in ('Bnear_prime_full_pressure','Bnear_prime_full_viscous',
          'Bnear_prime_full_deformation','Bnear_prime_full_filter_commutator','Bnear_prime_full_split_defect'))
assert isclose(x['Dprime_viscous_recovery'],.015625,abs_tol=1e-14)
print('frozen pressure/viscosity/deformation/commutator split and separate recovery: PASS')
