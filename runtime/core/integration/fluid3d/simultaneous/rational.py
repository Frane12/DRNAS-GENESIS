"""Independent exact scalar and tensor identities for the accompanying analytic proof.
No sampled field or floating point comparison participates in this audit.
"""
from fractions import Fraction as Q
from itertools import product
import sympy as sp
from .flow import need


def verify(cert,baseline,proof):
    need(cert['schema']=='DRNAS_FIXED_SHELL_R3_1' and cert['domain']=='R3'
         and cert['scope']=='conditional_exclusions_only' and cert['global_regularity']=='OPEN'
         and cert['reserved_D3']=='0' and cert['lattice_evidence'] is False
         and cert['source_ledger']==baseline and cert['derivation']==proof,
         'wrong proof scope or source binding')
    need(set(cert['assumptions'])==set(('smooth_unforced_finite_energy_R3 viscosity_positive '
         'full_energy_equality fixed_disjoint_measurable_cover unitary_Fourier '
         'finite_second_moment_per_bin all_frequencies_including_unobserved '
         'one_path no_duplicate_interval_in_a_bin').split()),'missing continuum premise')
    need(cert['cost']=='trace_positive_Gprime' and
         cert['directions']=='all unit vectors with rotation subtracted' and
         cert['signed_tensor']=='sym(omega_m tensor curl P_m(u cross omega))','operator mismatch')
    k,w,f,e,de = [sp.Matrix(sp.symbols(name+'0:3')) for name in ('k','w','f','e','d')]
    B = sp.Matrix(3,3,sp.symbols('b0:9'))
    B = (B+B.T)/2
    G = w*w.T/2
    N = (w*f.T+f*w.T)/2
    # Test the dual contraction, Fourier curl bound and moving direction identity.
    v = B*w
    identities = [sp.trace(B*N)-f.dot(v),
                  k.dot(k)*v.dot(v)-k.cross(v).dot(k.cross(v))-k.dot(v)**2,
                  (e.dot(w))*(de.dot(w)+e.dot(f))-e.dot(N*e)-2*de.dot(G*e)]
    need(all(sp.expand(x)==0 for x in identities),'tensor identity')
    r = sp.Symbol('r',positive=True)
    ball = sp.integrate(4*sp.pi*r**4,(r,0,1))/(2*sp.pi)**3
    need(sp.simplify(ball*sp.pi**2)==sp.Rational(cert['ball_constant_squared']),'ball moment')
    # d/dt (C E^{3/2}/nu) with E'=-2 nu Z gives -2 sqrt(2E) Z.
    need(9*Q(cert['energy_coefficient_squared'])==8,'energy normalization')
    # Enumerate independently in half-units. Sum 2^(m b) / m^p in l^1 or l^2.
    expected = set(product((2,4),range(3),range(4),range(3),('arbitrary','bounded')))
    passed = 0
    for row in cert['conditions']:
        a,g,r,p = [2*Q(row[x]) for x in ('amplitude','multiplicity','depletion','log_loss')]
        kind = row['overlap']
        need((a,g,r,p,kind) in expected,'missing, duplicated or invalid scale argument')
        expected.remove((a,g,r,p,kind))
        need(2*Q(row['price_exponent'])==a+g+r-5,'wrong dyadic cost')
        border = 1 if kind=='arbitrary' else 2
        excludes = a+g+r>5 or (a+g+r==5 and p<=border)
        need(row['status']==('PASS' if excludes else 'OPEN'),'wrong infinite series test')
        passed += int(excludes)
    need(not expected,'incomplete exponent search')
    return dict(status='PASS',scope='algebra_and_series_only',conditional=passed,
                open=len(cert['conditions'])-passed,analytic_premises='REQUIRE_WRITTEN_PROOF',
                global_regularity='OPEN')
