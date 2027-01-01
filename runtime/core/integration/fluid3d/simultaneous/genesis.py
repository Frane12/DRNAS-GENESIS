"""Generate conditional all-scale exclusions. Exponents are exact rationals."""
from fractions import Fraction as Q
from itertools import product

PREMISES = ('smooth_unforced_finite_energy_R3','viscosity_positive','full_energy_equality',
            'fixed_disjoint_measurable_cover','unitary_Fourier','finite_second_moment_per_bin',
            'all_frequencies_including_unobserved','one_path','no_duplicate_interval_in_a_bin')


def exclusions():
    rows = []
    # On every sufficiently large dyadic index m, require >= C 2^(m gamma)
    # recoveries of size >= c 2^(m alpha)/m^p. rho describes source depletion.
    for a,g,r,p,overlap in product((1,2),(0,Q(1,2),1),(0,Q(1,2),1,Q(3,2)),
                                    (0,Q(1,2),1),('arbitrary','bounded')):
        exponent = Q(a)+g+r-Q(5,2)
        order = 1 if overlap=='bounded' else 2
        divergent = exponent>0 or (exponent==0 and order*p<=1)
        rows.append(dict(amplitude=str(a),multiplicity=str(g),depletion=str(r),
                         log_loss=str(p),overlap=overlap,price_exponent=str(exponent),
                         status='PASS' if divergent else 'OPEN'))
    return rows


def certificate(base_digest,proof_digest):
    return dict(schema='DRNAS_FIXED_SHELL_R3_1',source_ledger=base_digest,derivation=proof_digest,
                assumptions=list(PREMISES),domain='R3',signed_tensor='sym(omega_m tensor curl P_m(u cross omega))',
                cost='trace_positive_Gprime',directions='all unit vectors with rotation subtracted',
                lattice_evidence=False,energy_coefficient_squared='8/9',ball_constant_squared='1/10',
                global_regularity='OPEN',scope='conditional_exclusions_only',reserved_D3='0',
                conditions=exclusions())
