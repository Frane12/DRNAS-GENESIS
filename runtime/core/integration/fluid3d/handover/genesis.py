"""GENESIS. Search conditional full-space prices without fitting to sampled data."""
from fractions import Fraction as Q
from itertools import product
from evolve import sha, WORST
from fluid3d.simultaneous import genesis as fixed


def hypotheses():
    # Assume the family at every sufficiently large j, with all time intervals
    # pairwise disjoint, including across j. No record is counted twice.
    for height,loss,multiplicity,power in product(
            (Q(1),Q(3,2),Q(2),Q(5,2)), (Q(0),Q(1,2),Q(1)),
            (Q(0),Q(1,2),Q(1),Q(3,2)), (Q(0),Q(1),Q(2))):
        exponent=1+multiplicity-loss-height
        excludes=exponent>0 or (exponent==0 and power<=1)
        yield dict(height=str(height),fraction_loss=str(loss),multiplicity=str(multiplicity),
                   power=str(power),exponent=str(exponent),status='PASS' if excludes else 'OPEN')


def certificate(ns):
    from fluid3d.simultaneous import rational
    base=sha(WORST.parent/'JOJO_SIMULTANEOUS_3DNS_LEDGER.md')
    deriv=sha(ns/'SIMULTANEOUS_THEOREM.md')
    known=fixed.certificate(base,deriv)
    prior=rational.verify(known,base,deriv)
    return dict(premises=['unforced_smooth_R3','energy_equality','advection_diffusion_contraction',
                          'complete_spectrum','same_terminal_masks','disjoint_in_time_across_all_levels',
                          'every_sufficiently_large_j','uniform_positive_constants'],
                fixed_shell_audit=prior,derivation=sha(ns/'HANDOVER_THEOREM.md'),
                lower='2 sum nuclear(G-Gpassive) / (M_start+M_end)',
                upper='(E_start-E_end)/(sqrt(2) nu)',material=list(hypotheses()),
                numerical_premises=False,regularity='OPEN',scope='conditional_only',reserved_D3='0')
