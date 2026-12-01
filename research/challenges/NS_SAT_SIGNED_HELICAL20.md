# ORCH20 — signed helical cancellation and whole-space residual control

Follow-up to ORCH19 #147, dedicated CI 2/2 (403 candidate rows, one
recovered boundary control, two UNKNOWN). Those two original descriptors
are replayed unchanged through ORCH18 and the ORCH19 envelope obstruction.
They do not specify actual Fourier phases or a helicity restriction, so
no new assumption may be silently imposed on them.

## Analytic signed interaction

Unforced incompressible R3, viscosity 1, same Fourier normalization and
X_j norms as ORCH07–19. For each new explicit atom use

    uhat_i(xi)=m_i L_i f_i(|xi|) h_i(xi),
    h_i(xi)=(P_xi p_i + s_i i (xi/|xi|) cross p_i)/2,

where p_i is a real unit coordinate vector, s_i=+1 or -1, f_i is real,
radial, smooth and compactly supported on L_i<=|xi|<=U_i=L_i(1+delta_i),
and integral |f_i|<=1. There is a supplied X_-1 upper bound tau on a
real solenoidal Schwartz remainder. These are explicit analytical
premises, not inferred from arbitrary raw velocity data. Such smooth
radial densities exist. h_i is Hermitian, orthogonal to xi, has norm
<=1, and i xi cross h_i=s_i |xi| h_i. All signs are retained.

Let v be the heat evolution of the retained atoms; all omitted atom
masses are charged to epsilon=tau+sum omitted m_i. The identity
P[(v dot grad)v]=-P[v cross curl v] follows from the gradient term
in the vector calculus identity. Interchanging both input variables
and atom indices in the full convolution gives, for a_hat at eta and
b_hat at zeta and k=eta+zeta, the symmetrized integrand

    -P_k(a_hat cross b_hat) (s_b |zeta|-s_a |eta|)/2.

This is exact cancellation algebra, not an assumed favorable phase,
and holds at all times for the heat reference. The ordered pair sum
is still complete, including diagonals and opposite/near-zero outputs.
The corresponding generic solenoidal symmetrized convection estimate,
after dividing by |k|, is <=|a_hat||b_hat|. If s_a=s_b the reverse
triangle inequality gives the improved pointwise factor 1/2.
Opposite signs do not satisfy this improvement.

For the shell pair let d be the maximum absolute difference of signed
radii over their endpoint intervals, and sep the nonnegative minimum
radial separation of the two shells. Let g0=1/2 for equal helicities,
and 1 otherwise. The factor off |k|<r is at most d/(2r);
if sep>0 the global factor d/(2sep) is also valid.
For a radial |f| density of mass <=1, the marginal along any fixed
axis is bounded by 1/(2L): conditional on radius R>=L, the coordinate
is uniform on [-R,R]. Thus by conditioning on the other frequency
the product mass on |eta+zeta|<r is <=min(1,r/max(L_i,L_j)).
The integrated symmetrized factor is bounded by

    g_ij <= min(g0, d/(2sep) if sep>0,
                 g0 min(1,r/max(L_i,L_j)) + d/(2r)).

Minimize over the existing dyadic split catalog. This treats the
near-zero output without a cutoff. The complex vector cross product
obeys the usual Hermitian-norm bound, and Leray projection is
contractive. When all helicities and exact radii agree the paired
nonlinearity vanishes. An exact sphere has zero volume, so it is only
an algebraic limiting observation; actual nonzero smooth R3 atoms
use positive-width shells. Exact Gaussian-rational mode controls
check equal sign/equal radius cancellation, opposite sign and
different-radius noncancellation. They are algebraic checks, not
plane-wave whole-space finite-energy solutions.

For every ordered pair retain the heat coefficient

    J_ij = m_i m_j L_i L_j/(L_i^2+L_j^2),
    F_ij = g_ij J_ij.

Since heat factors are bounded by exp(-(L_i^2+L_j^2)t), use exactly
the ORCH18 weighted Duhamel upper bound W and strict margin
b-B(epsilon+W)>0, a+b<1. Then reuse ORCH17/18 integral error and
reference clock and logarithmic enstrophy estimate. The independent
arithmetic replay checks all signed endpoints, marginal split,
ordered pair identities, F/J, omitted mass, weighted comparison
and strict admission; it does not formally prove the analytic
PDE identities or continuation theorem.

## Research campaign

Seven new explicit shell families: same-helicity narrow pair/triple
with broad angular support, two separated helical shells, opposite
helicities on the same narrow shell, broad radial overlap, small mixed
control, and a large unresolved remainder. Compare precisely the same
descriptor, subset and Young choices using a generic factor 1 for every
pair versus the signed envelope. This baseline comparison is not the
ORCH18 geometric catalog, which had different atom hypotheses.
The expected three additional admitted classes are highly specialized,
often extremely thin radial shells; no claim of arbitrary-data coverage.
Preserve UNKNOWN for failed sufficient estimates. Do not equate expected
outcomes with actual CI observations.

Native CORE tests the two admission catalogs, genuine improvement,
and the finite best-clock optimum. Verify source hashes, replay the
existing scoped affine consequence graph under the NEW helical-shell
scope, and reject forged zero defect, missing interactions, altered
remainder and foreign scope. No CDCL fallback or proof-memory promotion.

The two original UNKNOWN descriptors remain unchanged and UNKNOWN:
a general projected polarization is the sum of positive and negative
helicity components (h_++h_-=P_xi p), so pure same-helicity cancellation
cannot be imported. The unresolved remainder has only a supplied norm
cap, not a certified helicity spectrum. A further improvement requires
a rigorous signed defect estimate for actual broad mixed-helicity
fields or a certified new decomposition of their remainder, without
circular regularity assumptions. Independent analytic review, parent
integration and actual exact-head CI remain necessary. No extra
scheduled workflow and no unconditional global regularity claim.
