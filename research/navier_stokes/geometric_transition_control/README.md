# DRNAS Geometric Transition Control
Same m1 periodic cube packet, E=.5 and ν=.00265; no remapped initial state.
N128 (K42, padded 170³) primary and independently halved adaptive caps,
configured T=1.6. Scalar sampling .08; explicit signed anchors dense near
the previous N96 cutoff. Stop both at their own first sampled tail_D>5% or
tail_Z>1%, preserving the failing row and its signed diagnostic but taking
no further step. Compare only common and tail-eligible rows. If no eligible
downcross, report unresolved/right-censored, not decay. No fresh N96 repeat,
N192 omitted: rough padded-memory estimate ≥13 GiB vs N128 ≈4 GiB.
Workflow refuses a runner with <6,000,000 KiB MemAvailable; timeout reserves
15 minutes for always-upload of partial/evidence files. Requirements same as N96.

This narrow additive workflow copies the three established transition_bridge
sources from checkout and strictly verifies adaptive.py Git blob
4b94411495dc70bd12fd18aa4a446bf8712f3286 before applying only the scheduling
overlay to staged/adaptive.py. No changed/evolved fluid equations or reusing
coarse late state. The original integrator source and N96 workflow are
untouched. Solver exit or censor is not an eligible downcross.

geometric_gate reports raw physical W^(1/3), M^(-3/2), their product and
the physically signed B stock ledger with record normalizer separately.
It checks delta log K=delta log(W^(1/3))−1.5 delta log M and never labels
falling normalized K as decay of the raw stock. Projected vs frozen/full,
and nonpolynomial quadrature residual remain distinct. Sparse quadrature
cannot causally attribute an unresolved transition.

The original two heat terms are not renamed or charged twice: physical
magnitude heat is twice longitudinal_heat; direction heat is
vector_heat−longitudinal_heat. Their sum recovers the original two heat
terms. To compare downloaded lanes at actual common accepted anchors:
  python compare.py primary/geometric-check.json half/geometric-check.json
