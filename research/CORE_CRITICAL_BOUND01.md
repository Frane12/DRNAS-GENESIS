# CRITICAL-BOUND01 — development 0.41.20

Combines the dimensional-analysis and energy-identity research principles of YM115
and YM119 with an exact time-integrated growth bound. This is a new bounded adapter,
not a verified import of the archived source packages.

For smooth unforced incompressible NS, Z=||curl u||²/2, Z'=P-D,
P=integral omega·S omega, D=nu||grad omega||². For each supplied time window
with positive lower Z bound, the exact rational upper increment is
dt*max(P_hi-D_lo,0)/Z_lo. The sum A bounds log(Z_end/Z_start), conditional on
the validity of the enclosures throughout each window. Finite samples cannot
certify these enclosures. A finite list does not prove a uniform bound near
singularity. Global regularity remains open. Global enstrophy is not the lifetime
of a single vortex. No PASS or memory promotion.

The input includes distinct train/holdout case IDs, contiguous time windows,
rational intervals for global Z, P, D, and optional positive features r,h,Gamma
(circulation magnitude),nu,U,tau (characteristic time). Common features generate
dimensionless monomials with bounded exponents; includes viscous time/radius².
Growth/decay labels come from strict sign of P-D, not from a guessed radius.
A midpoint of a strict training separation is tested unchanged on holdout cases.
The separation interval is not a rigorously located physical transition point.
Overlapping signs or threshold intervals are unresolved. Holdout mismatches
refute a classifier on the supplied data; no claim of independence based on IDs
alone. Units and continuum interval provenance must be established by caller.
No raw solver simulation or automatic extraction from existing NS outputs yet.

Run:
python drnas.py --file runtime/developer_kit/examples/critical_bound.json --seconds 60
PYTHONPATH=runtime/core python -m unittest integration.test_critical_bound -v

The example uses deliberately synthetic intervals to check arithmetic and
classifier behavior, not a physically consistent or verified NS trajectory.
