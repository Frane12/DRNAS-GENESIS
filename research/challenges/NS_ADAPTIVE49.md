# ADAPTIVE49 — adaptive compact Taylor reference with non-resetting error ledger

Parent: SPATIAL48 PR #194, head 3ce3f2e142221034498a856263b4d69108b4b4ea.
Pinned inputs: TAYLOR47 run 47082652712 artifact ns-nonlinear-taylor47-h0001,
and SPATIAL48 run 47084657007 artifacts ns-spatial48-r12-p4/r12-p6.
Check receipt SHA256 and independently recompute the initial Gaussian overlap
for both compact windows. The initial error is not set to zero.
Target: t=0.1 for the original amplitude +8 Gaussian data on R3.
This is a finite research pilot, not a proof of global regularity.

## Adaptive exact reference

Keep L=16, r=12, nu=1/4 and the dyadic potential denominator 2^32.
At the exact accepted potential P0, use the TAYLOR47 finite Galerkin
derivatives to select P1 and P2 for a quadratic Bernstein potential over a
proposed macro interval h. Quantize the selected new coefficients; the
reference, not the true PDE solution, is defined by those coefficients.
Apply the compact window p=4 or p=6 and take the curl. Replay the exact
degree-4 signed residual coefficients and rational Parseval bounds over
the entire macro interval, with the larger SPATIAL48 compact pressure
trials (pr=16,p=6 and pr=24,p=8). Save coefficients, pressure fits and
continuum strain/gradient/Hessian bounds.

For a proposed accepted prefix fraction s=1,1/2,1/4,..., use left
de Casteljau subdivision of the scalar upper bounds on the Bernstein
controls. Each subdivision uses nonnegative weights summing to one.
The maximum restricted scalar control bounds the norm on the entire
accepted prefix, including the compact pressure correction. The
full-macro physical-frequency uncertainty is retained. The same convex
argument bounds the compressive strain and derivative norms of the
reference on that prefix. No fresh Fourier convolution is necessary
when reducing a proposed step within the already audited macro.

## Non-resetting weighted error

Track fixed k=1,2,4 chains independently, y=k^2||u-U||2^2+
||curl(u-U)||2^2. The initial bound is k^2 times the certified squared
L2 overlap error plus the certified squared curl overlap error.
For each prefix use STABILITY45's conditional comparison
y' <= A*y+B+C*y^3 and HANDOFF46's rational lower first-crossing time.
A new upper bound Y is accepted only when the rigorous lower bound on
the time from the previous y to Y strictly exceeds the accepted duration.
The finite parameter search chooses a Young split and route for each
fixed weight; it never changes the norm weight within a chain.
As an adaptive policy, limit the candidate upper bound to
min(64,max(y+1,2*y)). This is a conservative search restriction, not a
necessary condition for existence. If none pass, halve the prefix;
if still none pass, stop. A discarded chain cannot be revived.

After an accepted partial prefix s=a/b, the exact old endpoint potential
has numerator (b-a)^2 P0+2a(b-a) P1+a^2 P2 with denominator 2^32*b^2.
Round the next reference potential to the fixed dyadic denominator.
Compute the difference exactly, window and curl it, then use rational
Parseval upper bounds j0,j1 for its squared L2 and curl norm.
The next starting upper bound is

    y_next = (sqrt_up(Y) + sqrt_up(k^2*j0+j1))^2

rounded outward. If the jump is exactly zero, keep Y exactly.
The next macro starts from those same accepted dyadic coefficients.
This accounts for reference jumps explicitly rather than silently
replacing the error by zero. Every accepted row is replayed with
the preceding nonzero error, exact rates, first-crossing integral,
time continuity and jump arithmetic. Include negative controls
for reset and omitted jump. This replay is an arithmetic audit,
not an independent proof of the PDE estimates.

## Pilot limits and reporting

Run the improved p=6 configuration for at most 6 exact macros, and a
p=4 comparison for at most 4. Initial macro h=0.01, up to 7 prefix
halvings; after acceptance the next macro may grow to twice the
accepted step, capped at h=0.01 and the remaining target.
Report last conditionally covered time, the remaining error budgets
and every rejected prefix, even if the target is not reached.
These finite budgets do not constitute a continuation theorem or an
infinite retry loop. Full-size arithmetic CI and independent analytic
review remain necessary. The previous SPATIAL48 p=4 interval to .01
did not use this growth policy, so a shorter adaptive prefix is not
a refutation of that result. Actual R3 global entry remains UNKNOWN;
no parent edits, main merge, new schedule or NHC proof promotion.

## Integration preflight (2026-12-04)

SPATIAL48 is now integrated in main (`1e11c2eaa690ecf16973dd57615f842399969083`). This branch was synchronized without rewriting the original research head `6c7cebb2f3a9278c5b860d863c1fae5b9d89bb3e` or changing the pinned TAYLOR47/SPATIAL48 artifacts. The integration base `41e3c908d4a8e7214ace1845c8f13dc2b1ceb2e8` retains IRS-21 and YOYO01 as well. Only the ADAPTIVE49 research files and workflow are added. Fresh dedicated and shared CI must succeed on the integration head; the archived passes are evidence for the original head only. The result remains conditional on the independent analytic review; no general regularity certificate or NHC proof-memory entry.
