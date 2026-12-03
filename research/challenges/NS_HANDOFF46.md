# HANDOFF46 — no-reset error ledger, initial whole-space overlap and backward budget

Parent: STABILITY45 PR #191, head 5c8a42ea26c8f1b3cff81b26328a862892a87348.
Sources: CERT43 run 47067801461; RESIDUAL44 run 47069420502;
STABILITY45 run 47071326083. Bind reused receipts to exact candidate and
residual SHA256 hashes. Do not equate any finite control or CI success
with an actual PDE solution.

## Initial candidate at t=0

For the original +8 Gaussian velocity, use the same L=16, r=12, p=4
compact representation as the archived positive-time references.
Compare two choices of vector potential gauge at t=0: the periodized
analytic Gaussian potential and its periodic Coulomb projection.
Floating values only select exact dyadic coefficients; all norm and
overlap bounds subsequently treat those integers as the defined candidate.
Choose the candidate with smaller certified sum of squared L2/curl error
upper bounds. This selection minimizes an upper bound for k=1, not
necessarily every weighted norm or the actual residual.

Let U be the compact candidate and u0=Amp curl_x(g v).
By integration by parts on R3 (the compact velocity and derivatives
vanish at the faces), for j=0,1,

    I_j = <u0,(-Delta)^j U>
        = Amp integral_box g v dot curl_x(-Delta)^j U.

Extend the finite trigonometric polynomial of the last factor periodically
only for the purpose of calculating this inner product. The full-space
Gaussian integral of each shifted Fourier mode is

    (2 pi)^(3/2) sigma^3 exp(-sigma^2 |q m+k|^2/2), q=2 pi/L.

Use the validated rational pi interval. Enclose each one-dimensional
exponential by an alternating Taylor polynomial after range reduction,
repeated squaring and outward dyadic rounding. The separable product error
is bounded by the sum of factor errors. Preserve the sine/cosine coefficient
signs and bound the whole signed inner product. The extra integral outside
the cube is bounded by the sup norm of the differentiated periodic
polynomial, times Amp*||v||inf and the Gaussian tail. With a=L/2,

    integral_outside g <= 6 (sigma^2/a) exp(-a^2/(2 sigma^2)) (2 pi sigma^2).

Thus lower bounds for I_0,I_1, together with independent upper norm bounds,
give exact upper bounds for ||u0-U||2^2 and ||curl(u0-U)||2^2.
Do not reset this error to zero or infer it from sampled convergence.

## Forward ledger

Calculate the missing first residual (t=0..0.1) using the existing
RESIDUAL44 exact signed convolution and compact gradient correction,
then compute the STABILITY45 whole-slab strain bounds. Reuse the pinned
0.1..0.2 receipts. Test independent chains with fixed k=1,2,4,8,16
and y=k^2||e||2^2+||curl e||2^2. The initial y upper bound comes
from the actual overlap calculation. Every accepted endpoint bound
becomes the next start bound, never zero; no switching weights.
If a comparison cannot cover the full slab, mark the next slab blocked.

For the conditional inequality y'<=f(y)=Ay+B+Cy^3, use rational right
and left sums of 1/f on geometrically refined intervals. Right sums
are lower bounds on first-crossing time; upper sums plus the analytic
tail 1/(2 C Y^2) at Y=2^16 bound the lifetime of the scalar *equality*
comparison. If the upper lifetime from zero is shorter than the slab
for all tested rates, that family of scalar comparisons is insufficient
even from zero. It is not a blowup or impossibility result for NS, and
does not disprove sharper comparison inequalities.
A forward step succeeds only with a strict lower crossing-time bound
greater than slab length and an outward endpoint error cap.

## Backward admissible error

On the last archived slab 2.9..3, search for a strictly positive
admissible starting error budget with the same weighted comparison.
For every tested k use CLOCK38's strict endpoint cap and the rational
lower bound on time from y_start to that cap. This is a sufficient
budget, not a measured actual starting error. For example, the
previous k=2, eta=4 Hessian route with y_start<=27/100 yields a rational
time lower bound about 0.100363 > 0.1 (independent arithmetic replay).
The backward budget and forward prefix cannot be joined until the
intervening slabs have verified compatible error propagation.

This is the first handoff pilot, auditing 0..0.2 and 2.9..3.
The intervening 0.2..2.9 is explicitly unaudited here. If the first slab
fails, further propagation is not certified. All analytic inequalities
remain conditional on independent mathematical review. No NHC
registration, parent edits, main merge, new schedule, or universal
regularity claim.
