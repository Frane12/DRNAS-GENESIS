# CLOCK-EXPOSURE41 — signed stretching to strict whole-space gate

Research-only bridge. The user's CLOCK38 analysis (2026-12-02) gives the sufficient gate
K_nu = (2^22 pi^2/27) nu^4 on R3 for unforced smooth finite-energy solutions,
via Z' <= (27/(2^21 pi^2 nu^3)) Z^3. This is separate from the weaker
ENERGY37 gate used by the existing signed-energy-clock38 worker. No existing
threshold, proof memory, worker, or scheduler is replaced.

For w=|omega|^2, let p=omega dot S omega, d=|grad omega|^2, C=2(p-nu*d).
EXPOSURE40 defines Vfull=2[(p-nu*d)/w]_+ on w>0, zero otherwise.
Then C <= w Vfull <= w Vdir <= w Vraw, including at w=0 where C=-2nu*d.
Use the signed density C itself for cancellation; don't discard negative contributions
or divide by w at its zeros. Integrate with ordinary R3 volume measure:
2 Z'=int C, E'=-2nu Z, F=EZ, F'=E int C/2-2nu Z^2.
Thus for nonzero E,Z,
d log F/dt = (int C)/(2Z)-2nu Z/E.
With the original CLOCK38 variables y=(F/nu^4)^(-1/4), tau=log(E0/E),
dy/dtau=(y/4)(rho+1-b/y)=(y/4)(1-E int C/(4nu Z^2)).
This is an exact signed link, not an estimate of actual exposure.
In particular d log F/dtau=E int C/(4nu Z^2)-1.

If on every smooth prefix up to a finite T one independently bounds the integral
H(t)=int_0^t (int C)/(2Z) ds uniformly from above, then
Z(t)=Z0 exp(H(t)) stays bounded and H1 continuation excludes finite breakdown
before T. A sufficient bound could use Vfull's continuum space-time supremum
integral, but unweighted cell means and sampled heat proxies are not such bounds.
If a validated prefix reaches H(t)-tau(t)<log(K_nu/F0), or directly bounds
F(t)<K_nu, the analytic gate supplies all subsequent times. No uniform H bound
is established here. For an R3 approximation U at a certified smooth endpoint,
verified upper bounds U0>=||U||2, U1>=||curl U||2 and errors eps0,eps1 give
F <= (U0+eps0)^2 (U1+eps1)^2/4. The helper computes the arithmetic only;
it does not validate PDE existence, residuals, support, or any supplied error.

The exact pilot reconstructs the 12 Fourier Gaussian modes of the PDF profile
sigma=27/20, nu=1/4, u0=a curl(g v), with
v=(-sin(y)+cos(x-z)/4,-cos(x+y)+sin(y+z)/5,-sin(x)+3*cos(x+z)/10).
Independent moment weights from the curl multiplier and Gaussian moments are
compared with the printed table. Rational Machin atan bounds and degree 40/41
Taylor bounds give exact intervals for F0/K_nu. This independently checks the
initial moment arithmetic, not the proof's analytic inequality or its novelty.
Monotonicity in |a|^4 extends strict entry at 1.60405 to all smaller amplitudes.
An amplitude outside this sufficient gate is NOT a singularity or a counterexample.

Replay the 400 EXPOSURE40 rational local configurations, including negative
zero-set loss, and the signed clock-drift identity. Native SAT/UNSAT plus independent
verifier checks finite catalogs only. Synthetic norm/error endpoints are explicitly
conditional. The previous FLUX33 periodic data uses different initial fields,
normalization and nu=.01; it must not be joined numerically to the PDF's R3 profile.
No actual strong R3 gate entry, uniform signed budget, or universal regularity claim.

Next actual experiment: a=+8 on the same Gaussian R3 initial field, nu=.25,
certified finite smooth prefix and reconstruction/tail/residual errors (including
between samples and outside the box); prove a strict endpoint F/K_nu<1.
Reuse existing 80^3/96^3 diagnostic evidence only with matching metadata.
Do not start a parallel research schedule; this PR runs exact controls through
the existing CLOCK38 CI, and awaits independent review before integration.
