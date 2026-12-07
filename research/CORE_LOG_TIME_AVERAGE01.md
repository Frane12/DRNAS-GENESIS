# CORE LOG-TIME-AVERAGE01 (development 0.41.21)

Scope: conditional continuation via the maximum strain estimate on a smooth
unforced incompressible R3 Navier–Stokes prefix. Let L>=0 be the global largest
strain eigenvalue maximum and U>=0 an independently justified upper bound on
the nonnegative source (pressure Hessian and rotation) in L'<=-L^2+U.
For hypothetical finite terminal time T, s=log((T-t0)/(T-t)), z=(T-t)L,
c=(T-t)^2 U. Then dz/ds<=-z^2-z+c. All inequalities can be interpreted
a.e. on compact smooth prefixes via local Lipschitz regularity.

Integrating and using z(S)>=0 and Jensen yields
m(S)^2+m(S)<= (integral_0^S c + z(0))/S, where m=mean(z).
If limsup mean(c)<2, choose beta in (0,1) with beta^2+beta strictly above
that limsup. Eventually m(S)<beta. Since omega sup obeys the stretching
inequality, omega sup at t is bounded by a constant times (T-t)^(-beta).
Its time integral is finite; the standard vorticity continuation criterion
then rules out T as a first singular time. This is a sufficient conditional
criterion, not an optimal threshold or a singularity test in the other direction.

The adapter computes exact rational window integrals and prefix Jensen bounds.
It never infers an infinite-tail condition from finite data. If a caller
explicitly assumes the same upper envelope repeats forever in s, the exact
mean of that envelope bounds the limsup; the verdict is conditional only.
The example uses a high pulse 49/16 for one unit and 9/16 for two units,
mean 67/48, beta=9/10. The envelope is synthetic, not a measured NS solution.
Threshold 2 here is distinct from the additive CLOCK07 threshold 4/3.
No proof memory promotion or NHC PASS, no validation of continuum input
enclosures, no new simulation, no global regularity claim. Native SAT and
existing NS kernels unchanged.

Run:
PYTHONPATH=runtime/core python -m unittest integration.test_critical_bound -v
PYTHONPATH=runtime/core python -m integration.critical_bound runtime/developer_kit/examples/critical_log_time.json

Source: prior DRNAS note DRNAS_NS_zakrivljenost_vrijeme01.md, section 7,
and the integral Jensen refinement. The exact inequality is independently
derived above; the original pointwise criterion in the note has threshold 2.
