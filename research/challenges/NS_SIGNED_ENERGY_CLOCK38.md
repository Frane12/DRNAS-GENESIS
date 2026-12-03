# NS SIGNED-ENERGY-CLOCK38 — exact linear energy clock and signed-entry budget

Research-only follow-up to merged ENERGY37 (#180, main c7914a396cb40c410ef51a80b0acd61216506401).
No new schedule, NHC/NEMESIS, registry or proof-memory change. Unforced smooth
finite-energy solenoidal R3 solution, constant viscosity nu>0. Use only on
existing smooth prefixes; no assumption of global smooth survival.

## Exact change of variable

E=||u||_2^2/2, Z=||omega||_2^2/2, D=||grad omega||_2^2, P=int omega dot S omega.
E'=-2nu Z, Z'=P-nu D. On the nonzero part of the solution E,Z>0.
Put f=EZ/nu^4, y=f^(-1/4), rho=ED/(2Z^2)>=1, tau=log(E(0)/E(t)).
The inequality rho>=1 follows by Fourier Cauchy-Schwarz, with no periodic
normalization transfer. tau'=2nu Z/E>0. Define the signed coefficient

    b=y E P/(2nu Z^2).

By differentiation, exactly,

    df/dtau=f (E P/(2nu Z^2)-rho-1),
    dy/dtau=((rho+1)y-b)/4.

The known upper estimate P<=2(ZD)^(3/4) implies b<= (2rho)^(3/4),
not that b is nonnegative. The sign of b is the sign of the physical
production. The optimized ratio b/(rho+1) is at most (27/32)^(1/4):
(rho+1)^4- (256/27)*rho^3 =
(rho-3)^2*(27rho^2+14rho+3)/27 >=0.
Equivalently (rho+1)^4/(8rho^3)>=32/27. This recovers ENERGY37's
strict gate rather than assuming it. Large rho and signed depletion can
improve instantaneous margins, but cannot be assumed persistent.

Let A(tau)=1/4 int_0^tau (rho+1) ds, and
J(tau)=1/4 int_0^tau exp(-A(s)) b(s) ds. The exact solution is

    y(tau)=exp(A(tau)) [y(0)-J(tau)].

Suppose there is a uniform delta>0 with J(tau)<=y(0)-delta on all
existing smooth prefixes before first strict entry into the ENERGY37 gate.
No absolute value is used, so earlier negative production is retained.
Since A>=tau/2, y>=delta exp(tau/2), and

    EZ <= nu^4 delta^(-4) exp(-2tau),
    Z <= nu^4 delta^(-4) E(0)^(-1) exp(-tau).

This pre-entry bound excludes a finite smooth maximal endpoint by
standard H1 continuation. Once strict gate entry occurs, ENERGY37
supplies subsequent continuation. If the gate is never reached on
the resulting global smooth solution, E^2 would decrease at rate
at least (128/27)nu^5 forever, by (E^2)'=-4nu EZ, a contradiction.
Thus the uniform signed prefix budget implies eventual strict entry.
An explicit sufficient energy-clock crossing is tau>2 log(y_gate/delta)
where y_gate=(27/32)^(1/4). All these are conditional on the prefix
budget and the standard PDE continuation theorem. A finite-prefix
positive margin is not a uniform margin, and an instantaneous
negative b is not enough. This is a mathematical rearrangement, not
a novelty claim or proof for arbitrary data.

## Exact fixtures, independent replay and limitations

For a piece with constant rho>=1 and b, choose g=exp(delta A)>1
rational. The exact endpoint is y_next=g*y-(g-1)*b/(rho+1).
J increments by (1-1/g)*b/((rho+1)*G), G=exp(A_before).
Each segment is monotone in J, and its intermediate y is an affine
function of exp(delta A_partial), so endpoint positivity ensures
positivity within the piece. Track max signed prefix J, sum positive
increments, exact margin, strict gate, and source parameters.
Finite scalar fixtures only; they need not be realized by NS.
A stationary y=1/2, rho=3, b=2 sequence has J approaching y(0)
as G tends to infinity, despite positive margins at every finite
prefix and b^4<=8rho^3. It represents the scalar relaxation with
nu=1, EZ=16, E=8 sqrt(1-t), Z=2/sqrt(1-t), D=6Z^2/E, and
P=Z'+D. This obeys the scalar constraints and blows up at t=1;
it is NOT a velocity-field solution or PDE counterexample.
In the signed path, the positive-only budget can exceed y(0) while
the maximum signed prefix stays below y(0) and y enters the gate.
No finite fixture proves that the true PDE budget is bounded.

In addition, compute exact initial moments from the ORCH15 compact
solenoidal polynomial field, both signs, three amplitudes, three
fixed-energy concentration scales, two viscosities (36 cases).
Check rho and b^4 by rational arithmetic (store b sign separately).
Test local sign of F' independently via the energy identity.
These are H1 initial moment fixtures, not a time series or proof
of actual gate entry. Independent replay, deliberate mutations and
native CORE finite SAT/UNSAT plus independent verifier. The research
target is to bound the actual signed prefix J via geometry, signed
triad cancellation and full frequency tail estimates; it remains
UNKNOWN. No CDCL fallback or proof promotion.
