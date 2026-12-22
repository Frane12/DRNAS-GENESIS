# REFEEDING-CLOSURE24 — cumulative positive imbalance, not total variation

Full smooth unforced NS, E=||u||²/2, Z=||ω||²/2,
P signed stretching, D=||∇ω||², H=P−νD=Z',
F=H/Z², dτ=Zdt, J+=∫F_+²dτ and A=H'/Z³.
Thus F_τ=A−2F² with signed A from the pressure, strain,
transport and viscosity terms. The normalization term
−2F² is not an independently dissipative physical force.

## What exactly the three cumulative targets control

For ε>0 put Cε=F_+−F_+(0)+εJ+. Its derivative a.e. is
1_(F>0)[A−(2−ε)F²]. A one-sided derivative at a transversal
zero crossing is handled separately; the chain rule suffices
for integrated statements. Sup Cε finite is equivalent to
both sup F_+ and J+ finite, since F_+,J+ are nonnegative.
By contrast ∫1_(F>0)(A−2F²)_+ dτ is **total upward
variation**, not signed drift or net rise. Repeated small
reloadings can make variation much larger than their net cost.

Crucial PDE distinction: for a smooth NS prefix with finite
energy clock, the apparently weaker condition
I=∫F_+dτ<∞ implies all the bounds in sup Cε. Indeed
log Z≤log Z0+I, and the classical energy interpolation
|P|≤C Z^(3/4)D^(3/4) followed by Young gives
H_+≤Cν^(-3)Z³, so F_+≤Cν^(-3)Z. Thus I finite implies
bounded enstrophy, sup F_+ and J+≤I sup F_+. Conversely
J+ finite gives I finite on the finite energy clock. This
equivalence uses the full PDE estimate; it does not mean
the integral I is known to be finite for arbitrary data.
The sufficiency controls whole smooth prefixes and is not
deduced from endpoint cancellation alone.

A scalar relaxation makes the variation distinction exact:
disjoint triangular pulses of F between zero and one with
clock widths 2^(-n) have ∫F=1/2, ∫F²=1/3 and sup F=1,
but upward variation one per pulse, summing to infinity.
Smooth compact bumps of fixed shape preserve the same
summability and variation divergence. Set
log Z=log Z0+∫F and E=E0−2ντ with E0>2ν; physical time
dt=dτ/Z is finite and F≤C Z obeys cubic scalar enstrophy
growth. Define A=F_τ+2F² where explained. This tests a
scalar inference only; not a solution with specified pressure
or vorticity geometry. In a genuine extended smooth solution,
regularity can additionally control derivatives. We do not
claim a PDE counterexample to upward variation, only that
it is an unnecessarily demanding scalar proof target.

## A sufficient response-recharge closure based on causal signed channels

For each t choose s(t)≤t by an independent cue: for example a
predetermined material-topology or pressure-strain event that
precedes the peak to be controlled. Do not select s=t everywhere
or retrospectively from a known terminal bound. LAW14 gives the
pre-peak Jensen lower stock

    D_low(t)=max(0,S_+(t)e^(−Abar(t))−∫_s^t K(t,r)(N_D)_−(r)dr),

where S_+=D(s)+∫_s^t (N_D)_+, a_D=2νL/D,
K(t,r)=exp(−∫_r^t a_D), and Abar is the actual
positive-source-weighted accumulated loss. Negative transport
and signed refeeding cannot be dropped. A pressure-resolved
upper supply is P_sup=P(s)_++∫_s^t[Q_S−Q_H+νQ_ν]_+,
with the positive part taken **after** compiling the signed
terms. Independently estimated upper supply envelopes are
also admissible. Then

    I ≤ ∫ [P_sup(t)−νD_low(t)]_+ dt/Z(t).

A genuinely sufficient closure is an independent finite bound
on this causal **positive supply shortfall**. Later gradient
generation or final cancellation is not credited before t.
Overlapping causal windows are legitimate: the final shortfall
integrand is evaluated once per t, not once for every cue.
Neither a positive N_D burst nor an upper bound on the loss
kernel yields the lower stock needed to make this finite.

A complementary version uses a conditional intense-pair
coherence estimate rather than measured P: at fixed radius
the α=5/6 estimate in GEOMETRIC23 and Young give

    F_+ ≤ [C1 K^(3/2) Z^(-1/4) + C2 M^(2/3) Z^(-1/3)
            + C3 M/Z + C_R Z^(-1/2) − (1−η)ν D_low/Z²]_+.

Here 0<η<1, K is intense-pair angular Hölder constant,
M the intensity threshold, and the constants include the
reserved fractions of ηνD. This separates actual surviving
stock from an independently specified geometric upper supply,
and covers both possible signs of local imbalance. Integrability
of the positive right side in energy time would suffice for
arbitrary recharge patterns; it is not shown from energy alone.
The small-Z region can use F_+≤Cν^(-3)Z directly, so the
upper expression need not be singularly applied at a zero.

As an exact physical control against energy-only instantaneous
rate laws, the already compactified active seed has F=1/16
and Fτ=3/8 as periodic moments before localization. Positivity
persists on smooth compact R³ data, and NS scaling sends
Fτ→λ²Fτ, F→λF while E→E/λ. This is a family of different
data, not a recurrent same-flow obstruction. The genuinely open
ingredient is an independent, uniform same-data control of
pre-peak positive supply shortfall or a weaker record criterion.
No new DNS, solver invocation or regularity claim.
