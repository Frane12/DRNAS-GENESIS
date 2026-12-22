# TRANSIENT-CAPTURE20 — capturing partial excursions before they cancel

Let G=P_+^4/(Z²D³), with the SELF-BRAKE18 conventions. The energy clock
is dτ=Zdt, τ≤E0/(2ν). No new DNS or fitted memory is used.
The aim is an upper bound on **every partial maximum**, not just the
sum of signed increments evaluated after apparent decay.

## The critical amplitude–duration law

Assume independently that ∫G dτ is finite, and on G≥G_* one
has G_τ≤C G^(1+β) where 0≤β≤1. For a first hit of A by G
following its last hit of A/2, with A/2≥G_*, that partial interval
satisfies

    Δτ ≥ (1/C) ∫_(A/2)^A g^(-1-β) dg,
    ∫ G dτ ≥ (1/C) ∫_(A/2)^A g^(-β) dg.

No monotonicity assumption: apply the chain rule to primitives
of g^(-1-β) and g^(-β), retaining every signed increment between
the two endpoints. The last-half hitting intervals for disjoint
dyadic amplitude levels are disjoint, even with repeated recharge.
For β=1 the area cost is log 2/C per completed doubling. For
β<1 it grows as A^(1−β). Hence finite area forbids arbitrarily
large partial maxima. The case C=0 permits no upward crossing.
For β>1 a scalar solution G_τ=G^(1+β) reaches infinite G with
finite ∫G, so the exponent threshold is sharp at this level.
The affine proposed G_τ≤aG+b would control sup G directly
on the finite clock, without needing ∫G independently.

More generally if G_τ≤C G²+e on the high region and
∫e_+/G is independently finite there, integrate d(log G)/dτ
on each last-half excursion. The cost is then
log2≤C∫G+∫e_+/G, with both positive integrals counted once
over the disjoint intervals. This is a safe budget for all
partial excursions, not for recurrent completed waves only.
Bounding the full signed increment by its terminal value is
tautological and does not give either independent bound.

∫G dτ alone is sufficient for the previous logarithmic enstrophy
criterion; it does not imply sup G. Abstract disjoint triangular
pulses of heights 2^n and widths 2^(-3n), or smooth compact bumps
of the same heights and widths, have ∫G and ∫G² finite, return
exactly to zero at their endpoints, and have unbounded sup G.
These are scalar tests of inference, not PDE trajectories.

## Why the critical coefficient cannot depend only on energy

In the actual P>0 region the critical condition G_τ≤CG² is
exactly B_bud D²≤C P⁵, where B_bud is the full signed SELF18
budget. It is scale invariant at fixed ν, unlike the affine
condition. Nonetheless energy-only coefficient and threshold
cannot bound it, even at active initial states H>0.

Use the periodic 2.5D seed (cos y,0,cos x+ε sin(x+y)), multiply
the whole field by κ=1/(2ε), and hold ν=1/16 fixed. Exact prior
moments yield y=νD/P=(1+2ε²)/2<1 for small ε. Hence H>0.
As ε→0, G∼ε²/256, Z∼1/(8ε²), and (log G)'∼2/ε².
It follows that G_τ/G²∼4096/ε². For each fixed ε take a large
curl-localized, smooth compact solenoidal R³ cutoff of its periodic
vector potential. The shell estimates from ENERGY16 give pressure
pairing o(side³), whereas other boundary corrections are O(side²).
Bulk extensive moments have volume order and the physical log
rate approaches the seed value. BUT the ratio G_τ/G² and G
do not equal periodic-normalized values: with volume V,
Z,D,P scale V and therefore whole-space G scales 1/V.
The product ZG is invariant under this common volume factor,
so the ratio G_τ/G² converges to the periodic-normalized ratio.
Strict active and rate conclusions thus survive localization.
Finally the exact NS spatial scaling with λ leaves G_τ/G²
invariant, sends G→λG and energy→E/λ. Thus initial G can exceed
any fixed threshold while energy is below any fixed positive ceiling
and the critical coefficient is arbitrarily large, all at fixed ν.
This is a sequence of different smooth initial data; it neither
refutes C(u0,ν,T) nor models infinite excursions of one flow.

## A sufficient response-before-peak test

Use the exact D'=N_D−a_D D, a_D=2ν L/D with K(t,r)=exp(−∫_r^t a_D).
At every tested partial time t choose a past start s(t) by an independent
core/recharge rule. If one can prove all of the following uniformly
on high excursions, delays are captured without assuming monotonicity:

1. ∫_s^t a_D≤A_*, so positive stock present or created **before t**
   is retained by at least e^(−A_*).
2. The K-weighted negative N_D part is at most (1−δ) of
   K(t,s)D(s)+∫_s^t K(t,r)(N_D)_+(r)dr, where δ>0.
3. An independently estimated pressure-resolved supply
   P_+(s)+∫_s^t [Q_S−Q_H+νQ_ν]_+ is at most
   C Z(t)^(1/2)[D(s)+∫_s^t (N_D)_+]^(3/4).

The positive-part operation in (3) is after the physical terms
have been combined with signs. These imply
D(t)≥δe^(−A_*)[D(s)+∫_s^t (N_D)_+], and therefore
G(t)≤C⁴δ⁻³e^(3A_*). The conditions control amplitude and
duration of **past** response at each candidate peak; later
dissipation after t is irrelevant to this bound. Core windows
may overlap; no integrals are double charged because the estimate
is at an individual time. For area estimates instead use the
disjoint first-hit windows above. All three are independently
quantifiable PDE bounds; none is established here. From energy
available Cauchy L/D≥D/(2Z) controls only an upper kernel bound,
not the needed lower survival bound. In particular removing (1)
or replacing it with eventual viscous decay would not close the
argument; pressure and signed geometric refeeding in (2)–(3)
also cannot be inferred from a positive lag correlation.

The rational audit checks initial jet rates and the short scalar
pulse example. Optional existing CORE/NS-SAT checks classify only
those finite rational initial jets; no DNS was run.
