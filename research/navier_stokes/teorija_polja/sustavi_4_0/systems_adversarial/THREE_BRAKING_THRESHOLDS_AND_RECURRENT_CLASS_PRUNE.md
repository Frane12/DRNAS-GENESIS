# DRNAS — tri egzaktne kočnice iste dinamike i uža klasifikacija
30.12.2026. **GLOBAL REGULARITY — OPEN.** Further exact consequences of [MAT-FRONT-v1](COMMON_MATERIAL_SIGNED_WORK_FRONT_BARRIER.md), no new physical reserve. 3/4 D3 untouched. We distinguish relative braking from actual enstrophy loss and reduce formal recurrent supports from 60 to 28 by TWO additional necessary constraints on the same true history.

## 1. Three brakes, not three unrelated observables
Use the same full unforced R³ smooth NS solution, E=||u||²/2, Z=||ω||²/2, Y=Z', α=Y/(2Z), H=α/Z, n=ω/√(2Z). G=T+Q_p+V+C exactly as in MAT-FRONT-v1: material direction variation, pressure Hessian, viscosity and material commutator. It is the same signed reaction, not independently tunable inputs. Then
    Y'=2Z(G+α²),    α'=G−α²,    H'=(G−3α²)/Z.       (1)
Derive the first from F₂=ZY'−2Y² and F₂/(2Z²)=G−3α²; the others by ordinary quotient differentiation.
For Y>0 (α>0) define q=G/α² solely as diagnostic. No divide at α=0. The seven mutually exclusive bands:
| q | Y' | α' | H' | physical interpretation during Y>0 |
|---|---|---|---|---|
| q>3 | + | + | + | all three rates increase |
| q=3 | + | + | 0 | earliest normalized brake threshold |
| 1<q<3 | + | + | − | H weakens while relative and absolute rates rise |
| q=1 | + | 0 | − | relative-rate threshold |
| −1<q<1 | + | − | − | relative rate and normalized rate slow, absolute rate still rises |
| q=−1 | 0 | − | − | absolute production curvature threshold |
| q<−1 | − | − | − | absolute rate falls, but Z still rises until Y=0 |
Actual enstrophy loss is Y<0, not simply H'<0 or Y'<0. Thus one can observe strong positive actual stretching, pressure or another sector and yet already be in normalized slowing if the JOINT G<3α². The coefficients 3, 1, −1 are exact normalization thresholds, not three added physical reservoirs. G itself has no universally prescribed sign.

To follow all signs without division, use G+α², G−α², G−3α² in general. For α≠0 the three expressions have strict ordering even on Y<0, with interpretation adjusted. For α=0 they coincide: all three derivatives have the sign of G. Hence the 4-sign formal projection (sign Y, sign Y', sign α', sign H') has 17 permitted of 81 combinations (7 for each nonzero Y sign, 3 for zero). 64 algebraically forbidden. We executed a small independent integer truth-table evaluation with α∈{−1,0,1}, G∈{−2,−1,0,1,2,3,4}; exactly 17 signatures are produced, representative because only the order of critical thresholds matters. This is a more informative diagnostic on existing trajectories, NOT 17 proved physically realized initial-data classes. Keep all zeros, no multiplication of class IDs.
On the active first-passage front of FRONT-v1, dρ/dt=2α. When Y>0 the logarithmic derivatives along advancing front are
    d(log Y)/dρ=(q+1)/2, d(log α)/dρ=(q−1)/2, d(log H)/dρ=(q−3)/2.
These are ratios of time derivatives on the active set, not derivatives through stalls/repeated below-front visits. The actual elapsed time and return histories stay in the energy and W_net accounts.

## 2. NEW universal order of the three MAXIMA on every complete growth component
Suppose (a,b) is a positive-Y component completed on a smooth trajectory: Y(a)=Y(b)=0, Y>0 in between, endpoints finite, Z>0. Z strictly increases on (a,b). For p∈{0,1,2}, f_p(t)=Y(t)/Z(t)^p is positive inside and vanishes at both ends. Each has a maximum attained at an interior time. If p>q and a maximum of f_p were at t_p>t_q for some maximum t_q of f_q, then
    f_p(t_q)=f_q(t_q)/Z(t_q)^(p−q)
             > f_q(t_p)/Z(t_p)^(p−q)=f_p(t_p),
contradiction. They cannot attain interior maxima at the same time either: the stationary condition f_p'=0 gives ZY'=pY², incompatible for distinct p and Y>0. Thus **every global maximum time on this component** satisfies
    t_max H < t_max α < t_max Y < b.                 (2)
This is stronger than observing a first marker in sampled histories, and follows from same-history identities for any actual complete component, irrespective of configuration or pressure signs. It does NOT force monotone evolution between these maxima, unique local peaks, a universal positive lead, or completion of any given component. Truncated initial states can have inherited early braking; a hypothetical terminating component may fail to complete. These qualifications are essential. In particular we do not infer (2) for independent variables C,Z,F3; the three rates here share the same Y and increasing Z denominator.

For a continuous descending q segment from >3 to <−1 within positive growth, the intermediate thresholds 3,1,−1 must be crossed in that order at the first descent through each (arbitrary returns possible). This is separate from the unconditional maximum order on a completed component.

## 3. Analyticity excludes the exact no-reaction record (letter 0)
Earlier REGEN-v1 bit alphabet m=g+2b+4d, where g indicates some Y>0,H'>0 within the complete doubling, b indicates some Y>0,H'<0, d indicates some Y<0. We already proved d⇒g (letters 4,6 impossible) and every infinite history must regenerate infinitely often. Need not multiply the alphabet by the seven diagnostic phases.

**Time analyticity on the actual strong solution** is enough to exclude m=0. For clarity here is the local argument for the whole-space H^s_sigma setting, s>5/2, ν>0. Complexify H^s. On any sector |arg z|<θ<π/2, the heat Fourier multiplier obeys ||e^(νzΔ)||_{H^s→H^s}≤1 and ||e^(νzΔ)P div||_{H^s→H^s}≤C_(θ,ν)|z|^(-1/2), by maximizing |ξ|e^(-ν Re z |ξ|²). H^s is a Banach algebra; P is the bounded Leray multiplier. In the complex mild formula integrate from 0 to z along w=r z (0≤r≤1):
    u(z)=e^(νzΔ)u(t0)−∫_0^1 z e^(ν(1−r)zΔ)P div[u(rz)⊗u(rz)]dr.
On bounded holomorphic H^s-valued functions over |z|<δ in the sector, the bilinear norm is bounded by 2C√δ times the product of the two norms, because ∫_0^1(1−r)^(-1/2)dr=2. Picard contraction in a fixed ball for sufficiently small δ gives local holomorphic continuation; uniqueness recovers the actual strong real solution. Local H^s norm bounded on compact subintervals permits restarting a little before any t>0<T*. Thus u is H^s-valued real analytic locally at every such real t, so Z(t) is real analytic (real quadratic norm, not claiming holomorphic conjugate norm). This standard analytic-semigroup mechanism is consistent with the classical time analyticity literature; see also Wang, Gao and Xue, *Joint space-time analyticity of solutions to the Navier-Stokes equations*, JMAA 2022, [DOI](https://doi.org/10.1016/j.jmaa.2022.126428) for quantitative whole-space results. No reliance on a global existence theorem.

If m=0 on any complete record, d=0 implies Y≥0, and a doubling requires Y>0 somewhere. On any nonempty open subinterval of positive Y, g=b=0 implies H'=0, so H=h>0 exactly there. The analytic function Z'−2h Z² then vanishes throughout the connected real strong-solution interval (positive times). The ODE from this identity, not from an upper comparison, gives Z(t)=z/(1−2hz(t−t0)). A finite maximal time strictly before its pole has bounded Z and violates H¹ continuation. At the pole the kinetic energy would need ∫ Zdt=∞, contradicting ordinary finite E. The solution cannot pass the pole smoothly. Thus no such open interval, and m=0 is **UNSAT for the actual unforced finite-energy strong NS trajectory**. This filter uses time analyticity plus energy; it is not just scalar continuity/SAT. No numerical near-flat interval may be called exact m=0.

## 4. NEW adjacent-record obligation, not independent episodes
If m=5 on a complete record I_j (g=1,b=0,d=1), and j≥1, the preceding complete I_(j−1) must have b=1.
Proof: at the first hit t_j of its level, Y(t_j)≥0. If Y(t_j)>0, later negative Y on I_j forces a decrease of H from positive to zero while Y>0, giving H'<0 somewhere (b=1), contradiction. Therefore Y(t_j)=0. On I_(j−1) there is positive Y to attain the doubling; at t_j it is zero, so H drops from a positive value to zero, with H'<0 on some positive-Y portion by the mean value theorem. Thus b_(j−1)=1. Only j=0 has no predecessor and cannot affect a recurrent support. All returns and zeros are allowed; the argument does not assume transversal crossing.

Consequently any infinite recurrent support containing letter 5 must also contain at least one b=1 letter (finite alphabet, infinitely many distinct predecessor index occurrences). This excludes supports {5} and {1,5} after the other filters, without asserting that all remaining patterns are realized.

## 5. Updated exact finite sieve for the infinite-record branch
Previously 255 formal nonempty supports, 60 survived d⇒g and infinite regeneration. Now remove 0 by §3; possible letters subset {1,2,3,5,7}. There are 31 nonempty supports, one ({2}) without g=1 excluded, then two ({5},{1,5}) excluded by §4. Therefore **28 formal necessary recurrent supports remain**, 227 of original 255 eliminated. Exact enumeration: test masks 1..255 with alphabet constraint, g-bit witness and implication 5∈S⇒some b-bit. Executed result {formal:255, afterAlphabet:31, afterRegeneration:30, afterAdjacency:28, excludedAdjacency:[[5],[1,5]]}. These are labels not numbers of existing singular trajectories. They all inherit the same W_net necessary/sufficient-barrier statement; not 28 new separate analytical budgets. The regular finite-record branch remains covered exactly as before. No global proof.

## 6. Next analytical target
The three distinct brakes and ordered maxima can explain the observed early warning without imposing a universal time lag. Every actual completed positive episode has the order (2); singular candidates must evade the FINITE cumulative energy cost by sustaining enough first-passage high H across arbitrarily late records, not by changing the order of isolated maxima. Seek from full G a common bound for W_net−3ρ/2 on a divergent-weight subset of new levels, rather than a separate one-point sign constraint on pressure. CORE audit §§1–5, especially analytic-time restart and predecessor logic; NEMESIS track all 3 thresholds and complete episode maxima in archived histories with full quality masks. No continuum certification from samples. All previous open gates remain open.