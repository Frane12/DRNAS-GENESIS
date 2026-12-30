# DRNAS — zajedničko sito stvarno NOVIH rekordnih razina
30.12.2026. **GLOBAL REGULARITY — OPEN.** Exact same-history energy disintegration, a strictly stronger common necessary criterion than a maximum alone for all 60 remaining formal recurrent labels in [REGEN-v1](REGENERATION_COUNTABLE_CLASS_COVER.md). FIZIKA FIRST. No additional reserve, no use of 3/4 D3, no assumptions of monotonicity.

## 1. First-passage front, no repeated accounting
Use the actual smooth unforced NS solution on R³, ν>0, E=||u||²/2, Z=||∇u||²/2>0, Y=Z', H=Y/(2Z²), F2=ZY'−2Y². Work inside any complete nonzero record I_j=[t_j,t_(j+1)] of doubling Z from z_j to 2z_j, as previously defined. All quantities taken on that SAME full solution, not surrogate scalars.
Set x(t)=log(Z(t)/z_j), ρ(t)=max_{t_j≤s≤t} x(s), and the front
    F_j={t∈I_j : x(t)=ρ(t), x'(t)>0}.
The running maximum of an absolutely continuous function on a compact interval is absolutely continuous, with derivative x' on its active positive-growth front and zero a.e. elsewhere (on equality sets derivatives coincide a.e.; on strict inequality sets maximum is locally constant). Thus ρ'=1_F x'=1_F 2HZ a.e., and ∫_I dρ=log2. No event counting, no transversality, arbitrary tangencies, pauses or accumulating returns are covered. On F_j H>0. Critical levels do not create an atom because ρ is absolutely continuous.

**EXACT physical identity** (ordinary kinetic energy only):
    ΔE_j = ν∫_(F_j) (1/H) dρ + 2ν∫_(I_j\F_j) Z dt.      (1)
The second term retains every drop, below-front recovery, and plateau. Both terms belong to the same ΔE_j. This is not an estimate obtained by throwing away a sector. It is an exact partition of the same integrand, even when H approaches zero, since (1/H)dρ=2Zdt on F_j. At H=0 the front is inactive; no division there. The front price is strictly positive on any complete record.

Define effective harmonic level speed
    h_j=(log2)/(∫_(F_j) (1/H)dρ).
Since H≤M_j=max_I H_+,
    0<h_j≤M_j,
    ν log2 Σ_j 1/h_j + 2ν Σ_j ∫_(I_j\F_j) Zdt ≤ E(a).   (2)
In particular this improves the earlier maximum-based necessary budget, not adding another independent reserve. One high peak of H at a single time or on a negligible subset of new levels no longer evades a slow majority of new levels. In case H is constant on the active front the two front prices agree; otherwise the harmonic speed is strictly below M_j whenever H<M_j on a positive dρ measure.

## 2. Stronger distribution sieve (all 60 labels in one condition)
For ANY positive threshold B_j define
    f_j(B_j) = (log2)^(-1) ∫_(F_j ∩ {H≤B_j}) dρ ∈ [0,1].
This is fraction of new logarithmic levels, NOT fraction of physical time or fraction of sampled points. From (1),
    ν log2 ∑_j f_j(B_j)/B_j ≤ ordinary energy used on fronts ≤ E(a).  (3)
For B_j=k(j+1), define mean f on each dyadic index block 2^m≤j+1<2^(m+1):
    p_m(k)=2^(−m)∑_{j∈block_m} f_j(k(j+1)).
Then each block costs at least ν log2·p_m(k)/(2k), so
    ∑_m p_m(k) ≤ 2k E(a)/(ν log2), hence p_m(k)→0.       (4)
For EVERY fixed k>0, on a hypothetical infinite record history almost all newly attained logarithmic levels in late dyadic blocks must be traversed with H>k(j+1). This is much more demanding than merely finding one giant H spike on each record. It does not imply a pointwise lower bound on H at every late level. For B_j=k(j+1)log(j+2) the weighted sum in (3) is still finite; e.g. uniform positive fraction on all sufficiently late records is impossible. A sparse infinite subsequence alone does not contradict it.

Equivalent continuous version: use the global ρ=log(running max Z/Z(a)) and same front through all records up to T*. For any B(r)>0 the integral of B(ρ)^(-1) dρ restricted to levels with H≤B(ρ) must be finite (≤E(a)/ν). The critical linear/logarithmic bounds are level-based, no arbitrary discretization. If eventually H≤C(1+ρ)log(2+ρ) on the first-passage front, the integral diverges, excluding an infinite record history. Only need an adequate fraction of front levels, not timewise or recordwise monotonicity. Exact UNSAT implication for every subclass where (3) diverges. No assertion that this happens on all true histories.

## 3. Entire return/revisit price, independently checked by one-dimensional level change
For the same complete I_j, use x(t), not ρ. On x'≠0, x'=2HZ; the one-dimensional area formula gives
    ΔE_j = ν∫_R [∑_{t∈I_j: x(t)=r, x'(t)≠0} 1/|H(t)|] dr
           + 2ν∫_{I_j∩{x'=0}} Zdt.                      (5)
This holds for nonnegative measurable integrands by truncation, even with arbitrarily many crossings. At almost every r∈(0,log2), signed counts of up and down crossings net to one; below r=0 they net to zero. The first rising passage (a.e. in 0<r<log2) is in (1)'s front. All other visits are paid in (1)'s complement, including the complete stationary debit. (5) is a second representation of the SAME E debit, never a new cost to add to (1). Crossing counts alone are insufficient without amplitudes and weights. All pressure and nonlinear terms remain in the full trajectory.

## 4. Signed full-dynamics regeneration on first passage versus recovery
Use h0>0, L(t)=log(max(h0,H(t))/h0). Chain rule gives L'=1_{H>h0}F2/(ZY), including plateau and exact zeros with derivative zero a.e. off the active set. On the active front, x'=ρ'=Y/Z; therefore
    dL/dρ = F2/Y² = β−2
where derivative ratio is used only on F∩{H>h0}, with β=ZY'/Y². Do NOT impose differentiability of L as a function of ρ across inactive time: the same level may persist while H changes.

Exact decomposition across any actual prefix [a,t], with global front F:
    L(t)−L(a)
    = ∫_(F∩{H>h0}) (β−2)dρ
      + ∫_([a,t]\F ∩ {H>h0}) F2/(ZY) ds.                (6)
The second signed term is precisely regeneration and braking during intervals with NO expansion of the record front. It cannot be silently discarded. Repeated recovery, pressure, transport, diffusion and all negative returns remain in the same equation. No dividing by Y=0. β=2 is the early signal. Equation (6) connects that signal to new levels rather than only to raw elapsed time.

Using L counters with initial L(a), let A_F,A_R be cumulative positive parts of the two terms in (6), and B_F,B_R their negative parts; A and B here are new names for time actions, NOT palinstrophy A or kinetic reserve. Then L=L(a)+A_F+A_R−B_F−B_R exactly. For example, on any class where the signed running envelope of L at front points is bounded by log((1+ρ)log(2+ρ))+C, (3) excludes R_inf. A sufficient condition for finite positive return contribution is [F2]_+/(ZY) ≤ C Z on the active complement, since ∫Zdt finite. This bound is NOT proven on the full class. One must attack both terms jointly; arbitrary growth of the second can evade a favorable first-front derivative. The new front condition allows unrestricted large off-front spikes if they do not carry new levels. This is the precise improvement over a criterion relying on max over the whole record, not a proof of the required bound.

## 5. Physical meaning of the required high front speed
With ω=curl u, S=sym∇u, A_v=||∇ω||², P=∫ωᵀ Sω,
    Y=P−ν A_v, H=(P−ν A_v)/(2Z²).
At every new level with H>B, necessarily
    P>ν A_v+2B Z²,
    (P/||ω||²)−ν A_v/||ω||² > B Z.
So (4) requires net enstrophy-weighted stretching, after the actual simultaneous viscous cost, to exceed any fixed linear-in-record-index threshold on asymptotically most new log-levels. A momentary large strain, pressure or P is not sufficient. For comparison the usual Sobolev/Hölder bound |P|≤C Z^(3/4) A_v^(3/4) implies A_v≥c B^(4/3) Z^(5/3) there, and positivity also implies A_v≤C'ν^(−4)Z³. These are simultaneous instantaneous constraints, not a new integrated A_v budget; assuming ∫A_v finite would be circular. Both can be compatible for B~j since Z grows exponentially. The missing information is the full signed deformation/pressure feedback limiting persistent net production on actual newly acquired levels.

For explicit physical evaluation use j=u_tt=DN(u)[u_t]−νLu_t with L=−Δ and N(u) projected nonlinear term. F2=Z(〈Lu_t,u_t〉+〈Lu,j〉)−2Y². Thus (6) involves actual strain, pressure via Leray, viscous terms and their interaction; do not model them independently. No common pressure sign or isolated monotonicity presumed.

## 6. CORE/NEMESIS obligations
- CORE audit (1)–(6), including level sets, stationary segments, returns, h_j≤M_j, dyadic constants, exact normalizations and no double debit. Distinguish exact identities and conditional continuation from an upper bound derived solely from NS.
- NEMESIS: on existing full histories evaluate front and complement separately. For sampled prefixes, compute a declared interpolation estimate and keep previous quality flags. Native endpoint energies versus sum of both costs report defect; do not claim continuum certification without a rigorous intersample enclosure. For each complete record report front log-level fractions, h_j/M_j, complement debit, positive/negative parts of (6), count and coverage of return levels. Open terminal interval remains open. Any sampled high H spike not guaranteed actual maximum; no use of future data for prospective forecasts.
- GENESIS: seek full operator bound on the signed first-front/return L envelope, or more weakly sufficient slow-front fractions. This is one common necessary gate shared by all 60 labels; no multiplication of class IDs. Preserve all earlier W/C/Γ/D3 open terms. **Global regularity remains open.**