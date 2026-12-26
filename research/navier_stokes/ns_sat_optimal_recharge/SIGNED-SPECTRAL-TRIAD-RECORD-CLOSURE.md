# Signed spectral P′ — exact triad-rate causal ledger and closed growing low-rate sector
24 Dec 2026. **Exact partial closure of the same P′ remaining in JOINT-VISCOUS-RECORD-DEBIT.** No assumption of instantaneous negativity, monotone cascade or global regularity. R³ identities are on admissible smooth rapidly decaying prefixes, or periodic mean-free smooth fields; normalize Fourier transform/volume consistently.

## 1. Genuine signed triads, all generated modes retained
Write A=−Δu=curl omega, b=u×omega, N_k=Π_k b_hat(k), where Π_k is the orthogonal solenoidal projector. Full NS gives u_hat′(k)=N_k−ν|k|²u_hat(k). The pressure is the potential part removed by Π_k, not an independently varied tensor. P=∫A·b=∫A·Πb. In Fourier coordinates, for a+b+c=0 the ordered cubic contribution is (up to the fixed Fourier normalization)
    p_(a,b,c)=|a|² Re[u_hat(a)·(u_hat(b)×(i c×u_hat(c)))].
Include the entire ordered triple set, or equivalently symmetrize over permutations with the correct multiplicities. Dot product is bilinear here; u_hat(−a)=conj u_hat(a) accounts for reality. All triads involving a fixed mode can contribute. No interaction is suppressed in the underlying PDE.

In an unordered triple, transfer terms with equal final omega factor cancel in the SUM of the energy transfers by the antisymmetry of scalar triple products. Pressure projection does not add direct mode energy work, since a·u_hat(a)=0. Thus ∑_roles e_transfer=0 exactly. For P one weights by the squared receiving wavevector:
    p_tau = ∑ |a|² T_a = ∑ (|a|²−κ²) T_a
for ANY common κ², with all permutations/multiplicities included. Equal-radius triads have p_tau=0 identically for every solution state; their derivative also vanishes. Energy exchange among equal-radius modes can still change other interactions, so do not delete those modes or their actual dynamics.

Define Λ_tau=|a|²+|b|²+|c|². Exact derivative of the cubic polynomial:
    p_tau′= n_tau−ν Λ_tau p_tau.
Here n_tau is the SUM of replacing each of the three velocity factors, once, by its actual full nonlinear N including the curl on the omega factor. n_tau is quartic in the same velocity; it includes pressure projection and interaction with ALL other triads. This is not a closed independent triad ODE. Triads of equal Λ can be aggregated SIGNED before any estimate, since they share the very same heat factor. In particular P′visc=−ν∑Λ p_tau, of either sign. Positive occurs if negatively signed production is preferentially damped at high Λ, as the exact 24-mode witness demonstrates. This is not production of kinetic energy by viscosity.

Exact rational certificate for that same initial field: 16 unordered signed triples, 0 energy-balance defects, total P=60032, P′visc=7066624/29175. Signed rate aggregates (Λ:P) are 4:−5120, 6:+73728, 64:+640, 96:−9216. Every term's viscosity is −νΛ times its SIGNED P. The paired direct P′ H′ certificate on the whole same field was previously archived. No claim these signs persist.

## 2. Positive causal memory kernel, with signed sources and exact boundary allocation
From JOINT-VISCOUS-RECORD-DEBIT.md use dμ(s)=dL(s)/(2M(s)²)=−dw_t(s). Exactly
    J_r(t)+∫_0^t D dμ = ∫_0^t P dμ .
This is the same production-source ledger, including the initial P seed and original D debit; not a new independent reserve. D includes the already identified exact mean-frequency and variance parts. Substitute forward Duhamel for each triad:
    p_tau(s)=exp(−νΛ_tau s)p_tau(0)
                +∫_0^s exp(−νΛ_tau(s−r)) n_tau(r) dr .
Signed summation and Fubini on smooth prefixes yields
    ∫ P dμ = ∫_tau p_tau(0) K_(t,Λ_tau)(0)
               +∫_0^t∫_tau n_tau(r) K_(t,Λ_tau)(r) dr,
    K_(t,Λ)(r)=∫_[r,t] exp(−νΛ(s−r)) dμ(s)>=0.
All positive and negative n_tau enter the SAME exact kernel at the same rate Λ; no arbitrary time reversal or signing tensor independently. In periodic case sum over discrete rate classes; on R³ integrate over triads/rate pushforward. Absolute convergence and exchange on compact smooth rapidly decaying prefixes follow for sufficiently high Sobolev regularity; no uniform derivative bound beyond the smooth prefix is assumed.

Unconditional kernel estimate: K<=w_t(r)=(M(r)^−2−M(t)^−2)/4. Also the standard full-domain bound P≤C Z^{3/4} A2^{3/4} with A2=||∇omega||² follows from Hölder, boundedness of the strain Riesz transforms on L³ and Sobolev interpolation. Maximizing C Z^{3/4} A2^{3/4}−ν A2 gives H<=C'ν^-3 Z³. Hence dμ/ds=H/Z³ on advancing records and zero elsewhere is bounded by C'ν^-3. It follows
    K_(t,Λ)(r) <= min(w_t(r), C'ν^-4/Λ)     (Λ>0).
This is a rigorous additional heat-memory decay estimate in the actual record measure, independent of future record durations. It does NOT bound unrestricted recent quartic source: integrating |n_tau| independently would destroy cancellations and may exceed the energy class.

## 3. Closed growing sector and finite initial history, disjointly accounted once
Choose R_* >0 fixed from initial data and viscosity; let R(L)=R_* exp(4L/9)(1+L)^{2/9}. Introduce smooth 0<=θ<=1 equal 1 for Λ≤R(L)^2, zero above 2R(L)^2. In the action integral split using θ at the OBSERVATION time s, not at an arbitrary independently selected birth time. This is merely a signed partition of the action; no modes removed from the evolution.
For P_low(s)=∫ θ p_tau, all three wavevectors have size O(R). Bound the signed aggregate after cancellation via Young:
    |P_low| <= C R³ ||u_hat_{|k|≤sqrt(2)R}||_1 ||u_hat||_2²
            <= C R^{9/2} (2E0)^{3/2}.
This is one estimate on the already combined low-rate production, not separate |P′| bounds on its pressure, strain and diffusion. Therefore the exact low contribution
    ∫ P_low dμ <= C(u0,ν,R_*) ∫_0^{L(t)} (1+L) dL = O(1+L(t)²).
The result holds for arbitrary reactivations; θ is evaluated after every actual record increment and can keep growing. If differentiating P_low, its moving-rate exchange ∂_tθ p_tau must be retained with opposite sign in the high complement; no boundary credit. Using dμ directly avoids such derivative bookkeeping.
For P_high alone use the earlier Duhamel identity, with K^hi_(t,Λ)(r)=∫_[r,t](1−θ(Λ/L-dependent R(s)^2)) exp(−νΛ(s−r)) dμ(s). Same nonnegative kernel bound. The INITIAL contribution in this high portion is bounded once by w_t(0) times the positive variation of the signed initial rate measure (aggregate exact equal-rate cancellation first). For rapidly decreasing smooth initial u0 that variation is finite by Fourier decay. Do not separately take credit for the initial low portion already handled by the low action.
Thus the entire growing low-rate action, initial history of the high portion and full −D′ block have explicit cumulative control. This is a genuine removal of parts of the SAME remaining P′ source, not a purported equivalent unconstrained new lemma. One remainder persists: signed **new nonlinear quartic sources** feeding high-rate triads at advancing observations. They may also transfer into the low sector over time; the actual observation-time cut accounts for the crossing. The causal kernel includes every off-record recharge and delayed compensation. Its 1/Λ decay alone does NOT yield the required universal quadratic signed cumulative bound. Retain the exact variance D debit and joint pressure/deformation source; no independent use of that same D.

## 4. Numerical same-field signed shells
See companion low-ν rank3 N256-extreme-primary-audit/signed-spectral-Pprime. Unlike the algebraic rate groups above, those shells are **output |k| bins**, not triad Λ, which should not be conflated. Full projected nonlinear tangent and viscosity tangent are decomposed per output, including generated outputs outside the retained velocity cube. On actual accepted .10 → .11 states the intermediate radial [4,8) total H′ changes sign +58415.57 → −8737.70, [2,4) stays negative, [8,16) and [16,32) remain strongly positive; highest [64,128) is smaller but not all fine scales negligible. The separate nonlinear and viscosity shell sums reproduce the full tangent. Physical pressure P′ reverses sign, yet full H′ positive and no observed shutdown. Both exact triad witness and same-state shell readouts reject a universal instantaneous sign of viscosity. Numerical agreement does not imply uniformity for arbitrary numbers of records.

## Status
Proved: triad energy exchange cancellation, signed rate evolution, positive causal kernel with unconditional inverse-rate damping, growing low-rate quadratic budget, finite initial high history, exact record debit for −D′. Still open: unrestricted accumulated high-rate **new** nonlinear signed source net of retained D and other existing cancellations. This is the original physically relevant cumulative gap, not a proof of global regularity.
