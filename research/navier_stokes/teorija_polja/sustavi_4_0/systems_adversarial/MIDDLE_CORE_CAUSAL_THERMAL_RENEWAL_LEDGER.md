# DRNAS — srednja jezgra: stvarna vremenska obnova bez nove rezerve
31.12.2026. **GLOBAL REGULARITY — OPEN.** Same [MID-OUTPUT](MIDDLE_WINDOW_REMOTE_OUTPUT_RECEIVER_GATE.md) core and [RECORD-CLOCK](FIRST_PASSAGE_RECORD_NORMALIZED_WINDOW_CLOCK.md) target. No additional curvature allocation. The physical heat-memory part of the actual retained donors can be removed with an integrable old-memory error even with the remaining receiver masks and all returns. Only their fresh causal nonlinear contribution has to be controlled. This is not a bound on the number of renewals. Protected ¾D₃ untouched.

## 1. Actual time history, not fitted phases
Fix a smooth unforced R³ NS prefix starting at a with Z(a)>0, ending at any t<T*, with finite candidate horizon T. As before E=||u||₂²/2, Z=||ω||₂²/2, n=ω/√(2Z), μ=α+2νλ, α=Z′/(2Z). Put Z_R=max_{a≤v≤t}Z(v), ρ=log(Z_R/Z(a)), A=μ√Z/Z_R^(3/2), J_R={A>h₀}. Thus on J_R,
    μ > h₀ Z_R^(3/2)/√Z ≥ h₀ Z_R.
Use the existing donor masks: actual mid velocity frequencies above K∝(1+Z/Z_ref)^(3/10) and below the dyadic cap M. Choose the permissible prior M,N bounded by C_data(1+Z/Z_ref) with fixed dimensional scales included, N≥8M; their actual values are not new cutoffs in this report. K has a positive fixed lower bound. Let P_mid(t) be the actual mid velocity projection at the CURRENT time, support |ξ|≥K(t) (if a shell-edge convention has a factor two, use its true lower support in K).
Set finite dimensionless record D_R=2+Z_R/Z_ref. Define age and ancestor
    θ(t)=8 log D_R/(ν K(t)²),     s(t)=max{a,t−θ(t)}.
Freeze the present P_mid(t) across this one Duhamel identity; do not differentiate it. The exact full Leray equation gives
    u_mid(t)=o(t)+f(t),
    o(t)=P_mid(t)e^{ν(t−s)Δ}u(s),
    f(t)=−P_mid(t)∫_s^t e^{ν(t−v)Δ} P div(u⊗u)(v) dv.      (1)
P is the full Leray projector of R³. Equation (1) retains actual transport and nonlocal pressure; it is not an evolution equation for an artificially isolated band. The whole-field forcing inside the integral includes all donor bands and their cross terms. No independence of different overlapping windows is assumed.

## 2. Old memory is small in the actual gradient norm
Let e_o=||∇o||₂ and e_f=||∇f||₂. By Fourier heat attenuation and the actual ancestral enstrophy,
    e_o ≤ sqrt(2 Z(s)) exp(−νK²(t−s)),
    e_f ≤ sqrt(2Z)+e_o.                                  (2)
If s=t−θ≥a then e_o≤sqrt(2 Z_R) D_R^(−8)≤C_data D_R^(−15/2). This uses the running record rather than a false assumption that today is a first-passage point. On the other branch s=a, any t≥a+δ (fixed 0<δ within the initial local regular interval) satisfies
    e_o≤sqrt(2Z(a)) exp(−νδ K(t)²).
It decays faster than any power of 1+Z/Z_ref as Z→∞. In the compact early prefix [a,a+δ], smooth local existence provides finite bounds for all quantities used here. No hypothetical future values were used. Equations (1)–(2) are pointwise decompositions of the very same mid field even when returns occur or cutoffs move.

## 3. Preserve the same pressure and receiver masks when removing the old donor
Write S_mid=S_o+S_f. In T=S_mid²−H_mid, expand the raw strain square and each previously retained ordered Poisson donor pair by (1). Let T_f consist ONLY of the f–f coefficient terms, with the original selected donor/output pair masks, not the Hessian of a new autonomous fluid. Let T_o=T−T_f contain all terms with at least one old factor, including o–f, f–o, o–o. The S_mid term in the gradient commutator is similarly S_f+S_o.

Uniform per-output shell estimates:
    ||P_q T_o||∞ ≤ C q³ e_o(e_f+e_o),
    ||P_q S_o||∞ ≤ C q^(3/2) e_o.                        (3)
For the raw strain term use Fourier Cauchy–Schwarz. For the actual remaining pressure masks, use the same gradient-product order-zero pressure-Hessian multiplier and the grouping in MID-OUTPUT. Comparable donor shells: finite relative neighbors, Cauchy–Schwarz yields product of old and fresh gradient ℓ² norms. Unequal shells: maximal m≈q and only boundedly many maximal shells; group the precisely selected lower donor union per q,m and order, whose gradient norm is bounded by the whole respective old or fresh gradient norm. This handles both orientations of old and fresh separately and counts the diagonal once. Thus (3) holds without an artificial count of donor pairs. The output support is still below 4M because o and f have the same current donor mask.

There is an extra issue: MID-OUTPUT's remaining receiver masks depend on the pair and output. We cannot simply use an unmasked T_o contraction as an absolute estimate. For each q group actual receiver pairs by largest dyadic shell r and order, splitting at the finite thresholds L,H,N if necessary. At least one receiver is ≥L and both are ≤N. For fixed q,r and each ordered mask, the permitted smaller receiver shell union has L² norm ≤1 by orthogonality (gradient norm ≤N). The larger shell has L² norm ≤||P_r n||₂, gradient ≤N||P_r n||₂. All previous receiver gates select such shell unions, including the q>Q(r) condition and the disjoint low-far mask; diagonal once, both orders where distinct. There are finitely many groups per r. Since r ranges from ≥L/2 to ≤N, the sum of ||P_r n||₂ is bounded by sqrt(C[1+log(2+N/L)]) by Cauchy–Schwarz and finite mask overlap. Sum (3) over q<4M geometrically. Consequently the entire remaining old-containing signed contribution B_o to the T and commutator contractions in R_core obeys
    |B_o| ≤ C sqrt(1+log(2+N/L)) [
                M³ e_o(e_o+e_f)+ν M^(3/2) N² e_o ].      (4)
All shared radial terms and already allocated curvature squares remain unmodified. In particular NO replacement of the full negative −σ_mid² by −σ_f² is made; their mixed contribution has not been silently lost. This is an upper comparison in the existing ledger, not another dissipation claim.

## 4. Integrable old-memory error through all active record returns
On J_R, μ>h₀Z_R≥h₀Z(a)>0, μ√Z>h₀Z_R^(3/2), hence the prior
    L=min{N,(a_p μ)^(1/3)/4,(b μ√Z)^(2/7)}
is bounded below by a strictly positive data constant (a_p denotes the original pressure cutoff constant, distinct from the initial time a). Also M,N≤C_data(1+Z/Z_ref)≤C_data D_R. On the branch s=t−θ, (2)–(4) yield
    |B_o| ≤ C_data D_R^(−4) sqrt(log(2+D_R)),
    |B_o|/μ ≤ C_data D_R^(−5) sqrt(log(2+D_R)).
On the s=a branch for t≥a+δ, the attenuation in (2) beats the polynomial M,N, e_f and sqrt(log(2+N/L)) in (4), so |B_o|≤C_data uniformly even if the current Z is far below the running record. After division by μ it is at most C_data/ D_R (constants depend on Z(a),Z_ref,h₀). The short initial prefix has finite data-controlled bounds. Combining both cases,
    ∫_{J_R∩[a,t]} |B_o|/μ dv ≤ C_data(T−a),              (5)
with a finite constant allowed to depend on the fixed local prefix and chosen thresholds. On any late tail starting beyond a+δ with Z_R≥Z_R(t₀)→∞, the integrand is at most C_data/(2+Z_R(t₀)/Z_ref), so the entire old-memory error on that tail tends to zero. Even without Z_R growth, its tail on a finite maximal interval tends to zero by absolute integrability. This uses finite time and heat attenuation, not a budget for ∫X² or D₃. All actual disjoint returns are covered by the same estimate, no count of windows.

## 5. The remaining temporal work is explicitly a fresh, same-history integral
Define R_fresh=R_core−B_o, i.e. evaluate exactly the retained T/commutator masks using T_f,S_f and retain the original full radial term and all remaining negative squares. This is an identity of the already upper-bounded numerator, with full actual n even in those fresh contractions. From (5),
    ∫_{J_R} R_core/μ ≤ ∫_{J_R} R_fresh/μ + finite old-memory error.

Each f(t) in that expression is the single exact Duhamel integral (1). The quadratic pressure/strain part is therefore a signed two-time contraction of the actual full source on [s(t),t]², with the same current masks and two actual heat propagators; commutator part is the corresponding linear-in-source integral. For clarity write V(t,v)=−P_mid(t)e^{ν(t−v)Δ}P div(u⊗u)(v). Then, at fixed t, the retained raw coefficient contraction's bilinear form B_t (all actual donor/output/receiver masks) and commutator linear form C_t satisfy
    B_t(f,f)=∫_s^t∫_s^t B_t(V(t,v),V(t,w)) dv dw,
    C_t(f)=∫_s^t C_t(V(t,v)) dv.                          (6)
Fubini is justified on a smooth finite prefix, with current bounded upper cutoff and finite lower cutoff. B_t is the full pre-existing signed T contraction, not the absolute value of each term; C_t is the pre-existing retained strain pairing. Equation (6) does not normalize or replace the velocity phases at past times. Neither negative square is integrated anew. This is the precise time-renewal target: the fresh double-time work less the actual radial and curvature/orthogonal losses, not a sum of independent single-record source costs.

The sufficient global upper bound remains
    ∫_{J_R} R_fresh/μ dt ≤ 3ρ/2 + log[(2+ρ)log(2+ρ)] + C_data
on the stipulated divergent-weight first-front set, or the corresponding excess of the currently active component with completed components booked by exact R_exact. **OPEN.** Long-lived old thermal state cannot supply unbounded work by this estimate; the actual fresh source CAN repeatedly regenerate and its overlapping integrals may retain constructive signs. We have neither proved their decorrelation nor assumed that a donor is spent after one use. Next attack must apply the actual NS source evolution inside (6) with its same transverse, pressure and mixed-time terms, not split further spatial sectors or add any reserve. No new simulation or proof of global regularity. ¾D₃ netaknuto.
