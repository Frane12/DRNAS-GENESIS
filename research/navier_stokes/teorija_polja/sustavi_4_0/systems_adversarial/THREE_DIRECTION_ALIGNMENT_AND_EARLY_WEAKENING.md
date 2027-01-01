# Signed three-direction handoffs: future stretching and early weakening
2027-01-01. Same full unforced 3DNS; follow bf32d630. ¾D₃ untouched. GLOBAL REGULARITY OPEN.

## 1. Three components determine future production, not merely present amplitude
At a material point where W=|ω|²>0, write χ=ω/|ω|, local strain eigenbasis e_i, w_i=e_i·ω, f_i=w_i²/W (∑f_i=1), a=χᵀSχ=∑λ_i f_i. Let h=ν ω·Δω/W, g_i=ν e_i·Δω. Along a simple-eigenvalue frame use exactly the signed exchanges J_ij of bf32d630:
 D_t f_i=2(λ_i−a)f_i+(2/W)∑_{j≠i}J_ij+2(w_i g_i/W−h f_i).
This includes all three components, each fraction changing even if W grows. No autonomous direction and no independent budgets. Their sum is identically zero. Current log amplitude derivative D_t log W=2(a+h). Along regular material trajectory, log(W(t)/W(s))=2∫_s^t(a+h) without dropping returns, on W>0 intervals.

Differentiate the effective stretching a:
 D_t a=Σ_i f_i D_t λ_i+2 Var_f(λ)+(2/W)Σ_{i<j}(λ_i−λ_j)J_ij
       +2[Σ_i λ_i w_i g_i/W−a h].
Weights λ_i−λ_j exactly cancel inverse gaps in the paired J. For actual B_ij=e_iᵀ[D_t S]e_j at i≠j, (λ_i−λ_j)J_ij=w_i w_j B_ij. The frame part exactly reconstructs off-diagonal contraction of each source; the eigenvalue derivative gives the diagonal contraction. In particular:
  pressure (diagonal + all paired handoffs) = −χᵀHχ;
  intrinsic O² contribution to eigenvalue derivatives = W/4(1−∑f_i²);
  its own paired frame handoff = −W/4(1−∑f_i²).
The latter two cancel *exactly*, not empirically, because Oω=0. Viscous eigenvalue and frame source together reconstruct νχᵀΔSχ. Consequently the combined, gap-free identity (also direct differentiation in physical coordinates) is
 D_t a = −a²+Var_f(λ)−χᵀHχ+νχᵀΔSχ
         +2ν[Δω·Sω−a ω·Δω]/W.
Var_f(λ)=|Sχ|²−a² remains meaningful at eigenvalue collisions. This is equivalent to known normalized vortex stretching identity, but the explicit 3-direction material ledger identifies the source of each term. Do not separately charge its diagonal and reconstructed full contractions. On W=0, retain undivided polynomial identities rather than divide by W. No assumption of universal pressure or geometry sign.

## 2. Concrete local early-weakening example, exact radicals/rationals
On the actual full 3D periodic point of bf32d630 with ν=.01, ω=(2,0,1), W=5, Sω=(0,−1,1):
 a=1/5,
 D_t(W/2)=9/10>0,
 Var_f(λ)=9/25,
 −χᵀHχ=−11/15.
The three-direction pressure handoffs contribute −3/5 to D_t a, while the diagonal eigenvalue pressure contribution is −2/15. Intrinsic rotation contributes −3/5 via the handoffs and +3/5 in eigenvalue changes, exactly zero net. For νΔS, paired transfer +.004 and diagonal −.004 cancel; the actual direct viscous direction term is −1/250. Hence
 D_t a=−1/25+9/25−11/15−1/250=−313/750≈−.417333.
This proves an instant with growing local vorticity amplitude but declining effective stretching. Actual transverse redistribution supplies most of the pressure-induced weakening on THIS field and point. Do not call it a certified future reversal, merely a physically meaningful precursor. Strict signs persist for a short interval on the genuine NS local solution and on compact R³ cutoff fields by the Hessian convergence in bf32d630. Opposite pressure/geometry signs possible on other fields; no universal precursor asserted.

## 3. Global weight and migrating zones: avoid false implication from local weakening
Write X=∫W, α=(∫W a)/X. In divergence-free transport, where the normalized expressions make sense, the exact global relation is
 α' = (1/X)∫W D_t a + (2/X)∫W(a−α)(a+h).
It follows by differentiating ∫ω·Sω and X, with undivided quantities at W=0. The covariance term accounts for moving vorticity weights: weakly stretching particles may disappear while others strengthen. Thus local negative D_t a is not sufficient for global negative α'. With true material masks, include D_tχ_zone in numerator/denominator and all viscous boundary flux; sum partitions before deciding global signs. Link to C_r and active maximum radius from de7c6348: pressure may change direction without adding kinetic energy; concentration may persist if another zone/axis replaces the donor. Need measure *same history* of all three signed handoffs, current and future effective stretching, actual weighted covariance, relative transport and viscosity. This closes the pointwise accounting without eigenvalue-gap singularities but leaves a temporal regeneration mechanism OPEN.

DOKAZANO: paired handoff cancellation of eigenvalue gaps, exact intrinsic rotation cancellation and legal local growth/weakening coexistence. OTVORENO: duration and recurrence in actual full fluid and associated A/B cumulative bound. No ¾D₃ use.
