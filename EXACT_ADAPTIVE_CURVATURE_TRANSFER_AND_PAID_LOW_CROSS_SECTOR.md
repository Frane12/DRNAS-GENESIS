# Adaptive curvature-band transfer, paid low/cross block, and same-history regeneration obstruction

Status: PROVED exact signed moving Fourier/physical transfer identities and uniform cumulative upper estimate for the actual low plus cross part of centered higher viscous source within the existing J' log-Hessian reaction. OPEN high-high signed recurrence and original critical I_b transfer. No new J_E/A or 3D3/4 debit. No arbitrary K growth, minimum episode duration or independent renewal assumption.

Raw U=||u||²,Z=||ω||²,A=||∇ω||², ρ=|ω|²/Z, r=ρ+ε, v=log r with fixed ε>0. Let b=log(1+ρ/ε)≥0, B=∫ρ b≥0, W=b−B; derivatives of b and v coincide. This constant choice matters in estimates that use b,B≥0. H=∇²ω (vector-valued Hessian), V_h=(2ν²/Z)∫W|H|². The actual J' identity of earlier Fisher covariance note already contains −ν²∫r|Hess v|²; below use a fixed strict fraction of this term ONCE, not any other previously reserved budget.

## 1. Full actual adaptive Fourier and weighted physical transfer

Take smooth real radial cutoff χ(s)∈[0,1] equal one on 0≤s≤1, zero for s≥2. Let K(t)>0 AC on each smooth prefix, not necessarily monotone, P=P_K multiplier χ(|k|/K), Q=I−P, H_L=P H,H_H=Q H. Thus H_L+H_H=H exactly (smooth overlap allowed). Write actual Hessian vorticity equation from full NS:
 (D_t−νΔ) H_ij=F_H,ij=∂ij q−Σ_l[A_{li}H_lj+A_{lj}H_il+(∂ij u_l)∂lω], q=Sω.
Actual q satisfies (D_t−νΔ)q=−div F_tensor with actual pressure/mixed tensor from prior note; differentiating source later must keep it. The band equations are
 (D_t−νΔ)H_L=P F_H+G_K, (D_t−νΔ)H_H=Q F_H−G_K,
 G_K=[u·∇,P]H+P_t H.
The motion symbol is −χ'(|k|/K)|k| K'/K². In unitary Fourier convention,
 ([u·∇,P]H)^hat(k)=i(2π)^(-3/2) ∫[û(k−l)·l][χ(|l|/K)−χ(|k|/K)] Ĥ(l) dl.
No dropping phases or replacing moving-boundary term by a favorable sign. A sharp cutoff is available for instantaneous decomposition; its time derivative is a surface distribution only under justified spectral trace/limit, so smooth cutoff is preferred for evolution.

For W=b−B, define E_L=½∫W|H_L|², E_H=½∫W|H_H|², E_X=∫W H_L:H_H. These are signed, not positive energies. Exact physical transfer:
 E_L'=∫W H_L:P F_H+∫W H_L:G_K−ν∫W|∇H_L|²+½∫(D_tW+νΔW)|H_L|²;
 E_H'=∫W H_H:Q F_H−∫W H_H:G_K−ν∫W|∇H_H|²+½∫(D_tW+νΔW)|H_H|²;
 E_X'=∫W(H_H:P F_H+H_L:Q F_H)+∫W(H_H−H_L):G_K
       −2ν∫W ∇H_L:∇H_H+∫(D_tW+νΔW)H_L:H_H.
Here D_tW+νΔW=2νΔv+ν|∇v|²+2g/r−B' exactly, with g=f−k̄ρ as before. Sum of three identities is the original weighted total Hessian storage derivative, and all G_K fluxes cancel only in that sum. Multiplication by W is spatially nonlocal in Fourier, coupling actual mode pairs by Ŵ(k−l); B constant contributes its diagonal distribution. Pressure/strain and actual transfer keep both signs. Motions across arbitrary many overlapping or resumed cutoff intervals are already included in one AC ledger, not independent episodes.

## 2. Positive low diagonal is genuinely controlled

V_h exact split =2ν²/Z [∫W|H_L|²+2∫W H_L:H_H+∫W|H_H|²]. Retain actual negative contributions. W_+≤b and ∫b≤ε^-1. More strongly for integer p≥1, log(1+x)^p≤p! x, so ||W_+||_p≤p ε^-1/p. Fourier Bernstein from support |k|≤2K gives ||H_L||₂²≤C K⁴ Z, ||H_L||∞²≤C K⁷Z. Interpolating with q=p/(p−1),
 (2ν²/Z)∫W_+|H_L|²≤Cν² p ε^-1/p K^(4+3/p).
Choosing p comparable to log(e+K/K_ref), with fixed K_ref>0 in frequency units, yields bound C_{ε,K_ref}ν² K⁴ log(e+K/K_ref). Thus an actual growing/declining cutoff satisfying
 K(t)^4 log(e+K(t)/K_ref)≤C[1+Z(t)/Z0]
has uniformly finite cumulative upper low diagonal by the existing energy ∫Zdt≤U0/(2ν). Units may be included in fixed C. E.g. smooth K=f(Z) with near Z^1/4/log^1/4 scale, no monotonicity assumed. For fixed K simply finite T. No derivative term omitted in evolution (see §1); this instantaneous estimate itself does not differentiate K.

## 3. Actual cross contraction and one-owned log-Hessian payment

Integrate by parts twice over high-curvature component with complete spatial decay/justified prefix cutoffs:
 ∫W H_L:H_H
 =∫ω_H·[W Δ²ω_L+2∇v·∇Δω_L+Σij(∂ijv)∂ijω_L],
 ω_L=Pω,ω_H=Qω.
Here constant −B contributes −B∫ω_H Δ²ω_L=−B∫χ(1−χ)|k|⁴|ω̂|²≤0 because B≥0, χ∈[0,1]; for sharp orthogonal cutoff zero exactly. Keep this actual favorable term (or upper-bound it by zero), not assume smooth projections orthogonal.

Use ||ω_H||₂≤√Z and ||b||₄≤(24/ε)^(1/4). Zero-order b term:
 (4ν²/Z)|∫b ω_H Δ²ω_L|≤Cν² ε^-1/4 K^(23/4)√(U/Z),
by Hölder 4,2,4 and Bernstein ||Δ²ω_L||₄≤C K^(23/4)√U (five derivatives of u and L⁴). All bounds valid at fixed K, or adaptive instantaneous K. If Z small use instead derivative-four bound with √Z to avoid reciprocal Z (bounded K below).

For Hess v cross, introduce actual nonnegative H_f=∫r|Hess v|². Cauchy/complete-square against fraction θ_1 of the EXISTING ν² H_f yields
 (4ν²/Z)|∫ω_H Σij H_L,ij ∂ijv| ≤θ_1 ν² H_f+(4ν²/(θ_1 Z²))∫ |ω_H|² |H_L|²/r.
Using ω_H=ω−ω_L, |ω_H|²/r≤2Z+2|ω_L|²/ε. Also ||ω_L||∞²≤C K⁵ U, ||H_L||₂²≤C K⁶ U, hence cost ≤Cν²/θ_1 [K⁶ U/Z+K^11 U²/(ε Z²)]. An alternative no reciprocal-Z estimate using ||H_L||∞²≤C K⁷ Z and ∫|ω_H|²/r≤Z/ε is Cν² K⁷/(θ_1 ε).

For grad v cross, exact Fisher interpolation I=∫r|∇v|²=−∫ρ Δv (constant ε background not integrated) and ∫ρ²/r≤1 imply I≤sqrt(3 H_f). Thus
 (8ν²/Z)|∫ω_H ∇v·∇Δω_L|
 ≤Cν² H_f^(1/4) [K⁸ U/Z+K^13 U²/(ε Z²)]^(1/2),
using ||∇Δω_L||₂²≤C K⁸U and same ω_H bound. Young with powers 4 and 4/3 against another θ_2 ν² H_f gives cost C_{θ_2}ν² [K⁸ U/Z+K^13 U²/(ε Z²)]^(2/3). Alternative small-Z Bernstein no reciprocal cost C_{θ_2}ν²K⁶ ε^-2/3. These are exact actual cross integration and one-owner upper estimates, not an arbitrary extra dissipation. Choose θ_1+θ_2<1 and RETAIN remaining (1−θ_1−θ_2) ν² H_f negative in J'. Do NOT simultaneously use full log-Hessian for any other absorption.

For large Z≥Z0, U≤U0 and K^4≤C(1+Z/Z0) from chosen slow cutoff, powers of Z in three cross costs above are at most 15/16 (zero-order), 3/4 (Hess), 5/6 (gradient), with fixed parameter constants. Each integrates by ∫(1+Z)dt over finite T. For Z<Z0 K bounded and no reciprocal-Z alternatives apply. Thus entire low diagonal plus actual cross upper bound, cumulative on full history, is paid with only selected fraction of its already-owned J' log-Hessian reaction and known energy. No new positive weight on ¾D3. High-high ∫W|H_H|² remains fully signed. This genuinely shrinks the uncovered curvature source to frequencies above a slowly adaptive near-Z^1/4 cutoff, but does not close high recurrence or original I_b.

## 4. Same-fluid renewal and overlap obstruction

For actual velocity high band Q(t)u, exact Duhamel
 Q(t)u(t)=e^(−νL(t−t0))Q(t0)u(t0)+∫t0^t e^(−νL(t−s))[Q(s)N(s)+Q'(s)u(s)]ds,
 N=−P_Leray[(u·∇)u].
No mode is reset when Q changes; old inherited homogeneous part and all regenerated terms may interfere coherently. Signed band energy
 ½ d||Q u||²/dt+ν||∇Q u||²=<Q u,Q N>+<Q u,Q' u>.
Fixed K gives bounded cumulative signed net transfer by existing energy and endpoints, not its positive variation. Moving K introduces actual derivative flux (and smooth overlap if comparing low/high partition); full original energy cancels that flux only when true cross storage retained. The high curvature observable requires three derivatives of velocity, whereas this band energy supplies none or one dissipative derivative. High curvature can have tiny lower velocity/enstrophy stores, as actual orthogonal packet shows.

The proved orthogonal packet response at t~K^-2 has J′~K exp(−2νK²t) and positive integral ~1/K for a family of different data. It does NOT imply a summable series for arbitrary regenerated K_j of one trajectory: K_j may grow arbitrarily slowly, repeat, or overlap; cross old/regenerated modal products do not have a prescribed sign. The present low/cross estimate controls all low and a growing slow-frequency band without assumed episode count, but high-high forcing still requires a genuine same-history nonlinear regeneration bound (including QN, moving projector and centered W correlations). Neither fixed K energy nor the one-packet viscous impulse supplies that missing bound. GLOBAL REGULARITY — OPEN.
