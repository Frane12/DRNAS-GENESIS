# Centered H^-1 spectral compatibility, signed shell ledger

Status: exact identities and restricted spectral bounds; global regularity OPEN. No new J_E/A or D3 debit.

Use raw U=||u||²,Z=||ω||²,A=||∇ω||²,c=Z/U,K=UA/Z²,r=UZ/ν⁴, d0=U²/(2ν²Z³), d_H=c d0. On every smooth finite-energy prefix write q=Sω=div(u⊗ω), p_e=P/Z, v=q-p_eω, C=<L^(-1)ω,q>, a=C/U, w=q-aω, G=∇L^(-1)ω, H=∇L^(-1)w, F=∇p_NS⊗ω+2νΣ_j ∂j u⊗∂jω. Then <H,G>=0, ||G||²=U, and ∇L^(-1)q=H+aG, exactly. Set η=d_H||H||², D_H=d0||∇H||²=ζ+δ²/2 (δ=(C-p_e U)/(νZ), ζ=d0||v||²), Ctilde=C/(νZ). Thus physical mean square k_H²/c=D_H/η for η>0; zero η implies w=0 and D_H=0. Gram identity η+Ctilde²/2=d_H||∇L^(-1)q||². The H^-1 field is not q; the subtracted component can carry physical spectral mass.

## Exact moving-shell law

From D_tw + a w - νΔw = -div F - (a²+a')ω, with L=-Δ and Q the row-gradient orthogonal projection,
H_t=-∇L^(-1)(u·∇w)-aH-νLH+QF-(a²+a')G.
For any scalar smooth Fourier weight 0≤φ(k,t)≤1 and Eφ=∫φ |Hhat|²,
(1/2) Eφ' = -aEφ -ν∫φ |k|²|Hhat|²
 + Re∫φ Hhat*·(QF)^hat
 - Re∫φ Hhat*·[∇L^(-1)(u·∇w)]hat
 -(a²+a') Re∫φ Hhat*·Ghat
 +(1/2)∫φ_t |Hhat|².
This uses all phases/polarizations, not modewise absolute values. For φ from an AC adaptive radius, formula holds a.e. for smooth taper; sharp spheres can be obtained by approximation only with the relevant trace/time limit justified. Use complementary weights (φ,1−φ) or any exact partition of unity. Boundary contributions cancel before estimating. Mean-adjustment contribution cancels only over complete partition since <H,G>=0. Pressure/mixed term sums to <H,F_perp>; full transport sums to <HS,H> by integration by parts. The normalized counterpart is obtained by adding (d_H)'Eφ and dividing by 2νc when s=log(U0/U). Moving shell laws therefore retain shared F and transport; no independent energy account can be credited for repeated crossings.

Exact temporal compatibility also has the Duhamel form for original w: w(t)=e^{-νL(t−τ)}w(τ)+∫τ^t e^{-νL(t−σ)}[-u·∇w−aw−divF−(a²+a')ω](σ)dσ, same field and no restart of history; applying ∇L^(-1) gives H. All forcing terms share modes and can cancel in signed shell integral. A shell endpoint bound is not a bound for positive variation or fresh quartic renewal over arbitrary record layers.

## Joint instantaneous low/high estimates

Unitary Fourier convention. q=div T with T=u⊗ω, ||T||_1≤sqrt(UZ). Hence |(∇L^-1 q)^hat(k)|≤(2π)^(-3/2)sqrt(UZ) (Frobenius). For Λ=λ sqrt(c), let subscripts lo,hi denote orthogonal sharp spectral projections. Then
d_H ||(∇L^-1 q)_lo||²≤ λ³ sqrt(r)/(12π²)=g².
Let ε=||G_hi||²/U=U_hi/U, bounded by min(1,1/λ²,K/λ⁴). The last follows from A moment and c² denominator. Put η_lo=d_H||H_lo||², η_hi=d_H||H_hi||². Exact joint subtraction gives
sqrt(η_lo)≤g+|Ctilde|sqrt(1−ε)/sqrt(2).
Also η_hi≤D_H/λ².
Retaining the global projection identity before estimating gives the additional bound
η_lo = d_H Re <H_lo,(∇L^-1 q)_lo> + d_H a Re <H_hi,G_hi>
 ≤ g sqrt(η_lo) + |Ctilde|sqrt(η_hi ε)/sqrt(2).
Thus sqrt(η_lo)≤(g+sqrt(g²+4e))/2 with e=|Ctilde|sqrt(η_hi ε)/sqrt(2). This second bound respects the compensation between shells; it can be strictly better than subtracting unrelated absolute norm bounds, e.g. if high residual or high G share is small. Combine both using minimum. No division at η=0 or zero low/high mass. The low Gq bound can also be integrated over an annulus using Λ₂³−Λ₁³ rather than full ball; the high moment uses lower annular radius. These are pointwise exact estimates for actual solenoidal fields, not independent sources.

A rigorous necessary scale condition follows: η=η_lo+η_hi implies D_H≥λ²(η−η_lo,max)_+. This is diagnostic spectral coercivity; it may be inserted into the already-owned H^-1 storage law, but cannot independently add viscosity to that law. Conversely D_H large says nothing automatic about η large. Even small H low or large μ_H gives no pointwise upper bound for high q: qhat=what+aωhat and H^-1 normalization suppresses large k.

## Remaining closure

The exact shell law includes signed forcing from shared F, transport, mean adjustment (which only cancels globally), and moving shell boundaries. Neither low-shell bound nor Gram identity forces a sublinear total fresh HHHH renewal along bounded-K record layers. In that branch r can grow arbitrarily: g²~λ³ sqrt(r), so fixed λ does not bound low H uniformly, and adaptive λ produces boundary flux that must be retained. No assumption of lower U, bounded future r, fixed cascade direction, or constant record-layer duration was used. A purported cumulative gain must actually control the joint time-integrated signed shell/renewal source on the same trajectory, not separately bound q and H or repeat the global viscosity term for each crossing. Existing higher HHHH renewal obstruction is unchanged.
