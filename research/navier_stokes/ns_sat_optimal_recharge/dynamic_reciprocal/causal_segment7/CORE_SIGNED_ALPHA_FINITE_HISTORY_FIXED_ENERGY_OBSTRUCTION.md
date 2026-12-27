# CORE — real finite NS histories make signed-alpha accumulation arbitrarily large at fixed energy and viscosity

27 Dec 2026. **DOKAZANO**: no uniform upper bound for I(t)=∫_{χ>1}(α−2)dlogZ depending only U(0), viscosity and a fixed finite horizon, even with exact local full NS trajectories from actual compact smooth solenoidal R³ data and χ(0)≤1. This is a family of different initial data, NOT one singular or infinitely regenerating fluid, and does not refute an upper bound depending on the entire u₀. No new J_E/A or ¾D₃ debit. 

## 1. A fixed real pressure-bearing seed beginning at Y=0 with Y'>0

Use the full periodic 2D3C shear seed of CORE_EFFECTIVE_ALPHA_POSITIVE_Y_REACTIVATION.md (8c0a997): U=54,Z=88,A=412,P=90, Y=90−412ν, Y'=936−3780ν+7016ν² from exact full projected time jet. At ν*=90/412, Y=0 and Y'>0. As in that note, add a sufficiently small genuine 3D pressure-bearing trigonometric perturbation (preserving divergence zero), retain strict positivity of P and Y' evaluated at the positive ratio ν=P/A. The pressure source can be made genuinely nonzero by a generic small such perturbation; the perturbed fields/polynomial jets depend continuously on its amplitude. Apply the same finite-jet compact localization: envelope a periodic vector potential, take the curl, let core size grow with small relative transition, retain all Fourier outputs and Leray projection. The normalized P,A and Y' at ν=P/A converge to strict periodic values. Choose a sufficiently large finite core and actual compact solenoidal real field v. Set ν_v=P(v)/A(v)>0 exactly; then Y(v;ν_v)=0 and Y'(v;ν_v)>0, and a nonzero local pressure source remains on the core. 

For any prescribed target ν>0, amplitude/time scaling u_s(x,t)=s u(x,st), s=ν/ν_v, changes ν_v to ν and preserves Y=0,Y'>0 (Y scales s³,Y' scales s⁴). Denote the resulting fixed compact data again by v and its actual smooth NS solution by v(t). There is a fixed small t₁>0, within its existence interval, with Y_v(t₁)>0. No forced path beyond the local existence time.

## 2. Concentration plus finite energy reservoir, one true evolution for each datum

Fix arbitrary U_*>0 and viscosity ν, and fix any smooth nonzero compact solenoidal real field b. For λ large define v_λ(x,t)=λ v(λx,λ²t), exact fixed-ν NS scaling. Its initial U scales 1/λ. Choose a bounded-amplitude reservoir b_λ(0)=a_λ b with a_λ²=(U_*−U_v(0)/λ)/||b||₂²>0. Its local actual solution b_λ(t) exists uniformly over a fixed short time by smooth local theory and bounded initial norms. Take λ sufficiently large that T_λ=t₁/λ² is inside that interval and any specified finite positive horizon.

At t=0 choose the reservoir translated very far, so its support is disjoint from v_λ. Initial combined field u_λ(0)=v_λ(0)+b_λ(0,·−d_λ) has *exact* total U_*, is smooth compact solenoidal. P=⟨N,Lu⟩ is a local contraction because the Leray projection can be removed against divergence-free Lu; by disjoint supports P,Z,A are additive initially. Hence Y_λ(0)=Y_res(0)=O(1) while Z_λ(0)=λZ_v(0)+O(1). It follows χ_λ(0)=O(λ⁻²)≤1 for all sufficiently large λ (irrespective of sign of Y_res). The full pressure source is nonzero on the compact high packet's core.

At later times pressure and diffusion cannot be artificially separated. Instead use the true approximate superposition

    v_λ(t)+b_λ(t,·−d),  0≤t≤T_λ.

For each fixed finite λ these two smooth solution families lie in compact subsets of H^m for any fixed sufficiently high m (continuity on the closed interval). The exact residual of the superposition consists of projected cross products v_λ·∇b_λ + b_λ·∇v_λ. Its norm in C([0,T_λ],H^{m−1}) tends to zero as |d|→∞: approximate each compact H^m family by a finite net of compact supported smooth functions, whose cross products vanish for large separation; use the Sobolev product bound and bounded Leray projection on H^{m−1}. The true solution difference satisfies the usual viscous strong stability estimate on this compact interval, with source equal to that residual and zero initial difference. Specifically for m>5/2, differentiating the difference energy gives a bound for ||e||_{H^m}² on the bootstrap region ||e||_{H^m}≤1, by Young against ν||∇e||_{H^m}², with finite constants depending on λ and sup norms of the two known smooth solutions. Residual H^{m−1} paired with H^{m+1} is controlled in this estimate. Gronwall with residual arbitrarily small closes the bootstrap and extends the actual solution through T_λ; local strong existence then ensures continuation. Thus for each fixed λ pick a finite d_λ sufficiently large to make the actual solution as close as desired in C H^m to the superposition. All physical pressure effects are present in the true solution. This is a rigorous existence argument, not a numerically guessed distant packet.

The moment contractions of the superposition likewise tend to their sums at T_λ, by the same translation argument. For m sufficiently high Y is continuous H^m (cubic convection contraction minus ν||Lu||²). For each finite λ choose d_λ such that individual U,Z,Y errors at T_λ have absolute sizes ≤1/λ. We therefore have, as λ→∞ across *different fields*,

    U_λ(T_λ)→U_*,
    Z_λ(T_λ)/λ→Z_v(t₁)>0,
    Y_λ(T_λ)/λ³→Y_v(t₁)>0.

The first follows since high packet energy O(1/λ) and reservoir time T_λ→0. The bounded reservoir norms ensure its Z and Y grow at most O(1). Therefore

    χ_λ(T_λ)/λ → U_*Y_v(t₁)/(ν Z_v(t₁)²) >0.

The exact clipped-log alpha identity (the subject of the present user audit) gives

    I_λ(T_λ) = log max(1,χ_λ(T_λ)) − log max(1,χ_λ(0))
                   + 2ν∫_{0}^{T_λ}1_{χ_λ>1} c_λ ds
              ≥ log χ_λ(T_λ) → ∞.

Each witness is a true finite evolution of one fixed full 3D datum with the same U_*, same ν, and a time tending to zero. The initial field differs between λ and therefore a constant allowed to depend on its complete initial profile may still exist. No arbitrarily repeated event count on one fluid, singularity, finite-time extinction or universal failure of regularity is demonstrated. This rules out a proof based only on U₀,ν and a finite time horizon for the target I, but does not touch the required stronger initial-data-dependent cumulative proof.

**GLOBAL REGULARITY — OPEN.**