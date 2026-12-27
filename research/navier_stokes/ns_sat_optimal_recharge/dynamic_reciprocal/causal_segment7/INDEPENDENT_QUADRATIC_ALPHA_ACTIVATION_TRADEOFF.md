# Independent quadratic alpha activation: exact return, outer gate, and variance-saturation tradeoff

27 Dec 2026. **DOKAZANO**: exact quadratic activation coefficients, moving-threshold primitive, outer-sector degeneracy, dimensionless bounded variance composition and its true dissipative coefficient. **OTVORENO**: uniform signed feedback/continuation for arbitrary full NS history. No fresh J_E/A or reserved ¾D3.

Use the symbols of the prior centered stretching and moving threshold audits. In particular U,Z,Y=Z′/2, p=P/Z, c=Z/U, B=UZ, log-energy clock s=log(U0/U), χ=UY/(ν Z²), α=ZY′/(2Y²) on Y>0, T_α=Y′−4Y²/Z. Let b=1+f≥1, R=(χ−b)_+, active mask χ>b. Define all activations as zero outside their mask, including χ≤0; no evaluation of a quotient or log there. On the active/contact sector p=νm+νcχ≥ν(m+c)>0 and χ≥1, so a0=U/(2νpZ²) has a nonsingular local extension across the activation edge. The full actual signed source is

    I_b=∫(α−2)χ R ds,  I_b,t′= R T_α/Y.

The centered variance V=||Sω−(P/Z)ω||² obeys the exact physical law of INDEPENDENT_CENTERED_STRETCHING_ALPHA_COUPLING_AUDIT.md.

## 1. Quadratic activation vs the actual linear-excess source

Let

    ξ=R/χ on χ>b (zero otherwise),
    g=R²/(2χ) on χ>b (zero otherwise).

The original exact coefficient for I_b is a_lin=a0 ξ, because 2p a_lin=R/Y. The quadratic choice a_quad=a0 g gives instead

    g=(R/2) ξ,
    2p a_quad=χg/Y=R²/(2Y).

Thus multiplying the centered q/v law by a_quad does NOT automatically return the full original R T_α/Y. The coefficient returned relative to the original target R is χg/R=R/2, leaving the signed coefficient difference R−χg=R(1−R/2). Near χ=b the returned fraction tends to zero; for χ→∞ at fixed b it grows without bound, so it is not even a uniformly bounded fraction without an additional cutoff. In particular g itself is unbounded (g~χ/2) for large χ; it is smooth at the threshold but not a bounded activation.

On the active sector, exact partial derivatives are

    ∂χ g=(1−b²/χ²)/2 = (ξ/2)(1+b/χ),
    ∂b g=−ξ.

They vanish at χ=b, so the masked g is C¹ for χ real, b>0. For locally AC b in physical time the exact derivative is

    g′ = [R/2](1+b/χ)(T_α/Y−2νc)−ξ b′.

In the derivative of stored a0 g V, the shared T_α term from g′ alone is

    a0 V [R/2](1+b/χ) T_α/Y.

Relative to the ORIGINAL I_b,t′ where nonzero, its coefficient is a0 V(1+b/χ)/2. This removes the old explicit division by R in the g′ contribution, which for ξ′ was a0 V b/(χR). This is a genuine edge smoothing, but a0 V is not uniformly bounded by this algebra, and at large χ the new ratio approaches a0 V/2 whereas the old ratio at fixed a0 V tends to zero. The simultaneously weakened/changed physical return R/2 must remain in the signed ledger; the improvement in a coefficient derivative alone is not independent feedback absorption.

## 2. Outer mask does not give uniform coercivity as f→0

Let b2=1+2f and R2=(χ−b2)_+. The intermediate sector b<χ≤b2 has R≤f and is already paid by ∫f ds. On the true outer mask χ>b2, R=R2+f. Hence

    χg=(R2+f)²/2 ≥2f R2  and  χg≥R2²/2.

For f>0 the first coefficient is sharp: the ratio (R2+f)²/(2R2) has its minimum 2f at R2=f. For f=0 the infimum is zero as R2↓0. Thus there is no uniform positive lower coefficient of R2 independent of f approaching zero (the same ratio compares g to the outer linear activation ξ2=R2/χ). The exact outer payoff is quadratic in the excess, not the linear variation of log B. Any additional relationship between f, R2, and the actual variance would have to be proved from the dynamics.

## 3. If one truly changes to the quadratic weighted source

Define the different diagnostic

    J_b=∫(α−2)χ R²/2 ds,

rather than substituting a_quad for a_lin while keeping I_b unchanged. Its exact physical-time source is J_b,t′=R² T_α/(2Y), and the quadratic coefficient now matches it. Introduce the masked primitive

    H_b(χ)=χ²/4−bχ+3b²/4+(b²/2)log(χ/b) if χ>b,
           0 otherwise.

Equivalently H_b=∫_b^χ (z−b)²/(2z) dz on the active sector; thus H_b≥0. Its partials are ∂χ H_b=g and

    ∂b H_b=−G_b,   G_b=χ−b−b log(χ/b) if χ>b, zero otherwise.

Both partials vanish at contact. By χ_s=χ[(α−2)χ−1], the exact locally AC equation is

    H_b,s + R²/2=(α−2)χ R²/2−G_b b_s.

Hence J_b=H_b(s)−H_b(0)+∫R²/2 ds+∫G_b db for locally AC b. For locally BV b the continuous part replaces db by db^c and subtracts the exact storage jumps:

    J_b=H_b(s)−H_b(0)+∫R²/2 ds+∫G_b db^c−Σ ΔH_b,
    ΔH_b=−∫_(b_-)^(b_+) G_v(χ) dv.

This is a new exact weighted identity, NOT the earlier linear-excess identity; threshold contributions are retained.

A bound on ∫R² alone gives ∫R≤sqrt(s*∫R²) only if the total log-energy clock s* is finite (positive terminal U). It does not imply the needed linear excess cost when U→0 and s*=∞. Even on the outer mask a scalar consistency test shows the failure. Put for s≥0

    f=(1+s)^(-2), b=1+f, R=(1+s)^(-1), χ=b+R.

Then χ>b2 for s>0, f∈L¹ with finite negative variation, R²∈L¹, but R and R2=R−f have infinite integral. The exact quadratic source is bounded: choose α via the exact scalar law (α−2)χ=1+χ_s/χ, so |J_b,s|=(R²/2)|1+χ_s/χ| is integrable. The exact energy-compatible scalar reconstruction is

    U=U0 exp(−s),
    B=B0 exp(∫₀ˢ(χ−1))=B0 exp(1−1/(1+s))(1+s),
    Z=B/U,
    dt/ds=U/(2ν Z)=U²/(2ν B).

It has finite physical terminal time, U↓0, B↑∞ and exactly U_t′=−2νZ, (logZ)_s=χ and χ=UY/(ν Z²) for Y=Z_t′/2. This is a scalar consistency countermodel to a linear-variation conclusion from the quadratic diagnostic, NOT a full NS trajectory, not a singularity construction, and does not settle actual dynamic realizability. It shows why the change of target alone is insufficient.

## 4. Bounded dimensionless variance transform and dissipative loss

The natural dimensionless variance is z=a0 V≥0 on the active sector (a0 has dimensions T⁴ L⁻³, V dimensions L³ T⁻⁴); take a local nonsingular nonnegative extension on other states without affecting masked storage. For a smooth bounded nonnegative function h of z, consider genuine transformed storage

    S_h=g h(z).

Its exact active derivative is

    S_h′=h(z)g′ + g h′(z)z′,
    z′=a0 V′ + (a0′/a0)z.

Therefore the actual coefficient multiplying the full centered physical variance law is

    a_h = a0 g h′(z),

not a0 g h(z). If one instead calls a=a0 g h(z) the multiplier, then differentiating a V=g z h(z) gives h(z)+z h′(z), and this extra term must not be discarded. For S_h the full derivative includes the signed weight change g h′(z)(a0′/a0)z exactly.

The shared T_α term from h(z)g′ has relative coefficient h(z)(1+b/χ)/2 against I_b,t′, bounded by sup h. However the physical return is now χg h′/R=(R/2)h′(z). The natural centered reaction and joint viscosity terms are multiplied by a_h; retaining their favorable sign requires h′≥0, and a bounded nondecreasing h cannot have h′ uniformly positive over all z≥0 (otherwise its integral diverges). Hence no purely algebraic uniform recovery of the original linear-excess source is available from such a bounded transform, without a proved dynamical relation between z and R. Example h(z)=z/(1+z) makes the T_α coefficient bounded at the price of h′=(1+z)^(-2) in the physical reaction and return; its degeneration at large variance is actual, not a removable normalization.

For b BV, z is locally continuous/AC with the chosen smooth extension independent of threshold, while g is locally BV. The exact derivative has continuous Stieltjes b term −h(z)ξ db^c and the jumps ΔS_h=h(z(t_j))Δg_j, where Δg_j=−∫_(b_-)^(b_+) ξ(χ,v)dv with masked ξ. These must be kept alongside the continuous time formula. They are not new dissipation. No ratio at χ=b or Y=0 is used.

## 5. Conclusion

Quadratic tapering can regularize one explicit T_α coupling at the activation edge, but the exact centered physical return no longer matches the original R-weighted source. Outer-mask separation gives a coefficient proportional to f at best in the small-gap regime, while f is permitted to approach zero. Bounded variance saturation further reduces the coefficient of actual physical reaction. These are exact tradeoffs; they do not prove that the full correlated NS dynamics cannot provide compensation, but none proves the desired independent θ<1 feedback either.

**GLOBAL REGULARITY — OPEN.** Original signed target and all J_E/A and ¾D3 allocations remain intact.
