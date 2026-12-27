# CORE — coupled stretching variance: smooth threshold return and coercivity obstructions

27 Dec 2026. **DOKAZANO**: exact return/coercivity tradeoff for every smooth vanishing threshold activation, including the proposed quadratic activation and bounded variance feedback; actual compact R³ pressure-bearing fields realize the unfavorable large dimensionless variance, near-boundary and wide-spectrum regimes even at fixed initial energy and viscosity. These are inequalities/algebra and instantaneous actual fields (each admits a local full NS solution), not an infinitely regenerating fixed NS fluid. Full J_E/A and reserve ¾D₃ unchanged. 

## 1. Definitions and exact quadratic activation

Use original raw variables U=||u||²,Z=||ω||²,A=||Lu||², P=∫ωᵀSω, Y=P−νA=Z'/2. Put c=Z/U,m=A/Z,K=m/c, p=P/Z, χ=UY/(νZ²), π=p/(νc)=χ+K. Energy clock s=log(U₀/U). Let q=Sω, v=q−pω, V=||v||²≥0. Set

    a₀=U/(2ν p Z²), 
    ζ=U²V/(2ν²Z³), z=a₀V=ζ/π.

The first a₀,z are used only on χ>b≥1, ensuring π>0 and nonzero Z,U. b=1+f≥1 is a given locally AC threshold with f≥0 integrable. R=(χ−b)_+, ξ=R/χ active (zero outside), and I_{b,s}=R(χ_s/χ+1)=R χ (α−2)/χ? More transparently the exact original weighted source is

    I_b=∫1_{χ>b} R (α−2)dlogZ,
    I_{b,s}=R χ (α−2)=R(χ_s/χ+1).

Here dlogZ=χ ds and χ_s=χ²(α−2)−χ. In physical time set T_α=Y'−4Y²/Z, then I_b'=R T_α/Y. The original variance contribution to I_b is exactly ∫ξζ ds.

Proposed quadratic activation g=R²/(2χ) active and zero otherwise is C¹ at the moving boundary χ=b because χ≥b≥1 there and both partial derivatives vanish at R=0. On active mask,

    g=χ/2−b+b²/(2χ),
    g_χ=(1−b²/χ²)/2,
    g_b=−ξ,
    χg_χ/R=(χ+b)/(2χ)=:a=1−ξ/2,
    g_s = a I_{b,s} − aR − ξ b_s.

The exact z g_s return in the derivative of gz therefore has coefficient a z relative to I_{b,s}. In physical time, weighting the V law by a₀g gives 2p a₀g=χg/Y=R²/(2Y), and not the original multiplier R/Y. Both viewpoints are the same identity. There is no unbounded 1/R from differentiating g relative to the original source, but this comes with the loss/change in its true variance multiplier:
   
    g/ξ=R/2,       g/R=ξ/2,       1/2<a<1.

As χ↓b, g/ξ→0; for χ→∞ at fixed b, g/ξ→∞. Thus g cannot replace ξ by a uniform two-sided comparison; in particular no uniform preserved original variance absorption near the mask. The bounded factor a does NOT bound az if z large. The sign of a I_{b,s} still follows the actual source, and no separate absolute estimate of that signed term is inferred.

If instead one changes the target to I_g=∫g(α−2)dlogZ, exact cancellation of its variance contribution gζ/χ requires activation φ=g/χ=ξ²/2, not g itself. Then its own return coefficient relative to I_{g,s}=g(χ_s/χ+1) is

    z χ φ_χ/g = z (2b)/(χR),

which is again singular near the threshold for positive z. Changing both target and activation does not remove the same issue.

## 2. General activation no-go for uniform instantaneous comparison

Fix b≥1. Any nonnegative activation φ(χ,b), locally absolutely continuous in χ up to χ=b, φ(b,b)=0, with bounded upper relative return χ φ_χ/(χ−b)≤C on χ>b must satisfy by integration

    φ(χ,b) ≤ C∫_b^χ (r−b)/r dr
             = C[χ−b−b log(χ/b)] = C G_b.

Since G_b≤R²/(2b) (bound integrand by (r−b)/b),

    φ/ξ ≤ C Rχ/(2b) → 0 as χ↓b.

Hence a uniform upper bound for the relative return (before the independent factor z) is incompatible with a uniform lower bound φ≥κ ξ for κ>0 that would retain the original variance multiplier. This holds at every b, including b approaching 1 as f→0. It is not a statement that all possible joint time-integrated signed estimates fail.

More generally if a proposed modified target has nonnegative weight w(χ,b) and one matches its variance multiplier exactly, the needed activation is φ=w/χ. Its own relative return (at w>0) is z φ_χ/φ. No nontrivial continuous nonnegative φ vanishing at threshold can have bounded logarithmic derivative φ_χ/φ from above on a right neighborhood of a zero from which it becomes positive: otherwise φ_χ≤Cφ a.e., and Gronwall starting at zero forces φ=0. The same applies to delayed activation at another boundary and to arbitrarily flat smooth cutoffs; the logarithmic derivative may only be unbounded on sparse points, no assertion of a fixed limit is needed. An instantaneous uniform same-source comparison cannot be won by just making the vanishing power higher.

## 3. Bounded variance response: derivative damping loss

From the exact full NS variance law and normalized mean-stretch evolution in EXACT_ALPHA_VARIANCE_CAUSAL_STORAGE_AND_SHARED_PRESSURE.md (no new identities or derivative bound assumed), with C_hat=d₀(C_p+C_ν), d₀=U²/(2ν² Z³), one has on the active mask

    ζ_s+(2+4χ+K)ζ+(d₀/c)||∇v||²=F_V,
    π_s=ζ+C_hat +(π/2)(K−3χ−2).

Differentiating z=ζ/π gives precisely

    z_s = −[1+(5χ+3K)/2+z] z
          −(C_hat/π) z + F_V/π −(d₀/(cπ))||∇v||².

Thus replacing z by bounded h(z)=z/(1+z) in storage g h(z) gives the return coefficient a h(z) (always <1 pointwise) and exact favorable normalization damping

    −g h'(z) D z,    D=1+(5χ+3K)/2+z,
    h'(z)=1/(1+z)².

Without a separately proved uniform gap, sup a h(z)=1 as χ↓b with z→∞. Moreover relative to the original variance integrand ξζ=ξπ z, the favorable normalization damping magnitude has ratio

    R_damp = (R/2) (D/π)/(1+z)².

For fixed χ>b and z∼K→∞, D/π bounded and this ratio→0 quadratically. Near boundary R→0 gives further loss. The viscosity factor also gets h'(z); one cannot preserve its entire previous amount after changing storage or reuse the lost derivative factor as fresh dissipation. Multiplying h by a fixed small constant would force a strict return coefficient but further weakens the same damping. The remaining F_V and C_hat are true signed correlated sources, not small merely because h is bounded. The next estimates must preserve these actual coupled terms rather than require impossible uniform pointwise coercivity/return comparisons.

## 4. Actual compact smooth R³ witnesses for large dimensionless variance

Choose fixed viscosity ν>0 and arbitrary U_*>0. A real pressure-bearing compact smooth solenoidal profile with P>0 exists by the earlier finite Leray packet construction (CORE_EFFECTIVE_ALPHA_POSITIVE_Y_REACTIVATION.md). To guarantee V>0 without an unstated genericity premise, take two disjoint translates of such a and h a with h>0,h≠1. Let Z_i,P_i,V_i be each contribution and p_i=P_i/Z_i. Disjoint supports make U,Z,A,Q=||q||² and P exact sums; hence

    V_total = Q_total−P_total²/Z_total
            = Σ_i V_i + Σ_i Z_i(p_i−p_total)² >0,

because p_i differ by the amplitude factor. P_total>0. A common amplitude increase if needed gives Y=P−νA>0, since P is cubic and A quadratic. This procedure retains a nonzero local Poisson pressure source on the high packet, and the fields solve full 3D NS locally (not a shear ansatz). Fix such a compact profile v, with all moments U_v,Z_v,A_v,P_v,V_v positive and P_v>0.

### 4a. Large χ,K,z at fixed total U,ν

For λ large concentrate v_λ=λ v(λx), an exact fixed-ν scaling at initial time, and add a compact disjoint low reservoir b with bounded amplitude chosen to make total energy exactly U_*. The local quantities are exact sums at the initial time. Fixed profile scaling gives U_high=U_v/λ, Z_high=λZ_v, A_high=λ³A_v, P_high=λ³P_v, Y_high=λ³Y_v, Q_high=λ⁵Q_v. The low reservoir has bounded U,Z,A,P,Q. As λ→∞ across different actual data,

    χ/λ→U_*Y_v/(νZ_v²)>0,
    K/λ→U_* A_v/Z_v²>0,
    V/λ⁵→V_v>0,
    ζ/λ²→U_*² V_v/(2ν² Z_v³)>0,
    z/λ→[the preceding constant]/[lim (χ+K)/λ]>0.

The V limit uses the exact Q−P²/Z expression; no approximation of pointwise pressure. Thus large z,ζ,K and χ>b are physically attainable at fixed U_*,ν. This also falsifies a bound on these normalized variances depending only those two constants, not one depending on the whole initial field.

### 4b. Near-threshold χ with independent large z,K

Use same v and let a_*=ν A_v/P_v>0. At amplitude a_*, Y(a_*v)=0 while derivative of a²(aP_v−νA_v) at a_*>0. Concentrate a λv(λx) and again add a disjoint low reservoir to fix U_* exactly, varying amplitude a=a_*+d/λ. Low reservoir amplitudes/moments remain bounded, uniformly for d in compact positive intervals. The exact initial sums give

    Z/λ→a_*² Z_v,
    Y/λ²→a_*² dP_v,
    χ→ U_* dP_v/(ν a_*² Z_v²),

uniformly for d in a fixed bounded interval. Choose d across the target χ=b+ε>1, or targets b+ε_λ with ε_λ↓0 for bounded fixed b≥1. Intermediate value gives exact χ=target for each sufficiently large λ (continuity of the reservoir amplitude and high moments). Yet the same exact scaling gives

    K/λ→U_* A_v/(a_*² Z_v²)>0,
    V/λ⁵→a_*⁴ V_v>0,
    ζ/λ²→U_*² V_v/(2ν² a_*² Z_v³)>0,
    z/λ→positive constant.

Thus even at fixed χ>b and especially χ↓b, true z∼K→∞; no forced variance cancellation at the boundary. All data are real C_c∞ solenoidal and pressure-bearing; no same-data infinite history is claimed. In the limit ε_λ↓0, a h(z)→1; for any fixed ε>0, R_damp=O(λ⁻²)→0. This verifies the actual unfavorable realization of the pointwise return/damping tradeoff, not just abstract scalars. At bounded thresholds b↓1 the same argument works uniformly by choosing d interval for the corresponding targets. For every fixed finite λ, independently tune amplitude continuously to χ↓b while z stays nonzero as well.

### 4c. Large χ with K fixed, and arbitrarily small U

To distinguish χ→∞ from K→∞, use instead mass-preserving concentration u_λ=λ^(3/2)v(λx) with v preadjusted to U_*. These are different actual admissible data, NOT claimed to be one fixed-ν scaled trajectory. U stays U_*, Z=λ²Z_v,A=λ⁴A_v,P=λ^(9/2)P_v,Q=λ⁷Q_v. Thus K=U_*A_v/Z_v² fixed, V=λ⁷V_v, and Y~λ^(9/2)P_v>0. Then χ∼const λ^(1/2)→∞, ζ∼const λ→∞, z∼const λ^(1/2)→∞. The g/ξ=R/2 ratio diverges, while raw return a z diverges despite a→1/2. For small energy, apply any further exact NS scaling u_μ(x,t)=μu(μx,μ²t) to each datum above. U scales μ⁻¹, Z scales μ, A and P,Y scale μ³, V scales μ⁵. Consequently χ,K,ζ,z are invariant while U can be made arbitrarily small. No presumed positive energy lower bound can fix the dimensionless comparison. This concerns distinct initial data and their local evolutions, not actual U→0 within one history.

## 5. Verdict

Quadratic threshold activation does remove the original 1/R in one relative return, but cannot preserve uniform original variance multiplier. Matching its own redesigned target restores a singular logarithmic derivative. Bounding z suppresses raw return but has no uniform strict gap near threshold and loses original normalization damping as z grows. All these adverse regimes are attainable in genuine compact smooth R³ configurations. They do not prove that the *joint time-integrated* pressure/viscosity/variance return cannot be absorbed by the true full same-fluid dynamics. This remains the actual missing inequality, and no extra J_E/A or ¾D₃ is spent.

**GLOBAL REGULARITY — OPEN.**