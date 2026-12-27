# GENESIS — quadratic activation, bounded directional variance storage and exact signed threshold feedback

27 Dec 2026. **DOKAZANO** exact quadratic activation identity, original and quadratic bounded-variance storage with nonsingular feedback coefficient, actual low-ratio variance coverage and precise remaining high-ratio sources. **OPOVRGNUTO** as scalar inference: quadratic activation budget alone does not bound linear product growth on an infinite energy clock. **OTVORENO** actual full signed feedback or record-deficit upper bound and global regularity. No additional J_E/A, ¾D3 or double-counted viscosity. All notation and full NS material identities from EXACT_ALPHA_VARIANCE_CAUSAL_STORAGE_AND_SHARED_PRESSURE.md and EXACT_ALPHA_VARIANCE_PRODUCT_RECORD_NORMALIZATION.md. Use energy clock s=log(U0/U), b=1+f≥1 locally AC, α only on χ>0. Define ξ=(1−b/χ) on χ>b and 0 elsewhere. It is locally AC, 0≤ξ<1, with exact active derivative

    ξ_s = b(α−2)−(b+b_s)/χ.

This uses χ_s=χ[(α−2)χ−1]. On the inactive boundary no jump term; ξ_s=0 a.e. on inactive level segments.

## 1. Quadratic activation and its exact primitive

Let R=(χ−b)_+, g=χ ξ²/2=R²/(2χ) on χ>b, zero otherwise. The factor χ only used on active mask. For χ>b define

    H_b(χ)=½(χ−b²/χ−2b log(χ/b)),
    ℓ=log(χ/b),

and set H_b, ℓ to zero outside. H_b≥0 and C¹ across threshold (both partials vanish), because H_b=b(sinhℓ−ℓ). Its partials

    ∂χ H_b=ξ²/2=g/χ,   ∂b H_b=−(ℓ−ξ)

give the exact signed identity, without boundary terms from arbitrary crossings,

    I_g(s)=∫₀ˢ g(α−2)dlogZ
          = H_b(χ(s))−H_{b(0)}(χ(0))
            +V_g(s)+∫₀ˢ b_s(ℓ−ξ)dσ,
    V_g=∫₀ˢ g dσ.

The moving-threshold derivative in H_b is −b_s(ℓ−ξ). The signed boundary has no presumed sign.

A conditional Bihari analogue: for W_g=H_b+V_g, if I_g≤C+θ W_g, 0≤θ<1, then with a=1−θ, D=C+H_b(χ(0))≥0,

    a W_g ≤ D+∫ b_s^- (ℓ−ξ)
          ≤ D+∫ β_g W_g^(2/3),
    β_g=(6^(2/3)/2) b_s^- / b^(2/3),

because e^(−ℓ)≤1−ℓ+ℓ²/2 and sinhℓ−ℓ≥ℓ³/6. Applying the scalar comparison to (D+∫β_g W_g^(2/3))^(1/3), with ε regularization if needed, gives

    W_g^(1/3) ≤ (D/a)^(1/3)+(∫β_g)/(3a).

This controls quadratic activation only under the future proof obligation I_g≤C+θW_g. No universal feedback proved.

## 2. Outer threshold and the quadratic-loss trap

For original I_b the activation is R, not g. On the outer mask χ>b2=1+2f, R≥(χ−1)/2; on 1<χ≤b2 positive product growth ≤2f. Thus finite ∫ f and finite V_b imply finite linear positive product variation uniformly, including arbitrary episodes. The earlier exact decomposition V_+≤∫f+V_b is even stronger.

For g the same outer comparison only gives

    g≥(χ−1)²/(8χ).

On χ≥2 this implies g≥(χ−1)/16. On 1<χ<2 outside b2, it implies (χ−1)≤4sqrt(g). If the energy clock has finite length S*, Cauchy–Schwarz gives ∫outer,χ<2(χ−1)≤4 sqrt(S* ∫g); no lower energy is assumed by the formula, but it does not help an infinite clock U→0. On an infinite clock near χ≈1, ∫g finite need NOT imply ∫(χ−1)_+ finite.

Exact scalar-clock countermodel (not NS): f=(1+s)^(−2), χ=1+(1+s)^(−3/4), U=U0 e^(−s), B_c=B0 exp∫(χ−1)ds, Z=B_c/U, dt/ds=U/(2ν Z) and Y=νχZ²/U. Differentiation gives original scalar energy, enstrophy and α relations. Physical time has a finite terminal limit, U→0, product unbounded, whereas ∫g≤½∫(1+s)^(−3/2)<∞ and H_b bounded, moving boundary finite. Thus I_g also bounded. No actual solenoidal field, pressure Hessian or full modal evolution is supplied; this only forbids treating quadratic activation as a sufficient product-growth criterion on infinite clock without a further bound. The original R activation has no such near-threshold loss.

## 3. Correct physical multiplier for quadratic activation

Write T_α=Y'−4Y²/Z (physical-time derivatives), and p_e=P/Z, V=||Sω−p_eω||². On χ>b put a0=U/(2ν p_e Z²). To transfer the actual variance term gV/Y in I_g one must use

    a_g=g/(2p_e Y)=a0 ξ²/2,

NOT a0 g. In exact weighted variance equation the derivative is

    a_g'V=−a_g(2νc+3Y/Z+νm)V−a_g V²/(p_e Z)
           −a_g V(C_p+C_ν)/(p_e Z)+a0 ξ ξ'V,
    a0 ξ ξ'V=(a0 b ξ V/χ)(T_α/Y)−a0 ξ V(ḃ+2ν c b)/χ.

The shared pressure and viscosity cancellation from prior physical note applies with a=a_g, with every endpoint and source kept. The returned signed coefficient relative to gT_α/Y is

    λ_raw,g=2 a0 b V/(χ² ξ) = 2 b ζ/(π χ² ξ),   π=p_e/(νc)=χ+K,

which may grow without bound as ξ→0, even though its absolute multiplier vanishes at the threshold. Quadratic vanishing by itself does not provide strict relative feedback. For the original R multiplier a=a0ξ the analogous coefficient is a0 b V/(χ² ξ). Both require more than a formal taper.

## 4. Bounded directional variance storage: remove the relative singularity

Let ζ=d0 V, d0=U²/(2ν²Z³), Dν=(d0/c)||∇v||²≥0, F_V=d0/(νc)[−⟨v,H_pω⟩−2ν⟨v,J⟩], v=Sω−p_eω, J=Σ_j(∂_j S)(∂_jω). Actual global EV law:

    ζ_s+d ζ+Dν=F_V, d=2+4χ+K.

On χ>b≥1, d≥7. In order to treat the original and quadratic activations jointly, set n=1 or 2, w_n=ξ^n/n, g_n=χ w_n (g_1=R, g_2=g). For fixed κ>0 define on ξ>0

    r=ζ/ξ,  Φ(r)=r/(1+r),  L_n(r)=(n+1)Φ(r)−r Φ'(r),
    A_n=κ ξ^(n+1) Φ(r)=κ ξ^(n+1) ζ/(ξ+ζ),

and A_n=0 at ξ=0. This storage is nonnegative, bounded by κ ξ^(n+1)≤κ and by κ ξ^n ζ≤κ ζ. Its partials on positive ξ are

    m_n=∂ζ A_n=κ ξ^n/(1+r)² = κ ξ^n Φ'(r),
    ∂ξ A_n=κ ξ^n L_n(r),
    L_n(r)=[n r+(n+1)r²]/(1+r)²∈[0,n+1].

Both partials extend continuously as zero when ξ→0, uniformly for ζ≥0, including the corner ξ=ζ=0, by the displayed bounds. At ζ=0, ξ>0, the rational formula gives a regular one-sided derivative in the nonnegative ζ domain; chain rule along actual AC nonnegative ζ is valid (or use a C¹ local extension). A_n locally AC and vanishes on threshold transitions, with no division by a vanishing activation in its derivative. The use of r=ζ/ξ is just a coordinate on ξ>0, not a singular denominator in the extended storage.

For I_n=∫g_n(α−2)dlogZ,

    dI_n/ds = g_n χ(α−2) = w_n χ²(α−2).

Exact differentiation of A_n and insertion of EV gives on the mask, extended as zero inactive,

    A_n,s + m_n(dζ+Dν)
      = m_n F_V + λ_n I_n,s − κ ξ^n L_n (b+b_s)/χ,
    λ_n = n κ b L_n/χ²,    0≤λ_n ≤ n(n+1)κ.

Choose κ<1/[n(n+1)] for a strict nonsingular coefficient. Original n=1, κ=1/4: λ_1≤1/2. Quadratic n=2, κ=1/8: λ_2≤3/4. The moving boundary carries exactly the b_s term displayed; if b+b_s≥0 it contributes a nonpositive term in this form, otherwise retain its signed cost. No condition on b's sign derivative is silently imposed.

Most importantly the original I_b variance contribution in energy time is w_1 ζ=ξζ; quadratic contribution is w_2 ζ=ξ²ζ/2. New damping m_n dζ covers that entire contribution on the actual low-ratio sector

    (1+ζ/ξ)² ≤ n κ d,    χ>b.

For either example κ above the right side is ≥7/4 on the active mask, so ζ/ξ≤sqrt(7/4)−1 is a uniform sufficient low-ratio condition. No assumption that this sector covers all actual fluctuations. On high-ratio complement retain exact signed variance remainder

    E_var = w_n ζ −m_n dζ
          = w_n ζ [1−nκ d/(1+r)²].

It is nonpositive on the low-ratio sector, positive on its strict complement (other than ζ=0). This is a genuine restricted variance-payment selector with bounded return coefficient, not total α closure. A bounded nondecreasing Φ of this construction cannot cover all arbitrarily large r at fixed finite d: doing so would require Φ'≥1/(nκd)>0 for all r. Even after normalizing z=ζ/π whose exact evolution has a positive quadratic z² term, coverage for fixed χ,K,ξ with r=z/ξ→∞ would require Φ'≳1/r, inconsistent with bounded Φ. In the actual NS relation d and r may be correlated; no such universal upper r relation is proved. The high-variance complement cannot be omitted.

## 5. Full signed source and shared pressure/viscosity preservation

Use T_α=V−Q_*+C_p+C_ν−νA' (physical A' derivative here), Q_*=(Y−νA)(νA+3Y)/Z. Since I_n,s=w_n d0 T_α,

    I_n,s = w_n ζ + S_rest,
    S_rest=w_n d0(C_p+C_ν−Q_*−νA').

Combining the new storage identity with the original signed source, exactly,

    (1−λ_n) I_n,s + A_n,s + m_n Dν
       = m_n F_V + S_rest + E_var
         − κ ξ^n L_n(b+b_s)/χ.                            (F)

This keeps every term in the original dynamics. In particular variable λ_n(s) with 0≤λ_n≤θ<1 is NOT by itself I_n≤C+θW. A time-varying coefficient cannot be pulled through a signed derivative integral when I_n,s changes sign. It weights positive and negative phases differently; without control of that variation or the actual joint cancellation, strict pointwise feedback coefficient is only a partial result.

Let q=Sω, π=p_e/(νc). Before estimating the right of (F), retain exact original mean cancellations even though m_n differs from w_n/π:

    w_n d0 C_p + m_n F_(V,p)
       =(w_n−m_nπ)d0 C_p − (m_n d0/(νc))⟨q,H_pω⟩,

    w_n d0 C_ν + m_n F_(V,ν) − m_n Dν
       =(w_n−m_nπ)d0 C_ν
          − (m_n d0/c)[||∇q||²+p_e² A+2⟨q,J⟩].

These follow by v=q−p_eω and the previous exact pressure/viscous identities, with the factor m_n d0/(2νc). The m_n Dν term moves to the right for the second combination and is no longer available separately. In particular pressure projection is still common to both channels, not discarded or bounded independently. Full longitudinal mean cancellation occurs only for m_nπ=w_n, not generally for this bounded transform. The q-pressure plus q-viscosity terms combine exactly to m_n d0 (||q||²)_s minus (m_n d0/c)p_e² A, but if one uses that derivative then all moving coefficients/endpoints must be retained. No fresh dissipative payment arises from rewriting it.

## 6. Exact complementary ownership and direct product-record variant

The bounded storage allocates only m_n≤κ<1 of the variance damping and its pressure/mixed forcing. To preserve ownership write the exact complementary identity by subtracting from EV:

    (ζ−A_n)_s+(1−m_n)(dζ+Dν)
       =(1−m_n)F_V−λ_n I_n,s+κ ξ^n L_n(b+b_s)/χ.

The complementary storage ζ−A_n≥(1−κ)ζ≥0, viscosity coefficient 1−m_n≥0. Sum of the two equations is exactly original EV; feedback terms cancel on summation. No independent double payment or artificial new source. If instead the target is variance on actual positive product records, use the direct record-normalized Xi_B=(B_c/B_*)⁴ ζ from EXACT_ALPHA_VARIANCE_PRODUCT_RECORD_NORMALIZATION.md, with d_B=6+K+4(L_B)_s≥7 everywhere, and form A_n with Xi_B in place of ζ. The same bounded multiplier, complementary identity and return coefficient apply with the corresponding weighted forcing and viscous terms. On true product records Xi_B=ζ; off them this controls only the record-weighted source. It cannot be used to replace the original all-mask unweighted requirement unless that weight is controlled.

**Precise open feedback:** actual S_rest (including −νA' and Q_*), common pressure/mixed forcing, positive high-ratio variance excess, negative part of b+b_s term, and variable signed return λ_n I_n,s. The identities preserve these contributions rather than postulating adverse states away or adding dissipation. Neither the low-ratio sector nor the quadratic activation alone yields the uniform signed bound on an arbitrary fixed history or global regularity. **GLOBAL REGULARITY — OPEN.**
