# GENESIS — exact cubic-root variance damping, record and full-history normalizations

27 Dec 2026. **DOKAZANO** a uniform coercive response of actual stretching variance after a cubic-root transformation, combining the original exact K-channel and the gradient lower bound from the actual material velocity-vorticity tensor. A direct current-product normalization additionally removes the restriction to record masks on every hypothetical finite singular trajectory, using the previously proved small-product invariant basin only for its lower threshold. **OTVORENO** actual uniform cumulative control of the remaining joint projected pressure/mixed tensor source, original signed alpha feedback, and global regularity. No new J_E/A, reserved ¾D3 or double-counted viscosity.

Notation from EXACT_ALPHA_VARIANCE_PRODUCT_RECORD_NORMALIZATION.md and EXACT_SHARED_PRESSURE_MIXED_TENSOR_PROJECTION_AND_VARIANCE_COERCIVITY.md. s=log(U0/U), B_c=UZ, B_*=max B_c, K=UA/Z²≥1 instantaneous, χ=UY/(νZ²), p_e=P/Z, V=||Sω−p_eω||². d0=U²/(2ν²Z³), ζ=d0 V. All classical nontrivial smooth prefixes. Projected joint tensor F_perp as established: row-wise gradient projection of F=∇p_NS⊗ω+2νΣ∂u⊗∂ω and removal of G=∇L^{-1}ω direction orthogonal to ∇v. Exact material tensor coercivity ||∇v||²≥V²/(C_T Z^(3/2)A^(1/2)) with C_T a fixed valid Sobolev/interpolation constant. Thus (d0/c)||∇v||²≥2ν² ζ²/(C_T sqrt(KB_c)). We use σ=1/2 split of exact square, retaining HALF of the original variance diagnostic gradient only; the other half remains in the shifted square. No separate use of either and no claim it is the user's independent physical dissipation budget.

## 1. Running product record transform

Let R=B_*/ν⁴≥R0=B_c(0)/ν⁴>0, λ=(log B_*)_s≥0 a.e. Define X=Xi_B=(B_c/B_*)⁴ ζ=d_B V, d_B=d0(B_c/B_*)⁴. Full signed record normalized square yields

    X_s+(6+K+4λ)X+(d_B/(2c))||∇v||²
      +(d_B/(2c))||∇v−F_perp/ν||² = Q,
    Q=d_B/(2ν²c)||F_perp||².

On all times B_c≤B_* and ratio (B_*/B_c)^4≥1. Apply the genuine gradient lower bound to the displayed half only:

    (d_B/(2c))||∇v||²
      ≥ ν² X² (B_*/B_c)^4/(C_T sqrt(K B_c))
      ≥ X²/(C_T sqrt(K R)).

Let S_shift=(d_B/(2c))||∇v−F_perp/ν||²≥0. It follows

    X_s+(6+K+4λ)X+X²/(C_T sqrt(KR))+S_shift≤Q.

No assumption K,R bounded. Use h(x)=(1+x)^(1/3)−1, h'=1/[3(1+x)^(2/3)], and H=R^(1/3)h(X) on this clock. Exact derivative of R gives

    H_s + R^(1/3)h'[6X+KX+X²/(C_T sqrt(KR))+S_shift]
        + λR^(1/3)[4Xh'−h/3] ≤ R^(1/3)h' Q.

The record boundary term is nonnegative: Xh'≥h/3, by explicit difference [(1+X)^(2/3)−1]/[3(1+X)^(2/3)]≥0. It is not discarded prior to establishing its sign.

Combine the K-channel and quadratic bound before estimating. Ordinary AM-GM on a+b/2+b/2 with a=KX, b=X²/(C_T sqrt(KR)) yields

    KX+X²/(C_T sqrt(KR))
      ≥ (3/2^(2/3)) X^(5/3)/(C_T^(2/3) R^(1/3)).

If X≥1, multiply by R^(1/3)h' to get ≥ c_hi X with c_hi=2^(−4/3)C_T^(−2/3). If 0≤X≤1, use the separate 6X term: R^(1/3)h'6X≥ c_lo X with c_lo=2^(1/3) R0^(1/3). Thus uniformly c_rec=min(c_hi,c_lo)>0, and retaining the nonnegative shifted square and record term,

    H_s+c_rec X+R^(1/3)h'S_shift
       +λR^(1/3)(4Xh'−h/3) ≤ R^(1/3)h' Q.              (R)

Integration over whole history gives a uniform forcing-to-response estimate c_rec∫X≤H(0)−H(s)+∫R^(1/3)h'Q, with all omitted terms nonnegative and no count of episodes. On true positive derivative of product running max X=ζ, so its original variance contribution is ≤∫X on that record set. This record variant alone does not control ζ off records.

## 2. Direct actual-product transform: all-mask variance response

A sharper normalization for the original all-mask target avoids record weight entirely, at the price of a different (larger) weighted source. Let r=B_c/ν⁴>0 be the *actual* product, not its historical maximum. r_s/r=χ−1 signed, including negative product variation. Set

    d_X=r⁴ d0=U⁶ Z/(2ν^18), X_a=r⁴ ζ=d_X V.

Since dlog d_X/ds=−6+χ, the χ terms cancel in the full p_e damping: original exact V law and shared square with σ=1/2 give

    X_a,s+(6+K)X_a+(d_X/(2c))||∇v||²
           +(d_X/(2c))||∇v−F_perp/ν||² = Q_a,
    Q_a=d_X/(2ν²c)||F_perp||².

This coefficient is ≥7 on ALL times, regardless of record membership or sign of χ. Unlike r/B_* ratios, this is a fixed homogeneous weighting by the actual energy and enstrophy, and there is no moving record term. The retained diagnostic gradient fraction satisfies

    (d_X/(2c))||∇v||² ≥ X_a²/(C_T sqrt(K) r^(9/2)).

Indeed multiply the d0 half-gradient estimate ζ²/(C_T sqrt(K r)) by r⁴ and substitute ζ=X_a/r⁴. No division at zero variance; r>0 on nontrivial prefixes. AM-GM as above now yields

    K X_a + X_a²/(C_T sqrt(K) r^(9/2))
       ≥ (3/2^(2/3)) X_a^(5/3)/(C_T^(2/3) r³).

Set H_a=h(X_a) with same smooth h (not the singular pure cubic root at zero). For X_a≥1,

    h'(X_a)[K X_a+X_a²/(C_T sqrt(K)r^(9/2))]
       ≥ 2^(−4/3) C_T^(−2/3) X_a/r³
       =2^(−4/3) C_T^(−2/3) r ζ.

For X_a≤1,

    h'(X_a)6 X_a ≥2^(1/3) X_a =2^(1/3) r⁴ ζ.

Thus on any history segment with r≥r_min>0 we have

    H_a,s + c_a ζ + h'(X_a) S_a ≤ h'(X_a) Q_a,
    c_a=min{2^(−4/3) C_T^(−2/3) r_min, 2^(1/3) r_min⁴},
    S_a=(d_X/(2c))||∇v−F_perp/ν||²≥0.                  (A)

The required lower product threshold is **already necessary on every hypothetical singular trajectory**, not an assumed positive energy floor. Prior independently audited EXACT_LARGER_CRITICAL_PRODUCT_BASIN_ESS_CONTINUATION.md proved invariant B_c≤16ν⁴/C_B⁴ and uniform UZ there, using the original Sobolev-Bessel inequality and endpoint L∞_t L³_x continuation. Thus if a finite maximal classical T* were singular, it could never enter that basin; for all earlier times we have r>16/C_B⁴ (one may use the smaller elementary continuation basin threshold instead). This yields an explicit r_min depending only on the already justified universal Sobolev-Bessel constant, irrespective of K, future upper product, or vanishing U. In the complementary basin the continuation was already proved; using this disjunction is not assuming regularity of the unresolved branch.

Consequently on the unresolved hypothetical singular branch (A) gives a genuine all-history response estimate

    c_a ∫₀ˢ ζ dσ ≤ h(X_a(0))−h(X_a(s))
                     +∫₀ˢ h'(X_a) Q_a dσ.

The exact original linear-activation variance contribution ∫1_{χ>b} ξζ and the quadratic one ∫1_{χ>b}(ξ²/2)ζ are both bounded by the left exposure divided by c_a as stated. This removes the prior off-mask negative normalization and record-only restriction for this variance term, **without** an α activation derivative or variable return coefficient. The inequality is not itself a uniform finite bound: the actual full joint projected forcing on RHS has not been cumulatively controlled.

## 3. Remaining source and honest limitation

Both transforms keep the same exact F_perp and same diagnostic square fraction; they are alternative normalizations, never simultaneous additional budgets. For (A), Q_a = r⁴ d0/(2ν²c)||F_perp||². Even after multiplying by h' it remains a genuine weighted joint pressure/mixed source. Coarse separate pressure/mixed estimates from the preceding tensor audit become scales r⁴·(C K² r + C K K3^(3/4) sqrt(r)), with K3=U² B3/Z³, further multiplied by h'. No relation derived from the original finite energy alone bounds this product of actual quantities uniformly if r,K,K3 are unbounded. Do not spend J_E/A or reserved ¾D3 to hide the gap; the exact shared tensor and signed coupling should be examined in the full system.

Also the complete I_b contains pressure scalar, Q_*, −νA', and actual signed feedback/threshold terms beyond the variance contribution, as in previous notes. Bound (A), even if its forcing is eventually proved finite, is not alone the requested total signed absorption. It is a real uniform left coercivity for one full physical channel through all time and both energy alternatives, with an explicit unresolved right side, not a renaming of a proved global estimate.

**GLOBAL REGULARITY — OPEN.**
