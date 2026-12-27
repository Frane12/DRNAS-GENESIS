# GENESIS — exact all-history variance damping on actual critical-product records

27 Dec 2026. **DOKAZANO** stronger normalization of actual directional variance with an everywhere coercive coefficient and no negative off-mask normalization. It controls the variance contribution on true critical-product records (and comparable-product sectors, conditionally on the signed forcing). **OTVORENO** actual uniform signed pressure/mixed forcing and full α feedback. No extra J_E/A, ¾D3 or double-counted viscous reaction.

Use all notation from EXACT_ALPHA_VARIANCE_CAUSAL_STORAGE_AND_SHARED_PRESSURE.md. In particular V=||Sω−(P/Z)ω||², v=Sω−p_eω, p_e=P/Z, J=Σ_j(∂_j S)(∂_jω), B_c=UZ, c=Z/U, K=UA/Z²≥1 instantaneous, χ=UY/(νZ²), s=log(U0/U), d0=U²/(2ν² Z³), ζ=d0 V. All quantities on true classical nontrivial prefixes; all primes here energy-clock derivatives except explicitly time derivatives.

The independent full NS variance evolution (divide original material law by 2νc) is

    V_s+(χ+K)V + ||∇v||²/c
       = [−⟨v,H_pω⟩−2ν⟨v,J⟩]/(ν c).

Original unweighted ζ_s has coefficient 2+4χ+K, which may be negative if χ is strongly negative off the mask. We can eliminate that reversal without assuming sign of χ only for a suitable **record-weighted** target.

## 1. Enstrophy-running-maximum normalization

Let M=max_{0≤σ≤s}Z(σ), μ=(log M)_s≥0 a.e. Running maxima of locally AC functions are locally AC; on positive derivative of M a.e., Z=M and μ=χ>0. Define

    d_M=U² Z/(2ν² M⁴), Xi_M=d_M V = (Z/M)⁴ ζ.

Since dlog d_M/ds=−2+χ−4μ, substitution gives the exact all-history law

    Xi_M,s +(2+K+4μ)Xi_M +(d_M/c)||∇v||² = F_M,
    F_M=d_M/(νc) [−⟨v,H_pω⟩−2ν⟨v,J⟩].

The coefficient is ≥3 on *all* times and ≥7 at any growing enstrophy record with χ>1. Negative χ normalization cancels with the true p_e term, not by spending new dissipation. On true growing product records one also has a growing enstrophy record a.e.: if earlier Z≥Z(s), strictly decreasing U gives earlier product larger; and (log B_c)_s=χ−1>0 implies χ>1. Thus on those records Xi_M=ζ. Full-history integration yields an upper bound of that record-selected variance exposure by a signed forcing and initial storage without an off-mask adverse term.

## 2. Stronger direct critical-product running normalization

Let B_*(s)=max_{0≤σ≤s} B_c(σ), L_B=log(B_*/B_c(0)), λ=(L_B)_s≥0 a.e. Define

    d_B=U⁶ Z/(2ν² B_*⁴), Xi_B=d_B V = (B_c/B_*)⁴ ζ.

This is not a new conserved energy or assumed bounded storage. It is an exact adaptive normalization with dlog d_B/ds=−6+χ−4λ. The prior full variance law yields

    Xi_B,s +(6+K+4λ) Xi_B +(d_B/c)||∇v||² = F_B,
    F_B=d_B/(νc) [−⟨v,H_pω⟩−2ν⟨v,J⟩].                 (RB)

Here the coefficient is **≥7 on every time** (K≥1), regardless of χ sign, U floor, K_rec growth, record resets or number of episodes. On true positive derivative of product running max, B_c=B_* and λ=χ−1>0 a.e., so Xi_B=ζ and coefficient 2+K+4χ. This form does not need the inclusion in enstrophy records for equality. Both weights use the same physical V and forcing, not separate budgets. Indeed B_*≥U M (earlier attaining M has U at least current U), so Xi_B≤Xi_M≤ζ; the signed forcing integrals need not be ordered and cannot be summed as independent payments.

With ξ=(1−b/χ)_+ on χ>b and 0 otherwise, the true variance term in I_b is ∫ξζ ds. On the actual product-growing record set R_B={λ>0}, we have exactly

    ∫_(R_B∩{χ>b}) ξζ ds ≤∫ Xi_B ds
       ≤ [Xi_B(0)−Xi_B(s)+∫₀ˢ F_B dσ]/7.

This follows from full signed integration of (RB), retaining all storage and not counting the one viscous term a second time. No boundary terms from re-entering the record mask because Xi_B evolves through every earlier time, not only active times. Even globally ∫ ξ (B_c/B_*)⁴ ζ≤∫Xi_B. On any actual near-record sector B_c/B_*≥η>0 it gives ∫ ξζ over that sector ≤η^(−4) times the same bound. These are exact reductions to the actual signed forcing; no uniform bound of that forcing is yet proved.

For clarity, the original all-mask I_b includes χ>b well below product record, where B_c/B_* may be arbitrarily small. The present normalization cannot be used unweighted there without paying that factor. Nor does a variance estimate on records alone establish the original order-independent I_b or remove entrance terms of G_b if one changes its integral mask. The record-only product-continuation route must handle those other terms explicitly. The pressure/mixed correlation F_B is the same true nonlinear forcing as before, not a new independent source available for dissipation.

**GLOBAL REGULARITY — OPEN.** Exact globally coercive record-normalized causal variance damping removes the off-mask normalization cost for this specific variance contribution, but leaves signed forcing and all other original source sectors unclosed. No numerical or universal regularity claim.
