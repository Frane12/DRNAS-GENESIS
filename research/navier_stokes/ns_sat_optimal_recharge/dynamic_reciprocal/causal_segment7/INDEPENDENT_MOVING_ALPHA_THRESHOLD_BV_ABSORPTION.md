# Independent moving alpha threshold: exact signed identity and BV absorption

27 Dec 2026. **DOKAZANO**: measurable integrable-envelope sector, exact moving-threshold identity with all boundary changes, absolute-continuous and bounded-variation threshold absorption, and sufficient positive-variation continuation. **OTVORENO**: an admissible envelope and uniform signed source bound for arbitrary full NS histories. No fresh debit of J_E/A or reserved ¾D3.

## 1. Clock, definitions, and the merely measurable envelope

Use raw U=||u||₂², Z=||∇u||₂², Y=Z′/2, c=Z/U, B=UZ, χ=UY/(ν Z²). Work on nonzero smooth R³ preterminal prefixes with ν>0, U,Z>0. Separate zero solution. Define α=ZY′/(2Y²) on Y>0 only. The exact clock here is

    s=log(U(0)/U(t)),  ds=2ν c dt.

Since c>0 locally, its inverse is well defined and smooth on compact preterminal ranges. Denote the endpoint s* (possibly finite or infinite). The identities are

    χ_s=χ[(α−2)χ−1] where Y>0,
    (log Z)_s=χ,
    (log B)_s=χ−1.

This is NOT the finite energy clock ∫Zdt. In that clock ds=2ν d(∫Zdt)/U, so an envelope integrable only against d(∫Zdt) need not be integrable against ds if U→0.

Let f≥0 measurable, b=1+f finite a.e. Define the actual excess R=(χ−b)_+. Exact pointwise decomposition

    (χ−1)_+ = min((χ−1)_+,f) + R.

Hence if f∈L¹(0,s*), the first sector has finite total variation cost at most ∫f. This needs no derivative of f or b, and no monotonicity. For any finite prefix

    V_+(log B) = ∫(χ−1)_+ ds
               = ∫min((χ−1)_+,f)ds + V_ex,
    V_ex=∫R ds.

Therefore with an integrable envelope, finiteness of V_+ is equivalent to finiteness of V_ex. This equivalence concerns the total positive variation, not mere boundedness of B.

## 2. Exact moving-threshold chain rule

Additional hypothesis: b≥1 locally absolutely continuous. Define

    G(χ,b)=χ−b−b log(χ/b) if χ>b,
           0 otherwise;
    L=log(χ/b) if χ>b,
      0 otherwise.

The written masked G is essential: it is NOT the literal positive part of the unmasked expression, which is positive on 0<χ<b as well. G≥0 by convexity. It is defined even for χ≤0. For χ>b, partial derivatives are 1−b/χ and −log(χ/b). Both vanish at χ=b, hence the masked function G is C¹ on the entire domain b>0, χ real. On compact prefixes it composes with the locally AC pair (χ,b) to give locally AC G, crossing equality with no atom or singular derivative. Define

    I_b(s)=∫₀ˢ1_{χ>b}(α−2)χ(χ−b) dσ.

The integrand is zero off the mask; do not evaluate α there. It is locally integrable, since on χ>b≥1 the exact χ derivative identity yields (α−2)χ=χ_s/χ+1. The exact a.e. identity is

    G_s + R = (α−2)χ R − b_s L.                             (1)

In particular, for any compact prefix

    G(s)+V_ex(s)=G(0)+I_b(s)−∫₀ˢ b_σ L dσ.                (2)

The sign of this extra term matters. An increasing b produces a nonpositive contribution and decreasing b can inject positive threshold drift. The term is not a new physical dissipation. Both G and L vanish at contact χ=b; crossings, tangencies, arbitrary and accumulated episodes all included by direct chain rule and the actual final endpoint.

If b is nondecreasing, (2) immediately gives G+V_ex≤D where D=G(0)+sup_{0≤σ≤s}I_b(σ)≥0. The sign of I_b itself is retained.

## 3. Exact threshold absorption, and improved constants

On the entire domain, R=G+bL. For x=χ/b≥1 on the mask, x−1≥log x and

    G/b=x−1−log x=e^L−1−L ≥ L²/2.

Thus L≤R/b, and, more usefully, L≤sqrt(2G/b) (sharp quadratic coefficient near x=1). Both inequalities extend trivially off mask.

For locally AC b, let β=(−b_s)_+, λ=β/b. On a decreasing portion, rearrangement of (1) is

    G_s + λ G +(1−λ)R = (α−2)χ R.

On increasing portions one has the corresponding upper inequality after dropping −b_s L≤0. Hence if λ≤1−ε (0<ε≤1), integration yields

    G(s)+∫λG+ε V_ex(s) ≤ D.

This is genuine absorption, not dropping a positive term unconstrained.

There is no need to assume λ pointwise small if total downward threshold variation is finite. For any a>0, exact scalar maximization over L≥0 gives

    L ≤ a(G/b)+κ(a),
    κ(a)=(1+a) log(1+1/a)−1.

Indeed maximize (1+a)L−a e^L+a at e^L=1+1/a. For a=1 the sharp additive constant is 2log2−1, not 1. Equation (2) therefore implies, using W=G+V_ex≥G,

    W(s) ≤ D + κ(a)∫₀ˢβ + a∫₀ˢ λ W,
    W(s) ≤ (D+κ(a)Var_- b) exp(a Var_- log b)              (3)

on that prefix by ordinary Gronwall. The latter uses ∫β=Var_- b, ∫λ=Var_-log b for locally AC b. All previous constants can be optimized in a.

An even more direct square-root absorption holds with the weaker requirement of finite negative variation of sqrt(b), including unbounded upward excursions. For locally AC b put

    H(s)=D+∫₀ˢ β L,     W(s)≤H(s),
    H_s≤sqrt(H) sqrt(2/b) β.

Comparison with the scalar differential inequality, regularizing H+ε when H=0, yields

    G(s)+V_ex(s) ≤ [sqrt(D)+sqrt(2)Var_-(sqrt b)]².         (4)

Here the variation is over the prefix, since ∫sqrt(2/b)β=2sqrt(2)Var_-(sqrt b). This gives an explicit bound without exponential amplification; (3) and (4) are alternative valid bounds. No claim of physical NS attainment of these scalar inequalities.

## 4. Thresholds merely BV, including jumps and singular continuous variation

The measurable envelope payment in §1 remains valid without BV. The exact derivative proof needs extra regularity, or all changes of b must be included explicitly. Suppose b≥1 is locally BV with right-continuous representative and specified endpoints; χ remains AC and continuous. By the BV chain rule for a C¹ function of (χ,b),

    dG + R ds = (α−2)χ R ds − L db^c + Σ_j ΔG_j δ_{s_j},  (5)

where db^c denotes the continuous part of the signed Stieltjes measure, and

    ΔG_j = G(χ(s_j),b(s_j+))−G(χ(s_j),b(s_j−))
         = −∫_(b(s_j−))^(b(s_j+)) L(χ(s_j),v) dv,

where L(χ,v)=log(χ/v) if χ>v and 0 otherwise (no logarithm for χ≤0).

The continuous chain uses the continuous-value representative at nonjump points; the actual one-sided endpoints at jumps enter the displayed exact differences. There are no additional jumps from χ. Integrate (5) with these endpoints, including every jump in the interval convention. The positive variation of G due to a downward threshold jump is included, not lost by a.e. differentiation.

For fixed χ, b↦G is nonincreasing. The masked sqrt(G) is continuous and locally Lipschitz in b≥1; whenever G>0,

    |∂_b sqrt(G)| = L/(2sqrt(G)) ≤ 1/sqrt(2b).

This bound extends to changes crossing G=0 by integration over the genuine positive domain and continuity at contact. For downward jump b_-→b_+, setting δ_j=sqrt(2)(sqrt(b_-)-sqrt(b_+))≥0 yields

    sqrt(G_+)−sqrt(G_-)≤δ_j,
    ΔG_j≤2sqrt(G_-)δ_j+δ_j².

For upward jumps ΔG_j≤0. Define H=D plus the accumulated positive continuous threshold contribution ∫ L(-db^c)_+ and the sum of positive jumps ΔG_j; from (5), W≤H. H is nondecreasing BV on compact prefixes, and its continuous part obeys

    dH^c ≤ sqrt(H) sqrt(2/b)(−db^c)_+.

At downward jumps ΔH≤2sqrt(H_-)δ_j+δ_j², so sqrt(H_+)−sqrt(H_-)≤δ_j; this also works with H+ε. Apply the continuous BV chain rule to sqrt(H+ε), integrate and let ε→0. The sum of continuous and jump costs is exactly bounded by sqrt(2)Var_-(sqrt b), giving (4) also in this full BV case. This uses only actual threshold changes and avoids any unproved ordinary derivative for a BV function.

In particular, for nonincreasing b≥1 the negative variation of sqrt b≤sqrt(b(0))−1, so (4) works irrespective of individual jumps and rates; for nondecreasing b it is zero.

## 5. Sufficient continuation and necessary obstruction

For a fixed actual f≥0 integrable in s, b=1+f BV as above, if

    sup_{s<s*} I_b(s) < ∞
    and Var_-(sqrt b; [0,s*)) < ∞,

then §3–4 imply ∫R<∞, hence total positive variation of log B finite by §1. Consequently B≤B(0) exp(V_+), and

    ||u||₃ ≤ C_S^(1/2) (UZ)^(1/4).

The known Escauriaza–Seregin–Šverák endpoint continuation theorem (2003, DOI https://doi.org/10.1070/RM2003v058n02ABEH000609) excludes finite maximal singular time for this admissible solution. Thus for ANY such threshold f with finite stated costs, a singular history necessarily has sup I_b=∞. No special order or persistence of the excursions is required, nor a positive lower bound of U. This is a new conditional signed continuation gate, not a proof of the required source estimate.

For arbitrary measurable f with no BV hypothesis, §1 alone still gives the exact equivalence V_+ finite iff V_ex finite; (1)–(5) cannot be asserted without proper threshold regularity. Neither bounded B nor finite time alone has been shown to imply a bounded signed I_b.

**GLOBAL REGULARITY — OPEN.** No new viscosity expenditure; full J_E/A and ¾D3 unchanged.
