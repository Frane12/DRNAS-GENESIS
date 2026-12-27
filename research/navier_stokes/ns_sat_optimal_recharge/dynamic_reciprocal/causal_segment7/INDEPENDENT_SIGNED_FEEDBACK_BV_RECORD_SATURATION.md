# Independent signed feedback absorption — BV thresholds and sharp record margin

27 Dec 2026. **DOKAZANO**: conditional θ-feedback absorption with explicit constants including exact BV jumps and singular continuous drift; refined necessary record saturation and sufficient sublinear record margins. **OTVORENO**: obtain the feedback hypothesis (or a suitable record margin) uniformly for arbitrary actual NS histories. No fresh J_E/A or reserved ¾D3.

Use the definitions and exact identities of INDEPENDENT_MOVING_ALPHA_THRESHOLD_BV_ABSORPTION.md. Thus raw U,Z,Y,c, χ, B=UZ, log-energy clock s=log(U0/U), χ_s=χ[(α−2)χ−1] where Y>0, and (log B)_s=χ−1. Assume b=1+f≥1 is locally BV with right-continuous representative, f≥0 integrable in s on the actual clock range 0≤s<s* (finite or infinite). On nonzero classical preterminal prefixes,

    R=(χ−b)_+,  L=log(χ/b) if χ>b, zero otherwise,
    G=χ−b−b log(χ/b) if χ>b, zero otherwise,
    V_ex(s)=∫₀ˢR dσ,   W=G+V_ex,
    I_b(s)=∫₀ˢ1_(χ>b)(α−2)χ(χ−b)dσ.

No α evaluation off mask. G is C¹ in χ real, b>0 (both partials zero at equality). The exact BV identity is

    W(s)=G(0)+I_b(s)−∫_(0,s] L db^c + Σ_(0<s_j≤s) ΔG_j,
    ΔG_j=−∫_(b(s_j−))^(b(s_j+)) L(χ(s_j),v) dv.

Here db^c is the continuous BV part; χ is AC and has no jumps. Set the nonnegative cumulative adverse threshold drift

    A(s)=∫_(0,s] L(-db^c)_+ + Σ_(0<s_j≤s) (ΔG_j)_+.

Then W≤G(0)+I_b+A. All later bounds are on this actual drift; neither tilt nor measure is a new physical damping term. Write the total weighted negative variation

    B_-(s)=∫_(0,s] sqrt(2/b)(-db^c)_+
              + Σ_(0<s_j≤s,b_+<b_-) ∫_(b_+)^(b_-) sqrt(2/v)dv
           =2sqrt(2) Var_-(sqrt b;[0,s]).

On the positive mask G/b=e^L−1−L≥L²/2, so L≤sqrt(2G/b). This is also zero off mask. For a fixed χ and a downward threshold jump, G is nondecreasing as b decreases, and |∂_b sqrt G|≤1/sqrt(2b) in the positive region. Integrating across contact by continuity yields

    sqrt(G_+)−sqrt(G_-)≤δ_j=sqrt(2)(sqrt(b_-)-sqrt(b_+)),
    ΔG_j≤2sqrt(G_-) δ_j+δ_j².

The corresponding jump of B_- is 2δ_j. Upward jumps contribute no adverse cost.

## 1. Conditional θ absorption, verified constants

Suppose for some C and 0≤θ<1 the actual source obeys the signed feedback bound

    I_b(s)≤ C+θ W(s)                                       (Hθ)

on every preterminal prefix. Set a=1−θ∈(0,1], D=C+G(0)≥0 (valid by Hθ at s=0), H=D+A≥0. Then aW≤H. The continuous positive drift measure satisfies

    dH^c≤sqrt(G) dB_-^c≤sqrt(H/a) dB_-^c.

At a downward threshold jump, G_-≤W_-≤H_-/a, hence

    ΔH≤2sqrt(H_-/a)δ_j+δ_j²,
    H_+≤(sqrt(H_-)+δ_j/sqrt a)²

since a≤1. This last comparison uses θ≥0; it is not asserted for arbitrary negative θ. Regularize sqrt(H+ε), ε>0, so that its continuous derivative is controlled by dB_-^c/(2sqrt a) even when H=0. At jumps sqrt(H_++ε)−sqrt(H_-+ε)≤δ_j/sqrt a, by the same upper comparison using H_-+ε. Integrate the continuous measure plus all jump increments, then ε↓0:

    sqrt(H(s)) ≤sqrt D + B_-(s)/(2sqrt a).

Consequently

    sqrt(W(s)) ≤sqrt[(C+G(0))/(1−θ)] + B_-(s)/[2(1−θ)].    (6)

The finite total cost B_-(s*) and f∈L¹ give uniform W and

    V_+(log B)=∫(χ−1)_+ ds
              =∫min((χ−1)_+,f)ds+V_ex <∞.

Thus B≤B0 exp(V_+), ||u||₃≤C_S^(1/2)B^(1/4) is uniformly bounded, and the known Escauriaza–Seregin–Šverák endpoint continuation theorem precludes a finite maximal singular time in this admissible solution. This conditional implication does not prove (Hθ).

The same estimate holds under (Hθ) only at true upward record times of W, including W(0), as follows. W is locally càdlàg and H=D+A nondecreasing. Let W*(s)=sup_(0≤σ≤s)W(σ). For every level m between W(0) and W*(s), there is a first time σ≤s with W(σ)≥m: take the infimum of crossing times and use right continuity. This time is an actual upper record since earlier W<m. At σ, aW(σ)≤H(σ)≤H(s). Taking m↑W*(s), including initial value separately, gives aW*(s)≤H(s). Replace W by W* in the preceding comparison; in particular G≤W≤W*≤H/a. This record-only version is strictly weaker in required source coverage, and does not rely on attained maxima at arbitrary left limits. A finite initial prefix can be absorbed into an enlarged C if the hypothesis starts at sufficiently late records.

## 2. Necessary saturation: weighted drift is little-o of square-root record

Let W* be the true running supremum. On each compact prefix,

    A(s)≤B_-(s) sqrt(W*(s)).

For the continuous part this follows from L≤sqrt(2G/b). At a downward jump, the exact integral of L in the threshold variable is bounded by sqrt(W*) times ∫_(b_+)^(b_-) sqrt(2/v)dv, because G along the jump is at most G_after≤W*. This uses the full jump integral; no a.e. derivative omits it.

If total B_-(s*)<∞ and W*(s)→∞, improve the displayed big-O to

    A(s)=o(sqrt(W*(s))).                                   (7)

Indeed fix a prefix σ₀ with finite drift A(σ₀). Split A(s)=A(σ₀)+tail. Given ε>0 choose σ₀ so tail weighted negative variation≤ε. Then tail≤ε sqrt(W*(s)); divide by sqrt(W*(s)) and let s↑s*, followed by ε↓0. This needs no monotonicity of χ or W; only W* nondecreasing.

If a finite singular T* exists, endpoint continuation implies sup B=∞ on its smooth prefix. As V_+(log B)≥log B−log B0 and V_+ is nondecreasing, V_+→∞; integrable f gives V_ex→∞, hence W,W*→∞. On each true divergent W-record sequence s_j with W(s_j)=W*(s_j), exact signed account gives

    I_b(s_j) ≥ W(s_j)−G(0)−A(s_j)
             = W(s_j)−G(0)−o(sqrt(W(s_j))).                (8)

It is only a lower saturation bound, not an equality: upward threshold drift can force I_b even higher. A putative signed deficit upper bound I_b≤W−a₀ sqrt(W)+C₀, a₀>0, on late true records would already contradict (8), and is weaker than a fixed θ<1 fraction as W→∞. The existence of such a bound is not proved.

## 3. Stronger log-margin from finite unweighted downward variation

Let V_b=Var_- b, assume V_b(s*)<∞. For L≥0, g=G/b=e^L−1−L, so

    e^L/(1+g)=1/(1−Le^(−L)) ≤ e/(e−1),

because max_(L≥0) Le^(−L)=1/e. Thus L≤log[(e/(e−1))(1+G/b)]≤log[(e/(e−1))(1+W*)]. This bound applies along each downward jump as above, since b≥1 and G is at most its after-jump value. So

    A(s)≤V_b(s) log[(e/(e−1))(1+W*(s))].

Again split a fixed early prefix from a tail with arbitrarily small remaining V_b. For W*→∞ obtain

    A(s)=o(log(1+W*(s))).                                   (9)

Therefore each divergent true W-record in a hypothetical singular history must obey

    I_b ≥ W−G(0)−o(log(1+W)).

Any fixed positive logarithmic record deficit, I_b≤W−a₀ log(1+W)+C₀ with a₀>0, would suffice to contradict singularity under finite V_b, without a uniform θ<1. This proves an implication, not the desired feedback bound. A deficit diverging arbitrarily slowly below the log scale is not automatically enough from (9).

## 4. Energy degeneration clock: no added unweighted-variation premise for log margin

Under U→0 the actual log-energy clock endpoint s*=∞. If f=b−1 is nonnegative integrable there and Var_-(sqrt b)<∞, then there exists a sequence σ_n→∞ with b(σ_n)→1, selected off the negligible representative ambiguities. For every fixed s, use the negative variation bound to get

    sqrt b(s) ≤ sqrt b(σ_n)+Var_-(sqrt b;[s,σ_n]).

Let n→∞. Hence

    1≤sqrt b(s)≤1+Var_-(sqrt b;[s,∞)),

so b is uniformly bounded and b(s)→1 as s→∞. If V=Var_-(sqrt b;[0,∞)) then by continuous chain rule and elementary jump differences,

    Var_- b ≤ 2(1+V) V <∞.

Thus in the U→0 sector (9) and the corresponding logarithmic necessary record margin require no extra unweighted variation assumption beyond the original f∈L¹ and weighted B_- finite. For positive terminal U, the clock range can be finite; integrable f need not bound b near that endpoint. There (7) remains valid from finite weighted variation, while (9) requires the additional unweighted variation condition or a separate verified bound for actual b.

## 5. Remaining critical task

All these implications preserve the exact signed feedback source. No ordered regeneration, fixed number of episodes, bounded K_rec, monotonic χ, or energy floor assumed. A measurable L¹ envelope alone pays its own sector but does not permit the BV chain without more regularity. Conditions (Hθ), a signed square-root record deficit, or the specified logarithmic record deficit are still unproved for arbitrary NS data. No claim that these necessary saturation laws exclude full dynamic realization at critical record scales.

**GLOBAL REGULARITY — OPEN.** Full J_E/A and ¾D3 preserved.
