# CORE — integrable moving alpha envelope: escaping spikes and moving-term obstruction

27 Dec 2026. **DOKAZANO**: no nonnegative fixed L¹ envelope can remove divergent positive product variation in scalar clock histories; even the signed moving integral alone may have a uniform upper bound while the true excess and storage diverge, because the threshold derivative carries an uncontrolled negative contribution. Also a sharp scope refinement when the negative variation of the threshold is finite. These are exact scalar/functional obstructions, not actual NS singular paths. The actual compact R³ finite-history obstruction is archived separately. No additional J_E/A or ¾D₃.

## 1. Clock law and exact moving identity

Use the positive energy clock s=log(U₀/U), ds=2νc dt, with c=Z/U, χ=UY/(νZ²), Y=Z'/2. Along smooth nonzero prefixes (or the explicit scalar histories below),

    (log Z)_s=χ,
    (log(UZ))_s=χ−1,
    α−2=χ_s/χ² + 1/χ   where χ>0.

Let f≥0 fixed with f∈L¹(0,∞), set b=1+f≥1. For the derivative identity assume b locally absolutely continuous on the actual clock range; if f is merely measurable, the residual inequality below still holds but b' term is NOT defined. Define

    G_b(χ) = χ−b−b log(χ/b), χ>b;   0 otherwise.

G_b≥0 and on χ>b its partial derivatives are 1−b/χ with respect to χ and −log(χ/b) with respect to b; both tend to zero at χ=b. Thus the glued function is C¹ on χ∈R,b>0 (no logarithm used when χ≤b), and the absolutely continuous chain rule holds through arbitrary tangencies and accumulations on each compact preterminal s interval. Define the actual moving signed source

    I_b(S)=∫₀^S1_{χ>b}(χ−b)(α−2)dlog Z.
    R_b(S)=∫₀^S(χ−b)_+ ds.

Since dlogZ=χ ds and α−2=χ_s/χ²+1/χ on the mask,

    I_b = G_b(S)−G_b(0) + R_b(S) + ∫₀^S1_{χ>b} b_s log(χ/b) ds.

The last term has its actual sign; no independent energy debit. This equality is a criterion only after that term and the actual source are controlled jointly.

## 2. Arbitrary fixed L¹ envelope cannot hide infinite product variation

Pointwise

    (χ−1−f)_+ ≥ (χ−1)_+ − f,

so for every finite S,

    R_b(S) ≥ ∫₀^S(χ−1)_+ds − ||f||₁.

If the total positive variation of log(UZ) diverges, then R_b necessarily diverges for EVERY such f, independent of how f was selected. This covers both finite-s and infinite-s endpoints. No assertion requiring every episode positive or a minimum duration. In particular a finite-L¹ perturbation of 1 cannot cover an infinite-area sequence of arbitrarily short high regenerations. 

As an exact explicit finite-time scalar model define U=U₀e^(−s), Z=Z₀exp(q(s)), q'=χ, and t(s)=∫₀^s U/(2νZ). Then U'=-2νZ, Y=Z'/2 and all above identities hold by the actual smooth change of variable on preterminal prefixes. The two examples in CORE_ORDER_INDEPENDENT_ALPHA_REGENERATION_OBSTRUCTIONS.md yield positive product variation ∞ with finite s* (U*>0) and with s*=∞ (U→0), respectively. For the latter, χ=2+2cos s, q=2s+2sin s, so |χ_s/χ|≤2 when χ>1. Difference between I_b and I_1 is exactly

    I_b−I_1 = −∫[(χ−1)_+−(χ−b)_+] (χ_s/χ+1) ds,

where ratio is evaluated only when χ>1, hence |I_b−I_1|≤3||f||₁. For b=1 the moving derivative vanishes, and I_1=G_1(S)−G_1(0)+∫(χ−1)_+→∞. Thus this scalar history has I_b→∞ for EVERY nonnegative L¹ f, even though χ bounded and α−2 switches sign infinitely often. Scalar identities alone give no desired bound.

## 3. Opposite obstruction: moving derivative can absorb divergent storage and excess

Even a uniform upper bound on I_b **alone** need not imply R_b finite without controlling the moving derivative. Construct a smooth scalar χ and one fixed smooth f≥0 in L¹(0,∞). Use disjoint cycles near each integer n≥1, with height H_n=4^n, plateau length w_n=2^(−n−2), and transition length ε_n=2^(−6n). Let a fixed C∞ nondecreasing function θ on [0,1] be flat at endpoints with θ(0)=0, θ(1)=1. Such a cutoff exists, e.g. normalized integral of a positive compactly supported smooth bump. In the nth cycle:

- on [n,n+ε_n], let χ=H_n θ((s−n)/ε_n), f=χ;
- on [n+ε_n,n+2ε_n], let χ=H_n, f=H_n[1−θ((s−n−ε_n)/ε_n)];
- for the next w_n units, let χ=H_n, f=0;
- on the following ε_n units, let χ=H_n[1−θ((s−n−2ε_n−w_n)/ε_n)], f=0;
- outside these intervals χ=f=0.

These definitions glue C∞ because endpoints flat, with no accumulation at any finite s. In particular f is locally AC on the entire half-line, not merely preterminal. The intervals fit inside (n,n+1). Exactly

    ∫f ≤ Σ 2 H_n ε_n <∞,
    R_b along plateaus ≥Σ(H_n−1)w_n=∞,
    q(s)=∫χ has contributions H_n w_n=2^(n−2).

With U=U₀e^(−s), Z=Z₀e^q as above, t*≤U₀/(2νZ₀)<∞, U→0,Z→∞, UZ→∞ (q(s)≫s), original scalar energy identity exact. The mask is empty throughout ascent since b=1+χ. During initial plateau taper and full plateau χ_s=0, and I_b rises by at most H_n(ε_n+w_n). On descent f=0; the χ_s term is nonpositive on the mask. Its complete signed contribution during descent is exactly

    ∫_{χ>1}(χ−1)χ_s/χ ds = [χ−logχ]_(H_n)^1 = −H_n+1+log H_n,

while ∫(χ−1)_+ds≤H_n ε_n. Thus net nth cycle increment is at most

    −H_n+1+log H_n + H_n(w_n+2ε_n).

For sufficiently large n this is ≤−H_n/2. Every partial rise before the next descent can add at most H_n(w_n+2ε_n)=O(2^n). The previous complete cycles contribute at most a fixed finite constant minus H_(n−1)/2=−4^(n−1)/2, which dominates O(2^n). Therefore sup_{S<∞} I_b(S)<∞, indeed I_b becomes large negative over successive complete cycles. At a full plateau, however, G_b=H_n−1−log H_n→∞, and R_b→∞. The negative threshold-variation term is necessarily large enough to absorb these divergences in the exact identity. 

This explicitly falsifies inference from bounded I_b alone and f∈L¹ to bounded product variation; it does not falsify a criterion which retains and controls the entire moving term. It is not a counterexample to the fixed threshold b=1 criterion. The above f is one predetermined smooth integrable function, fixed once the scalar model is constructed; this example is not claimed to work for every f. The previous bounded-χ history shows divergence of I_b for every f.

## 4. Finite negative threshold variation prevents this absorption at high records

Suppose b≥1 with finite supremum B_* and V_- =∫ (b_s)_- ds<∞ on the actual clock range. At a time S of a running maximum χ=x≥max(B_*,1),

    G_b(S)≥x−B_*−B_* log x,
    ∫₀^S1_{χ>b} b_s log(χ/b)ds ≥−V_- log x.

Since R_b≥0,

    I_b(S)≥ x−B_*−(B_*+V_-)log x −G_b(0).

Therefore a uniform upper bound on I_b forces supχ<∞. This record argument does not assume χ monotone, a finite number of episodes, or positivity of the integrand. If the maximum is not attained at the terminal endpoint, apply to compact preterminal running maxima. Once supχ bounded, the same lower bound for the moving term gives R_b(S)≤sup I_b+G_b(0)+V_- log max(1,supχ), hence product positive variation finite by section 2. Consequently UZ bounded and standard endpoint L∞_t L³_x continuation applies by interpolation. The moving criterion with controlled negative variation remains conditional until its actual source is bounded from above.

In particular if s*<∞ and f is locally AC on the entire [0,∞), then B_* and V_- are finite on [0,s*]. If f is only locally AC on the preterminal range [0,s*), this does not follow; unbounded spikes accumulating at s* may be allowed. For infinite s*, nonnegative smooth L¹ f need not have finite total variation or finite supremum; section 3 shows why this matters. One can alternatively assume directly finite negative variation plus bounded b; on the entire half-line an integrable nonnegative f with finite negative variation is bounded, because after any high peak it must subsequently reach arbitrarily small values (otherwise its integral diverges) and this drop costs negative variation. No monotonicity of f is necessary.

## 5. Physical scope

The real finite compact R³ witnesses in CORE_SIGNED_ALPHA_FINITE_HISTORY_FIXED_ENERGY_OBSTRUCTION.md establish unbounded accumulation of the fixed clipped-log source across distinct data with the same U₀,ν and arbitrarily short physical times. They also show that a large local source cannot be dismissed purely because the time interval shrinks. For any b bounded near s=0 with finite negative variation there, their high χ spikes at small s cannot be hidden by that envelope either: along compact preterminal χ maxima apply the record lower bound in section 4 with common B_*,V_- on a fixed short s range. Indeed total energy changes before the observation time by O(1/λ) in those finite histories, so s→0. This rules out a bound depending only fixed U₀,ν,the fixed envelope and horizon, not a bound depending on whole u₀. 

None of these scalar histories establishes actual same-fluid infinite regeneration, nor do distinct compact fields imply a counterexample to global existence. The remaining missing step is the actual full nonlinear time-compatible bound on the signed α source (and moving derivative if used) for each fixed physical fluid. **GLOBAL REGULARITY — OPEN.**