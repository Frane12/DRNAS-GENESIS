# GENESIS — exact moving-alpha Bihari absorption and record-margin saturation

27 Dec 2026. **DOKAZANO** conditional sublinear feedback implication, precise saturation law and its stronger logarithmic necessary record margin, for regular moving thresholds. **OTVORENO** actual full NS signed feedback upper bound (fixed fraction OR logarithmic margin). No new dissipation, J_E/A or reserved ¾D3.

Notation as in EXACT_GENERAL_INTEGRABLE_ENVELOPE_MOVING_THRESHOLD_ALPHA.md. Original energy clock s=log(U0/U), b=1+f≥1, χ=UY/(νZ²), α=ZY'/(2Y²) on Y>0. For locally AC b define G_b(x)=x−b−b log(x/b) if x>b and zero otherwise, ℓ=log_+(χ/b), V_b=∫₀ˢ(χ−b)_+ dσ, and W=G_b(χ)+V_b. The exact signed law is

    I_b(s)=∫₀ˢ1_{χ>b}(χ−b)(α−2)dlogZ
          = W(s)−G_{b(0)}(χ(0)) + ∫₀ˢ b'ℓ dσ.

W is nonnegative, locally AC. Write G0=G_{b(0)}(χ(0)), D=C+G0. With no monotonicity assumed, a hypothetical uniform feedback bound

    I_b(s)≤ C+θ W(s),     0≤θ<1,

would imply (1−θ)W≤D+∫b'_-ℓ. This bound is NOT yet proved from the original equations.

## 1. Conditional Bihari control with exact constant

On χ>b, put x=χ/b=e^ℓ. The elementary e^ℓ−1−ℓ≥ℓ²/2 gives

    ℓ² ≤ 2 G_b(χ)/b ≤2W/b.

The bound applies trivially off the mask. Define β(s)=sqrt(2/b(s)) b'_-(s), B_-(s)=∫₀ˢ β dσ. If B_-(S*)<∞ (e.g. any decreasing b≥1 with finite initial b), let a=1−θ>0 and H(s)=D+∫₀ˢ β sqrt(W) dσ. By the assumed feedback at s=0, D≥aG0≥0. Then H≥aW and H'≤β sqrt(H/a) a.e. Apply chain rule to sqrt(H+ε) and let ε↓0 to handle zero initial H. This proves

    sqrt(W(s)) ≤ sqrt(D/(1−θ)) + B_-(s)/(2(1−θ)).

All constants uniform over arbitrary switching and accumulated reactivations. Combine uniform W bound with fixed ∫₀^{S*}f<∞ and V_+(log B_c)≤∫f+V_b≤∫f+W to get bounded B_c. Then the known endpoint L∞_t L³_x criterion via Sobolev interpolation yields continuation. No U floor assumed; no K_rec bound assumed. The proof is conditional on the actual feedback upper bound, not a way of obtaining it from this algebra.

## 2. Exact obstruction to deriving a strict coefficient purely by algebra

At b=1 the boundary is identically zero, and

    I_1(s)=W(s)−G0.

Thus the proposed strict θ<1 estimate is precisely a uniform W bound in this case, not an independent deduction. A simple scalar-clock countermodel (not a Navier–Stokes path) makes the distinction explicit: choose any χ=χ0>1 constant, U=U0 e^(−s), B_c=B0 e^((χ0−1)s), Z=B_c/U, define physical time by dt/ds=U/(2νZ) and Y=νχ0 Z²/U. Then U'=-2νZ, Z'=2Y, α=2+1/χ0 (verify by differentiating Y). Physical time approaches a finite T as s→∞, the original scalar energy account is finite, U→0 and product unbounded, I_1=(χ0−1)s, W=G0+I_1. No pressure, Leray or actual full velocity is supplied, so this is not an NS counterexample. It excludes proving θ<1 from scalar energy/alpha identities alone.

At every running W-record time s, W(s)=W*(s)=max_{σ≤s}W(σ), the exact signed identity and √W boundary inequality give

    I_b(s)≥W(s)−G0−B_-(s)sqrt(W(s)).

Consequently any unbounded W with finite B_- must have liminf I_b/W≥1 along such records. If b is decreasing, also I_b≤W−G0 and ratio tends to 1. With finite total positive and negative weighted variations the upper bound similarly yields ratio→1. This is not a prediction that I_b/W is monotone, nor a claim of divergence at all times. It applies along running W records; the actual full source may or may not satisfy these kinematic necessary conditions on a hypothetical singular path.

## 3. Stronger logarithmic record margin when negative variation is finite

Assume in addition M=∫₀^{S*} b'_- dσ<∞ (true for the usual decreasing integrable envelopes). For x≥1, log x≤x/2 (min of x/2−log x at x=2 is 1−log 2>0), so g(x)=x−1−log x≥x/2−1. On the active mask,

    ℓ≤log[2(1+g(x))]≤log[2(1+G_b)]≤log[2(1+W*)].

Thus negative moving-boundary cost R_-(s)=∫₀ˢ b'_-ℓ dσ is actually sublogarithmic in unbounded W*. To see this, fix σ0<S*. On the compact earlier prefix R_-(σ0) is finite. For all later s,

    R_-(s) ≤ R_-(σ0) + (∫_(σ0)^(S*) b'_-) log[2(1+W*(s))].

If W*→∞, divide by the logarithm, take limsup, then σ0↑S*. The tail variation tends to zero, proving R_-=o(log(2+W*)). At W records we therefore have

    I_b(s) ≥ W(s)−G0−o(log(2+W(s))).

An independent full-NS upper bound only at W records of the form

    I_b(s) ≤ W(s)−ε log(1+W(s))+C      for some ε>0

would already exclude unbounded W, strictly weaker than fixed θ<1. No such logarithmic deficit is presently proved. The proof needs finite negative variation, and provides no predetermined slower-than-logarithmic bound for the adverse boundary if W* grows at unknown rates. In particular do not replace the required margin by another guessed weaker margin without proof.

## 4. BV threshold extension, optional for piecewise/recentered threshold implementations

For b≥1 right-continuous locally BV with locally AC χ, use exact Stieltjes chain rule with continuous part db and at each jump s_j the exact correction

    ΔG_j = −∫_(b(s_j−))^(b(s_j)) log_+(χ(s_j)/r) dr.

This follows directly by integrating ∂_b G_b=−log_+(χ/b) at fixed χ (χ has no jump). V_b and the physical-time I_b are continuous integrals, so ΔW_j=ΔG_j. The signed law becomes

    I_b=W−G0 + ∫ ℓ db_cont + Σ_j ∫_(b_−)^(b_+) log_+(χ/r)dr.

A valid local proof of the chain rule is to parameterize the graph by clock plus total variation and insert monotone interpolation of b across its jumps, holding χ, I_b and V_b fixed on the inserted intervals. The interpolated b is locally Lipschitz, χ locally AC after this nonexpansive time change; then apply the ordinary chain rule. This makes all jump costs explicit, including infinitely many locally summable jumps. All original expressions use right/left endpoint conventions consistently.

Define total adverse variation clock B_- to include continuous ∫sqrt(2/b) db_cont^- and downward-jump increments ∫_(b_+)^(b_−) sqrt(2/r) dr. The boundary estimate ℓ≤sqrt(2G_r/r) holds on this inserted graph. If feedback holds at all physical times, H=D+total adverse boundary cost satisfies H≥aW there. Inside any downward jump H and W increase by exactly the same adverse cost, so H−aW increases by θ times that cost, nonnegative. Inside upward jumps H constant and W decreases. Thus H≥aW also on the inserted graph; the Bihari argument applies unchanged with the extended B_-. In the logarithmic proof use the unweighted negative variation and include the same jump integral; across a monotone jump W lies between its endpoint values, so running graph maxima do not exceed the corresponding completed physical extrema. For unbounded W use record or approximate-record times with W*/W→1; the logarithmic estimate holds there (or by endpoint one-sided limits). No additional term is omitted for switching b.

**GLOBAL REGULARITY — OPEN.** The signed pressure/deformation/Fourier dynamics must provide a genuinely independent feedback inequality. In particular b=1 makes plain that algebraic repetition of the original identity cannot close this final obligation.
