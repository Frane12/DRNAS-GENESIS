# CERBERUS — finite full-modal adversarial certificate, original signed margins and initial nested-scale obstruction

**DOKAZANO:** exact finite-support Fourier jet recursion including all generated modes and pressure; precise original signed certificate protocol; a rigorous fixed-admissible-data obstruction to arbitrarily high initial nested spectral seed increments, independent of disjoint spatial supports. **OTVORENO:** universal dynamic incompatibility of the adversarial signed source across one actual fluid's entire history. Finite tests are not R³ UNSAT. No new J_E/A, no new ¾D3.

The original ledger is the actual full coupled geometric law in GENESIS_INTRINSIC_GEOMETRIC_WEIGHTED_COERCIVITY.md and GENESIS_DYNAMIC_ADVERSE_SELECTOR_AND_ADAPTIVE_KAPPA.md (b1432cfc, 9dd6, raw oscillator 0fd986, C0 correction fd92/f6d99, entropy 9692055). The following is a joint falsification protocol on that **one** ledger, not simultaneous reuse of alternative storages.

## 1. Freeze initial data, normalization and finite domain before searching

Choose a finite lattice support S0⊂Z³ (torus with normalized spatial averaging), finite rational real/imaginary amplitude and phase grid or a specified finite algebraic parameter set, a fixed ν>0, fixed ε>0, threshold b_thr≥1, κ>0 or a predeclared actual AC adaptation with derivatives. Keep each candidate's reality u_(-k)=conj u_k, solenoidality k·u_k=0, zero mean unless explicitly tracked. Fix physical initial energy U0=Σ|u_k|² and an **independent** initial Sobolev cap
    W_s²=Σ_k [Σ_(|α|≤s) k^(2α)] |u_k|² ≤W_*², integer s≥3,
with derivative weights (or a declared equivalent Bessel norm instead). If adversarial ensembles at different resolution are compared, keep the same U0,ν,W_* and ε; do not silently renormalize every candidate amplitude or change ν to obtain a better diagnostic. Normalizing the velocity itself must be included in the exact data and all source evaluation; it changes physical time and nonlinearity. Fixed U0 and Z0 are not a substitute for W_* control.

For rational Fourier coefficients and rational ν all polynomial modal contractions are rational, but regulated logarithmic densities and their integrals are not automatically rational. Interval integration with validated remainder is needed for those observables. A finite rational grid need not contain any field satisfying exact U0 equality: report an empty admissible domain as such, never as physical UNSAT. Freeze candidate domain, seed/table hash, support and all strict objective tolerances before evaluating. If using a fixed energy normalization involving an algebraic factor, certify it with exact algebra or directed intervals, not a floating equality.

A periodic finite-support initial field is not a finite-support NS trajectory: full nonlinearity populates new modes immediately. A periodic example by itself is not a finite-energy R³ field. Any R³ localization or Gaussian packet lift needs a separate proof with actual pressure, full support and strict margin survival; no periodic record or sign transfers automatically.

## 2. Full-modal signed Fourier jet generator and pressure

Use complex unitary coefficients in the declared torus convention; here normalized torus average gives standard convolution. Let u(t)=Σ_(r≥0)u_r t^r locally in formal coefficients, with u_r=∂_t^r u(0)/r!, not raw derivatives. For exact finite order r the full PDE recursion is

    u_(r+1)(k) = [−ν|k|² u_r(k)
       −iΠ_k Σ_(j=0)^r Σ_(p+q=k) (u_j(p)·q) u_(r−j)(q)]/(r+1),
    Π_k=I−kkᵀ/|k|²   (k≠0).

At k=0 the derivative of mean is zero by incompressibility and exact convolution (choose Π_0=I and evaluate mean cancellation, rather than arbitrary division). The pressure coefficient, zero mean gauge, is

    p_r(k)=−Σ_(j=0)^r Σ_(p+q=k)
       [(k·u_j(p))(k·u_(r−j)(q))]/|k|²,  k≠0.

These recursions include every newly generated mode. At order r+1 support lies within the union of prior support and all sums S_j+S_(r−j), in particular within (r+2) copies of S0 under Minkowski addition (with zero inserted if needed for lower orders). Retain exact zeros as verified cancellations. Do not equate projection to deleting physical nonlinear modes above S0 or the display cut-off. Reality and solenoidality must be rechecked after each jet order. Record support size and hashes for jet, pressure and residual. For an exact modal trajectory over nonzero time rather than instantaneous jets, use validated continuum residual/time propagation including all generated modes, or an explicitly labeled numerical Galerkin evolution with spatial/time controls. Taylor coefficients alone do not prove an interval sign.

Polynomial diagnostics from actual jets: U,Z,A,B3,P,G_A, raw Y_ens=P−νA=Z'/2, full material pressure/time derivatives, and their exact signed moment identities U'=-2νZ, A'=2G_A−2νB3. Distinguish Y_ens from the normalized covariance Y below. The full signed derivatives of regulated entropy and pressure use the actual Hessian and full fields, not independent scalar forcings.

## 3. Complete signed objective margins; no favorable-sector cherry picking

Use the original actual physical normalization:

    p=P/Z, k=(P−νA)/Z, c=Z/U, m=A/Z, K_c=m/c=UA/Z²,
    χ=k/(νc), π=p/(νc)=χ+K_c, ds/dt=2νc.
    ρ=|ω|²/Z, b=log(1+ρ/ε), B=∫ρb,
    C0=∫[ρ−ε b], B_e=B−C0, λ=B/B_e∈[1,2].
    D_e=(D_b+I_F/2)/(cB_e), x=K/B_e, Y=x/(νc),
    P0_pressure=∫[−ω·H_pω/Z], P_W=∫(b−B)[−ω·H_pω/Z].
    z_e_raw=P0_pressure+λP_W/B,
    z=z_e_raw/(2ν²c²), p_hat=P0_pressure/(2ν²c²).
    a_e=1+χ+Y−2D_e, b_z=2+3χ−2D_e.
    ξ=(χ−b_thr)/χ on χ>b_thr, else 0.

K is the archived regulated physical covariance, not K_c. q=Sω, j=ω·q/Z, d=|∇ω|²/Z, d_j=j−pρ and h=j−kρ. Raw oscillator r=p+x satisfies exact

    r' = z_e_raw + G_geom + V_ν − r² − x²,

where G_geom is the exact b−C0 weighted strain-variance term plus density source square:
    G_geom=[Z^(-1)∫(b−C0)|q−pω|² + 2∫d_j²/(ρ+ε)]/B_e.
Keep actual V_ν (all signed viscosity and shared contractions) from the cited raw archive; it is not assumed nonpositive. Record both lower coercivity r²+x²≥p²/2 and **actual** signed difference z_e_raw+G_geom+V_ν−r²−x². A lower square alone is not an upper source bound.

For fixed κ, original exact normalized I ledger has

    F_κ=K_c+Y+κ H+1/(2κ)≥0, H=z_++Y²/2,
    S=ξ F_κ,
    L_κ=(κ b_z−1)z_+ +(1+κ Y)z_- + P0_alg+κ P1_alg,

with distinct algebra P0_alg, P1_alg:
    P0_alg= (π+Y)²/2+Y²/2+(1+χ)(π+Y)−χ
             −2(K_c+D_e)Y+(λ−1)πK_c−(χ−K_c)D_e,
    P1_alg= (a_e−K_c+χ)Y²+[λπK_c−(χ−K_c)D_e]Y.

The full signed net source is

    R_actual = ξ[Q_sp+κ 1_(z>0)J_e+κY(Q_Ksp−p_hat)−L_κ]
                +ξ_s F_κ
                +ξ κ_s [H−1/(2κ²)]    (last term only if κ variable),

using the **complete archived** Q_sp, Q_Ksp, J_e including mixed pressure, Hessian, strain, Fisher return and actual viscosity; do not replace them by their signs or by a separate local bound. For moving activation threshold,
    ξ_s=−(b_thr)_s/χ+b_thr χ_s/χ² on active sector,
zero off a.e.; fixed threshold derivative simplifies. For fixed κ'=0 omit only the actual zero term. At z=0 use applicable AC one-sided chain, not division through zero.

A serious CERBERUS candidate must report all signed margins, not just a single favorable or unfavorable coordinate:
1. χ−b_thr, Z', G=p−ν(m+c), actual U,Z and spectral K_c (and record K_rec only if true history establishes it); full time derivative signs.
2. Actual p,x,r, both r²,x², G_geom, z_e_raw, V_ν, raw net r'; their true signed values.
3. B,B_e,λ,D_e,C0, Y and z, each signed coefficient (κb_z−1) and (1+κY), and P0_alg, P1_alg, P0_alg+κP1_alg, L_κ.
4. Sufficient favorable selector margins f1=1+χ−D_e, f2=3(χ−1)/2−D_e, f3=Y, f4=1+2χ+Y−2D_e−K_c, f5=λπK_c−(χ−K_c)D_e, plus their actual derivatives if claiming residence or crossing. Failure of sufficient selector alone is not adverse net sign.
5. The common true source Q_sp, Q_Ksp, J_e, p_hat, activation return ξ_s F_κ, adaptive return and **R_actual**. Independent whole-ledger derivative check: I_s=ξ(χ_s+χ) and (I+S)_s=R_actual using full modal jets independently of separated formula. This catches omitted common cancellation or double spending.
6. Physical interval objectives, if claimed: all actual signed inequalities hold with declared strict margins on the entire validated interval; quadratic contributions and all stored endpoints/jumps included. A finite collection of pointwise favorable/adverse examples does not prove cumulative growth or defeat across arbitrarily many reactivations.

Strict margins should be encoded as inequalities interval lower bounds >δ on the specified side, with δ>0 frozen per objective. A robust joint objective can maximize minimum normalized margin over a declared list, with units and scale fixed; it must not discard an adverse pressure sign, ζ denominator, activation return, or physical initial budget to optimize a different number. Separate **simultaneously satisfied** vs merely coordinate-wise best witnesses. If no all-objective witness is found, record searched count, admissible count, certified successes/failures and interval-unknown count. SAT/SMT UNSAT is confined to the exactly encoded finite domain, including checked proof trace if used. Floating optimization failure is SEARCH INCONCLUSIVE. Continuous parameter boxes need validated bounds and exhaustive covering explicitly to infer finite-dimensional absence. None establishes continuum R³ UNSAT or excludes one infinite same-fluid history.

## 4. Exact obstruction to initial infinitely nested high spectral seed increments

The earlier compact disjoint-packet argument (EXACT_INITIAL_PACKET_SOBolev_COST_AND_DATA_SAFE_TIME.md) does not by itself forbid spatially nested packets whose derivatives overlap or cancel. A direct spectral estimate addresses such nesting **without disjoint spatial support**.

Let one fixed admissible u0∈H^s(R³), s>5/2, M=||u0||_(dot H^s) finite, Z0>0. For the actual sharp Fourier tail P_≥Λ and ω0=curl u0, Fourier Cauchy yields

    ||P_≥Λ ω0||∞
      ≤ c0 M [∫_(|k|≥Λ)|k|^(2−2s) dk]^(1/2)
      = c0 sqrt[4π/(2s−5)] M Λ^(5/2−s).                  (1)

Likewise Plancherel,
    ||P_≥Λ ω0||₂² ≤ M² Λ^(2−2s).                        (2)

The same bounds hold for any actual disjoint band within this tail (projection multiplier ≤1). The global normalization of an individual seed increment is ρ_tail=|P_≥Λω0|²/Z0, not normalized by its own vanishing mass. By log(1+x)≤x,
    sup log(1+ρ_tail/ε) ≤ log[1+c0²4π M²Λ^(5−2s)/((2s−5)εZ0)]→0,
    ∫ρ_tail log(1+ρ_tail/ε)
      ≤ (sup ρ_tail/ε)∫ρ_tail
      ≤ c0² [4π/(2s−5)] M⁴ Λ^(7−4s)/(ε Z0²).           (3)

For s>5/2 the exponent 7−4s<−3, so at geometric Λ_j the right side is summable. Consequently arbitrarily high initial nested/shell **increments** of one fixed H^s field cannot themselves sustain a fixed positive log-height seed threshold, and cannot preload unbounded entropy inventory through genuine arbitrarily small scales. No addition of derivative energies across overlapping spatial masks was used. Nor is (3) a decomposition of the nonlinear entropy of the total velocity into sum of modal entropies; it is a bound for the actual initial increments. The total physical vorticity is itself bounded by H^s, so in any nested spatial ball r the normalized mass ≤(4π/3)r³ ||ω0||∞²/Z0 and entropy ≤b_max times that mass. Counting overlapping nested masks as independent recurrent events would duplicate the same vorticity mass. Destructive interference among arbitrarily constructed overlapping packet representations does not identify their individual components with actual Fourier tails. These arguments avoid treating arbitrary representation pieces as physical seeds.

This is strictly an initial-data obstruction; it does not bound H^s(t) or all future tail norms.

## 5. Genuine nonlinear cost of later high-band regeneration, still open cumulative budget

On every actual classical prefix let P_shell be a fixed disjoint Fourier band Λ≤|k|≤bΛ, b>1. Exact Duhamel gives

    P_shell u(t)= e^(−νL(t−a)) P_shell u(a)
            +∫ₐᵗ e^(−νL(t−r))P_shell N(u(r))dr.

Call Δ_amp=[||P_shell u(t)||₂−e^(−νΛ²(t−a))||P_shell u(a)||₂]_+. This is a conservative lower excess over inherited linear amplitude. Triangle and Cauchy with heat weight give

    Δ_amp² ≤ [1−e^(−2νΛ²(t−a))]/(2νΛ²)
                  ∫ₐᵗ ||P_shell N(u(r))||₂² dr,
hence actual necessary regeneration price
    ∫ₐᵗ ||P_shell N(u(r))||₂² dr
       ≥ 2νΛ² Δ_amp²/[1−e^(−2νΛ²(t−a))].                (4)

For ν=0 the limiting coefficient is 1/(t−a). Bernstein on this shell, with explicit Fourier volume, implies
    ||P_shell ω(t)||∞ ≤ c0 [4π(b^5−1)/5]^(1/2) Λ^(5/2)||P_shell u(t)||₂.
Thus a true shell log-height threshold normalized by the actual global Z(t) implies a lower shell L² amplitude sqrt[ε Z(t)(e^ℓ−1)] divided by this Bernstein factor, which can be used in Δ_amp. No assumed amplitude of independently assigned shell forcing. A nonzero Δ_amp forces actual nonlinear modal regeneration under pressure projection. A sequence of disjoint time/band regions may be summed **only** with no overlap in the same modal-time ownership; overlapping intervals cannot duplicate the cost. There is no known universal finite upper bound for ∫||P_shell N||², summed through all high bands, using only original finite energy, and (4) supplies a necessary lower cost, not a proved contradiction. No extra viscosity is debited and no assumption of locality of cascade.

Consequently any CERBERUS construction claiming an infinite same-fluid adverse history must either generate its new small scales dynamically with full time compatibility or represent surviving old modes correctly. An infinite staircase made by supplying higher initial H^s norms in each separate finite witness is not a counterexample to the fixed-u0 cumulative inequality. Conversely the initial fixed-data constraints and (4) do not exclude later regeneration at arbitrary scales. The full signed source R_actual and actual uniform record-growth deficit remain unclosed.

**GLOBAL REGULARITY — OPEN.**