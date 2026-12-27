# GENESIS — finite-radius compact localization: explicit full pressure multiplier and signed margin errors

**DOKAZANO:** quantitative initial localization error inequalities including actual R³ nonlocal pressure, finite modes/zero beats, taper support, regenerated onset and matched regulator. **NOT CERTIFIED:** any particular finite L from the failed localization experiment unless its actual cutoff constants and signed margins are evaluated below or bounded by an independent rigorous calculation. No periodic-to-R³ sign asserted at a finite radius by asymptotics alone. Global regularity remains open; J_E/A,¾D3 untouched.

## 1. Data, exact compact support and taper costs

Let u_per be a fixed nonzero finite Fourier periodic real solenoidal reference with mean zero, a_per=curl L^-1 u_per its periodic vector potential, L=-Δ (not the localization radius). Fix spatial plateau [−ℓ,ℓ]^3 of volume V=(2ℓ)^3, containing an integer number of fundamental periods (otherwise add an actual averaging error). Let χ=χ_(ℓ,d) be a real compact smooth scalar cutoff, 0≤χ≤1, equal 1 on plateau, zero outside [−ℓ−d,ℓ+d]^3, d>0. Declare actual derivative sup bounds λ_j d^(-j) for each required order j≥1 (tensor Frobenius or declared multiindex norm). No generic cutoff may be assigned numerical λ_j without proof.

Define the true finite-energy R³ solenoidal field
    u_L=curl(χ a_per)=χ u_per+∇χ×a_per.
This includes the entire taper velocity correction and does not simply multiply velocity by cutoff. Let V_tap=8[(ℓ+d)^3−ℓ^3], τ=V_tap/V. For d≤ℓ, V_tap≤56ℓ²d, τ≤7d/ℓ. Use normalized actual norms ||f||_(p,V)=V^(-1/p)||f||_(L^p(R³)). For each derivative order j≥1,
    ||D^j χ||_(p,V) ≤ λ_j d^(-j) τ^(1/p).
For χ^r, r positive integer, first derivative bound ≤r times that of χ; higher derivatives via actual product rule.

Write A=∇u, matrix entries ∂_j u_i, and E_A=A_L−χ A_per. Direct curl product rule gives, with Euclidean norms and a conservative constant from the finite derivative array,
    ||E_A||_(p,V) ≤ C[(||u_per||∞+||∇a_per||∞)||∇χ||_(p,V)
                       +||a_per||∞||∇²χ||_(p,V)] =:e_(A,p).
For instance with gradient and Hessian Frobenius norms the outer product u⊗∇χ, the ∇χ×∂a terms and ∂∇χ×a each have pointwise Frobenius bounds by their displayed products, so C=1 suffices with those exact conventions. Let E_ω=ω_L−χ ω_per=curl contribution of E_A; ||E_ω||_(p,V)≤sqrt(2)e_(A,p); sym part E_S norm≤e_(A,p). On plateau all these taper errors vanish **exactly**. For 0≤χ≤1 and any bounded periodic f, ||χ^r f||_(p,V)≤(1+τ)^(1/p)||f||∞. No nonlocal tail of pressure assumed to vanish.

## 2. Explicit global L² modulation lemma, including low and zero frequencies

Use unitary R³ Fourier transform and normalized periodic Fourier coefficients f_q in f_per=Σ f_q exp(iq·x). Consider a degree-zero matrix/tensor multiplier m(k), k≠0, with actual operator norm ≤M and gradient norm ≤D/|k|. For a nonzero fixed periodic mode q, translate Fourier variable ξ=k−q. If |ξ|≤|q|/2, by the mean value bound away from zero,
    |m(q+ξ)−m(q)|≤2D |ξ|/|q|.
On |ξ|>|q|/2 use bound 2M and the Fourier tail estimate ||1_(|ξ|>|q|/2) Fhat||₂≤(2/|q|)||∇F||₂. Plancherel and triangle give for any scalar smooth envelope F
    ||m(D)(F e^(iq·x))−F m(q)e^(iq·x)||₂
       ≤(2D+4M)|q|^(-1)||∇F||₂.
Hence for finite f_per with **zero mean**,
    ||m(D)(F f_per)−F m(D_per)f_per||_(2,V)
       ≤ (2D+4M) S_(−1)(f_per)||∇F||_(2,V),
    S_(−1)(f_per)=Σ_(q≠0)|f_q|/|q|.                       (M)

Tensor inputs use induced operator norms. Every nonzero beat q of the full periodic product is retained in this sum; small nonzero q magnifies the constant. No positive minimum wave number is assumed for the actual R³ operator. The split in ξ explicitly handles the localized Fourier mass near k=0 and the discontinuous direction of m there. The estimate holds on the **whole R³ space in L²**; outside the cutoff F the left pressure is still included. A zero periodic mode f_0 cannot be passed through a degree-zero multiplier by declaring m(0)=0: m(D)(F f_0) may have size comparable to ||F||₂. Such a beat must either vanish by an exact mean identity or be explicitly handled, not dropped.

For an order-one homogeneous multiplier m1(k) with |m1(k)|≤M1|k| and ||∇m1(k)||≤D1 on k≠0, extend m1(0)=0. It is globally Lipschitz (split a segment crossing zero there), so the analogous estimate is ≤D1||∇F||₂ for **every** q including zero. In particular evaluate physical pressure acceleration −∇p via −∇L^-1∂i∂j(u_i u_j) acting on the Reynolds stress (order one), not via an uncontrolled singular inverse-gradient multiplier on a generic zero-beat source. Higher fixed integer orders can be treated by polynomial Lipschitz bounds with further envelope derivatives; keep all resulting terms.

For m_H(k)=−k⊗k/|k|² taking scalar Q to pressure Hessian, M=1 and D≤2 in matrix Frobenius/Euclidean derivative norm (differentiate n⊗n). For Gmult=∇curl L^-1 taking vector q to gradient matrix, symbol −(k×q)⊗k/|k|² likewise M≤1,D≤2. Thus (M) may use coefficient 8 for both. The Leray multiplier has equivalent direction bound. Smooth low/high output multiplier χ_0(k/K) times m keeps M≤1, derivative bound D+sup_η |η||∇χ_0(η)|, uniformly for positive K. If periodic and localized comparison cutoffs differ K1,K2, the symbol difference at a fixed q is additionally bounded by sup_η|η·∇χ_0(η)|·|log(K1/K2)| times M. Do not silently use periodic cutoff if actual one differs.

## 3. Full initial pressure and vorticity contraction with explicit inequalities

For A_L solenoidal gradient, Q_L=tr(A_L²)=L p_L, H_L=m_H(D)Q_L actual full R³ Hessian. Periodic Q_per=tr(A_per²) has exact zero mean: integrating by parts, ∫∂_j u_i ∂_i u_j=0. Thus no zero-beat omission. Comparing χ² Q_per,
    ||Q_L−χ² Q_per||_(2,V)
       ≤2||A_per||∞ e_(A,2)+e_(A,4)²=:e_(Q,2).
By global multiplier L² bound and (M),
    ||H_L−χ² H_per||_(2,V)
       ≤e_(Q,2)+8 S_(−1)(Q_per)||∇χ²||_(2,V)=:e_(H,2).

This is a finite actual full-pressure error taking all frequencies and R³ pressure tail, unlike identification with a pressure computed on the periodic plateau.

Let W_L=ω_L⊗ω_L, W_per=ω_per⊗ω_per, e_(ω,p)=sqrt(2)e_(A,p). Exact product bound
    e_(W,2)=2||ω_per||∞ e_(ω,2)+e_(ω,4)²
bounds ||W_L−χ²W_per||_(2,V).
Put a_W=(1+τ)^(1/2)||W_per||∞, a_H=(1+τ)^(1/2)||H_per||∞. Then true signed contraction difference satisfies
    |−V^-1∫ W_L:H_L + ⟨W_per:H_per⟩_per|
       ≤ e_(W,2)(a_H+e_(H,2))+a_W e_(H,2)
                    +τ||W_per:H_per||∞.                  (C)
The plateau periodic average is exact by integer periods; χ⁴ taper error is bounded by the last term. The same derivation works for any signed tensor contraction, not assuming its sign. For the actual enstrophy normalization z_L=Z_L/V, z_per=⟨|ω_per|²⟩,
    |z_L−z_per|≤2(1+τ)^(1/2)||ω_per||∞e_(ω,2)
                    +e_(ω,2)²+τ||ω_per||∞².
Likewise U_L/V and A_L moments with their actual envelope derivative errors. A positive signed periodic numerator m_per transfers only if the RHS of (C) is rigorously < m_per (or desired margin). A ratio requires positive actual denominator bound z_per−e_Z>0. For example lower C_L/Z_L≥(m_per−error)/(z_per+e_Z)>0. Evaluate actual constants; do not claim a particular finite radius otherwise.

## 4. Actual regenerated-self onset Hessian, all generated beat modes

Use the real passive history ω_o(0)=ω0, ω_r(0)=0. Actual first regenerated gradient is G_L=∇curl L^-1 q_L, q_L=S_Lω_L, not an independently assigned regenerated field. Periodic q_per=S_perω_per=(ω_per·∇)u_per has zero mean by div ω_per=0. Consequently
    ||q_L−χ² q_per||_(p,V)
       ≤(sqrt(2)||S_per||∞+||ω_per||∞) e_(A,p)+sqrt(2)e_(A,2p)²=:e_(q,p).
From (M), with G_per=Gmult(D_per)q_per,
    ||G_L−χ² G_per||_(2,V)
       ≤ e_(q,2)+8 S_(−1)(q_per)||∇χ²||_(2,V)=:e_(G,2).

To compare the quadratic pressure source in L², need L⁴ error in G. Do NOT infer L∞ boundedness of Riesz/Leray. Use a valid L⁶ CZ bound C_G6 for this fixed degree-zero multiplier:
    ||G_L−χ²G_per||_(6,V)
       ≤ C_G6[(1+τ)^(1/6)||q_per||∞+e_(q,6)]
                   +(1+τ)^(1/6)||G_per||∞=:a_(G,6).
Interpolation with normalized norms gives e_(G,4)=e_(G,2)^(1/4) a_(G,6)^(3/4) as an upper bound. This uses actual finite C_G6 (must be quantitatively bounded to certify a particular numerical radius), not an unsupported L∞ estimate.

For R³ first regenerated pressure coefficient H1_L=m_H(D)tr(G_L²), compare periodic H1per. Q1per=tr(Gper²) mean zero because Gper is gradient of solenoidal v1per. Then
    ||H1_L−χ⁴ H1per||_(2,V)
      ≤2||Gper||∞ e_(G,2)+e_(G,4)²
                    +8 S_(−1)(Q1per)||∇χ⁴||_(2,V)=:e_(H1,2).
Apply (C) with H1 replacing H and χ⁴ in place of χ², using same taper/product constants (χ⁶ on product). Actual rr Hessian onset H_rr,tt(0)=2H1_L, H_rr(0)=H_rr,t(0)=0; the cross H_or,t=2m_H tr(A_L G_L) admits analogous explicit product errors. These verify true inherited/regenerated initial jets including pressure, without treating periodic vorticity as actual ℝ³ pressure.

Actual Euler p′(0)=P′/Z when P(0)=0, with P′=||q||²−∫ωH_pω. Use e_(q,2), e_(H,2) and (C) for BOTH signed terms before subtracting. A small periodic P′ margin near cancellation root requires actual localization error smaller than that small margin; mere sign of periodic P′ or increasing ℓ does not certify the finite radius. Same for strict regeneration margins. Higher material time jets require their own derivative estimates or validated local evolution; initial bound alone is not uniform time transfer.

## 5. Matched regulator and finite entropy pressure error

The actual frozen numerical family uses ε_L=1/[16 V], NOT the same numerical ε on different volume normalizers. This is correct for comparing periodic normalized ε_per=1/16, with normalized R³ measure dμ=dx/V. Put tildeρ_L=Vρ_L=|ω_L|²/z_L and tildeε=V ε_L=ε_per. Then exactly
    b_L=log(1+tildeρ_L/tildeε),
    B_L=∫tildeρ_L b_L dμ,
    C0_L=∫(tildeρ_L−tildeε b_L)dμ,    Be_L=B_L−C0_L.
On plateau the only change in tildeρ relative to periodic ρ_per is actual enstrophy ratio z_L/z_per, not volume dilution. These equations retain correct physical normalized diagnostic; do not modify frozen ε retrospectively.

For explicit finite denominator errors first certify e_Z<z_per, and set z_min=z_per−e_Z. By splitting magnitude/tensor differences above,
    ||tildeρ_L−χ²ρ_per||_(p,V)
      ≤ [2||ω_per||∞ e_(ω,p)+e_(ω,2p)²]/z_min
          + (1+τ)^(1/p)||ω_per||∞² e_Z/(z_min z_per).
Also tildeρ_L≤M_ρ:=||ω_L||∞²/z_min, with actual compact vorticity sup bounded from E_A pointwise. Enlarge M_ρ to cover ρ_per. At fixed tildeε, f(r)=r log(1+r/tildeε) is Lipschitz on [0,M_ρ] with L_f=log(1+M_ρ/tildeε)+1, and g(r)=r−tildeε log(1+r/tildeε) with L_g≤1. Therefore actual entropy errors
    |B_L−B_per|≤L_f ||tildeρ_L−χ²ρ_per||_(1,V)+τ sup_[0,Mρ]f,
    |C0_L−C0_per|≤||tildeρ_L−χ²ρ_per||_(1,V)+τ sup_[0,Mρ]g,
and e_Be≤e_B+e_C0. This explicitly handles nonlinear taper weights. Certify Be_min=Be_per−e_Be>0 before dividing.

For actual matched receiver tensor under normalized measure
    Wmat_L=(b_L−C0_L)(ω_L⊗ω_L)/(z_L Be_L),
    Wmat_per=(b_per−C0_per)(ω_per⊗ω_per)/(z_per Be_per),
we can use a simple robust finite bound on plateau plus taper. On plateau ω_L=ω_per, so |b_L−b_per|≤|tildeρ_L−ρ_per|/tildeε; scalar normalizer difference
    |1/(z_L Be_L)−1/(z_per Be_per)|
      ≤ e_Z/(z_min z_per Be_min)+e_Be/(z_per Be_min Be_per).
Combining gives explicit uniform plateau |Wmat_L−Wmat_per| bound
    ||ω_per||∞² [(|tildeρ_L−ρ_per|_plateau,∞/tildeε +e_C0)/(z_min Be_min)
       +(log(1+Mρ/tildeε)+1) |1/(z_L Be_L)−1/(z_per Be_per)|].
On taper Wmat_L bounded by (log(1+Mρ/tildeε)+1)||ω_L||∞²/(z_min Be_min); on reference use corresponding Wmat_per sup. Thus ||Wmat_L−χ²Wmat_per||_(2,V) ≤ displayed plateau bound +sqrt(τ)(sup Wmat_L+sup Wmat_per). Apply (C) with this e_W and actual H or H1, taper contribution same, to certify *actual signed matched pressure*. No pointwise pressure tail assumption. If any denominator or signed margin fails, status UNKNOWN/did not certify; asymptotic transfer alone not substitute.

### Distinct order of limits for fixed physical regulator

If instead ε_phys>0 is held numerically fixed at increasing volumes V, effective tildeε=Vε_phys→∞, and the same periodic matched weight does NOT persist. For bounded tildeρ and its second moment M2=∫tildeρ²dμ>0 on these plateau families, Taylor expansion in 1/tildeε gives B=M2/tildeε+O(tildeε^-2), C0=M2/(2tildeε)+O(tildeε^-2), Be=M2/(2tildeε)+O(tildeε^-2). The scalar normalized receiver factor tends to 2tildeρ²/M2−tildeρ (multiply actual vorticity direction tensor), not original periodic entropy weight. This is a separate regulator limit, not the actual frozen ε_L experiment.

The earlier CORE existence construction takes finite localization first, then exact NS spatial dilation u_b(x,t)=b u(bx,b²t) at fixed ν and chooses base ε=ε_phys/b³ for evaluating the eventually fixed physical regulator. These orders cannot be silently interchanged. Under this dilation U_b=b^-1U,Z_b=bZ,ρ_b=b³ρ,c_b=b²c, Hessian b⁴, actual passive split scales identically. Signs of suitably covariant raw pressure can transfer with this actual scaling, but each finite radius/ε/b choice requires margin evaluation.

## 6. High-output and high-density labels, causal finite radius threshold

Even when a raw pressure sign transfers, membership in high-output or high-density target sectors is separate. At fixed physical spatial high-density gate ρ>a Z, localization alone gives normalized plateau ρ~1/V,Z~V, ratio ~1/V², so arbitrarily large ℓ with no new scale can actually move every plateau point into the low-density sector. Under exact dilation b, that ratio multiplies by b². For output cutoff K=C_K c^(2/5), c approaches periodic ratio under volume-matched localization, but for sharper jerk cutoff K^5=C_K' Z²/M, at t0 M=Z and K grows like V^(1/5). Thus fixed periodic modes may become low output, and a high-output sign cannot be inferred. Under spatial dilation and actual cutoff convention use the true K_b/b and actual smooth multiplier; compare via Section2 or explicitly recompute. Sharp receiving masks additionally require a strict margin or actual measure of density within uncertainty of threshold; derivative of a moving mask storage must retain boundary terms.

One may solve the **explicit inequalities** above for a sufficient radius once actual periodic coefficients, low beat frequencies, cutoff derivative bounds, CZ norm upper bound and target margins are certified. For a fixed finite set of modes and d≤ℓ, e_(A,2)=O((ℓd)^-1/2+d^-2 sqrt(d/ℓ)), and τ=O(d/ℓ). With d→∞, d/ℓ→0 these errors tend to zero; e_(G,4) etc also tend to zero with finite CZ constants. This proves existential large radius for fixed raw nonzero periodic margins and matched regulator under the stated order, but **no numeric radius** without actual evaluated constants. For narrow near-zero P′ margins, pressure nonlinear G²/interpolation and density receiver errors can dominate. A failed finite radius numerical localization is preserved as a failed witness, not universal refutation of existential transfer or evidence for singularity/regularity. Distinguish initial sign transfer, actual smooth short-time existence and a full finite-history interval sign certificate; none is replaced by a single periodic snapshot.

**GLOBAL REGULARITY — OPEN**, no extra dissipation.