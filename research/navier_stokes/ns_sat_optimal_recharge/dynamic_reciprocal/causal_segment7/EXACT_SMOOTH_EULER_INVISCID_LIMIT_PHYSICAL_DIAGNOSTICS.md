# GENESIS — quantitative smooth-Euler inviscid limit and physically comparable DRNAS observables

27 Dec 2026. **DOKAZANO, under an actual smooth finite-horizon Euler solution:** same-initial-data NS→Euler convergence with explicit ν dependence, pressure and physical/rescaled diagnostic correspondence. **OTVORENO** Euler continuation beyond that finite interval, arbitrary ν-uniform long-time control and NS global regularity. Neither J_E/A nor ¾D3 is spent.

Notation fixed here: R³, real solenoidal initial u0, unforced equations, same u0 for every viscosity ν>0 and Euler ν=0. Torus without boundaries admits the same calculation with corresponding embedding constant; exclude constant velocity (Z=0), or use nonzero mean-zero data. No boundary layer in these domains. This is a true comparison of solutions, never a comparison between separately retuned initial data or shifted maxima.

## 1. Exact difference equation and L² physical error

Assume a genuine classical Euler solution v on [0,T], sufficient Sobolev regularity as below, not merely a formal Euler extrapolation. Let u_ν be the corresponding initially local classical NS solution. Set w=u_ν−v, q=p_ν−p_E. Until its actual smooth endpoint,

    w_t + u_ν·∇w + w·∇v + ∇q = νΔw+νΔv,
    div w=0, w(0)=0.

Pair with w; solenoidality cancels transport and pressure exactly:

    (1/2)(||w||₂²)' +ν||∇w||₂²
        =−∫w·(∇v)w +ν⟨w,Δv⟩
        ≤||∇v||_(L∞,op)||w||₂² +ν||Δv||₂||w||₂.

By the norm differential inequality (or regularizing the norm at zero),

    ||w(t)||₂ ≤ν∫₀ᵗ exp(∫ₐᵗ ||∇v(s)||∞ ds)||Δv(a)||₂ da.   (1)

The deformation symmetric part S(v) can replace ∇v in the coefficient because w is real; a smaller actual signed compression bound is also possible. Estimate (1) is for every actual common smooth prefix, not itself a proof of existence of u_ν through T.

## 2. Strong H^s comparison and an actual viscosity-smallness gate

Let integer s≥4 and assume v∈C([0,T],H^{s+2}), with u0 in that space. Use the derivative norm ||f||_s²=Σ_|α|≤s ||∂^α f||₂² (Euclidean component/tensor norms). Define M_j(t)=||v(t)||_j and W=||w||_s. For R³ a convenient explicit H²→L∞ constant in this derivative norm is C∞=1/(2√π): Fourier inversion and Cauchy give (2π)^(-3/2)(∫(1+|k|²)^(-2)dk)^(1/2) for the Bessel potential norm; integral π² and that norm ≤√2 times derivative norm. On the flat torus use any valid corresponding Fourier series constant instead.

Differentiate the error equation through each |α|≤s and pair ∂^α w. The leading u_ν·∇∂^α w cancels. Remaining transport is exactly the Leibniz commutator
    Σ_(0<β≤α) binom(α,β)(∂^β u_ν)·∇∂^(α−β)w.
For |β|≤s−2 bound the first factor in L∞ using two extra derivatives; for |β|≥s−1 bound the second factor in L∞ (its derivative order≤2). The same split estimates ∂^α(w·∇v), including β=0. Each gradient contributes at most √3 in estimates of tensor derivative norms, each sum of binomial coefficients≤2^s, and Σ_α ||∂^αw||₂≤√N_s W where N_s=binom(s+3,3). Thus a conservative explicit common constant is C_s=12 C∞ 2^s√N_s. With ||u_ν||_s≤M_s+W, pressure still orthogonal after each derivative, and ||Δv||_s≤3M_(s+2),

    (1/2)(W²)' +ν||∇w||_s²
      ≤ C_s(M_(s+1)+W)W² +3ν M_(s+2)W,
    W′ ≤ C_s(M_(s+1)+W)W +3ν M_(s+2).                      (2)

The norm inequality holds a.e. including its zero set by the AC norm chain rule, or upper Dini comparison. The constant may be replaced by sharper proved commutator constants.

Fix any bootstrap radius R>0 of the same units as W (e.g. R=1 in fixed nondimensional units). Define the computable finite Euler-dependent coefficient

    B_T=3∫₀ᵀ M_(s+2)(a)
         exp[C_s∫ₐᵀ (M_(s+1)(r)+R)dr] da.

If ν B_T<R/2 then, on the bootstrap region W≤R, scalar Gronwall comparison in (2) gives W(t)≤νB_T<R/2. Hence no first exit from W≤R. The standard local strong NS existence/continuation theorem in H^s, s>5/2, gives continuation through T: its H^s norm is bounded by sup M_s+R, and cannot have a finite maximal strong time before T. The argument can extend past T if Euler is only specified on [0,T] by the same uniform H^s bound at T, but makes no comparison beyond T. Consequently

    sup_(0≤t≤T)||u_ν(t)−v(t)||_s ≤ν B_T.                     (3)

No ν-independent Euler bound for arbitrary T has been established. If the Euler interval is not certified, (3) is a conditional theorem. The constants depend on the actual Euler history and may become arbitrarily large as T approaches a hypothetical Euler singularity. For u0=0 both solutions vanish identically; exclude the zero state in ratios.

Pressure: choose the L² Fourier representative p=Σ_i,j R_iR_j(u_i u_j) (on torus zero mean). Each R_iR_j is an H^s derivative norm contraction; same product/Leibniz split yields

    ||p_ν−p_E||_s ≤ C_(p,s)(||u_ν||_s+||v||_s)W,
    C_(p,s)=12 C∞ 2^s√N_s

as a conservative common bound (component sums absorbed by tensor norms or by the factor 12). Hence pressure and Hessian differences are O(ν) in H^s and H^(s−2), respectively, uniformly through this interval. In particular s≥4 yields pointwise pressure Hessian convergence by H² embedding. No L∞ boundedness of the Leray projector invoked.

## 3. Actual physical diagnostics converge; no division by a vanishing source

Use raw U=||u||₂², Z=||ω||₂²=||∇u||₂², A=||∇ω||₂²=||−Δu||₂², B3=||∇Δu||₂², P=⟨N(u),−Δu⟩=∫ω·Sω, GA=⟨N(u),Δ²u⟩, Y=P−νA. All these functionals on [0,T] converge uniformly to the corresponding Euler expressions with error O(ν) by (3), quadratic norm differences, product continuity and Leray H^j contraction. GA can be obtained directly at s≥4 or by integration by parts. The exact physical equations are

    U_ν′=−2νZ_ν,    Z_ν′=2Y_ν=2(P_ν−νA_ν),
    U_E′=0,        Z_E′=2P_E.

In fact first-order kinetic energy loss is explicitly identifiable:

    (U0−U_ν(t))/ν = 2∫₀ᵗ Z_ν → 2∫₀ᵗ Z_E, uniformly on [0,T].

All physical viscous terms with explicit ν and uniformly bounded spatial derivatives vanish on this interval. Ratios c=Z/U, m=A/Z, K_inst=UA/Z², Q=A/Z^(5/3), H_norm=Y/(2Z²), J_+′=Y_+²/Z³ are O(ν)-close if U,Z have strictly positive Euler lower bounds. For nonzero R³ Euler data U_E constant>0 and Z_E(t)>0 (a nonzero L² field cannot have zero gradient); by continuity on compact [0,T] the latter has positive minimum. On torus exclude constant velocity; uniqueness/reversibility of classical Euler forbids becoming constant from nonconstant data. K_rec=UA/M² with M running max of actual Z also converges, since the running-max map is 1-Lipschitz in sup norm. Actual record masks/sign events need not converge at flat or degenerate contacts. α=Z Y′/(2Y²) is comparable only with sufficient time derivatives and on a sector where |Y_E| is bounded away from zero; positive-part and recorded secants must not be used as if ratio were smooth at Y=0.

For time jets use full equations: (u_ν)_t=N(u_ν)−νLu_ν, v_t=N(v). Strong spatial norm convergence with sufficiently high s gives time derivative convergence in the required lower Sobolev norms; successive differentiation requires more regularity as the derivative order increases. Do not infer the sign of a higher jet from a low-order bound alone.

## 4. Correct ν-normalized DRNAS response observables

Use the current entropy/covariance normalization (EXACT_ALPHA_VARIANCE_PRODUCT_RECORD_NORMALIZATION.md, INDEPENDENT_DIMENSIONLESS_MU_B_ALPHA_BRIDGE_AUDIT.md and GENESIS_ENTROPY_NORMALIZED_MATCHED_PRESSURE_ALPHA_LEDGER.md). Fix ε>0 identically across all viscosities on the comparison interval, and define

    ρ=|ω|²/Z, b=log(1+ρ/ε), B=∫ρb,
    j=ω·Sω/Z, p_e=P/Z, k=Y/Z=p_e−νm,
    C_p=∫b(j−p_eρ),
    D_b=∫b|∇ω|²/Z, I_F=∫|∇ρ|²/(ρ+ε),
    K=C_p+ν(mB+D_b+I_F/2).

This K is physical regulated density covariance plus viscosity corrections, not the spectral shape K_inst or K_rec. The exact K law here agrees with C+ν I_F/2+2νD_b, where C=∫b(j−νd−kρ), d=|∇ω|²/Z. Set

    F=∫b[−ω·H_pω/Z],
    P0=∫[−ω·H_pω/Z], P_W=F−B P0,
    X=K/(ν c B),
    χ=UY/(ν Z²)=k/(νc),
    z=(P0+P_W/B)/(2ν²c²)=F/(2ν²c²B).

These dimensionless response variables use ν in their denominators. They are **not defined at ν=0** by pretending to substitute Euler viscosity directly.

On the regular interval, ω_E bounded in L∞∩L² and ∇ω_E in L², ρ_E in L¹∩L∞ with ∫ρ_E=1. By regulated Lipschitz composition and (3), ν-dependent ρ→ρ_E in L¹∩L∞ and ∇ρ→∇ρ_E in L², all uniformly O(ν). Fixed ε bounds the denominators; B_E positive at each t because ρ integrates to one and integrand positive on ρ>0, and continuous in t, hence has a positive minimum on [0,T]. No global B floor assumed. C_p, D_b, I_F, F and P0 converge uniformly by the same product estimates and pressure Hessian control. In particular K→C_(p,E). Therefore the actual finite raw-rescaled observables satisfy

    νχ → U_E P_E/Z_E² = P_E/(c_E Z_E),
    νX → C_(p,E)/(c_E B_E),
    ν² z → F_E/(2 c_E² B_E),

each with error O(ν) in uniform norm. If any corresponding limit is nonzero at a given t, raw normalized variable diverges as ν⁻¹ or ν⁻² with the corresponding sign. This is a normalization effect, not divergence of the underlying smooth physical trajectory. If limit is zero, no general next-order coefficient or sign is inferred. The entropy-matched z_e analog ν² z_e=(F−C0 P0)/(2c²B_e) converges under the same fixed ε and positive Euler B_e, with B_e≥B/2.

Critical distinction: the energy clock σ=log(U0/U_ν) has derivative 2ν c_ν, and

    σ_ν(t)/ν →2∫₀ᵗ c_E,  uniformly,  while σ_ν→0.

Under this collapsing clock the exact differential products along one actual solution are

    χ dσ=2(Y/Z) dt=d(log Z),
    X dσ=2(K/B) dt,
    ν z dσ=F/(cB) dt.

Thus these products have controlled finite limits over the known smooth interval. Raw z dσ may still grow like ν⁻¹ and sign-specific cancellations must be kept in the original joint ledger. In particular the old ξ=(χ−b_thr)_+/χ restricted to χ>b_thr≥1, original I_b and ν-normalized augmented storages cannot be declared comparable by setting ν=0: their activation changes and clock degenerates. The exact finite-nu balance is not a new Euler bound.

## 5. Physical interpretation and nonclaims

Euler is the unforced ideal zero-viscosity continuum model. It retains pressure, deformation, vortex stretching and nonlinear transfer, but has no molecular viscosity term. It is not by definition the physical theory of helium superfluidity (quantized circulation, quantum vortices and two-fluid/quantum effects require different physics). No implication from this limit to a helium experiment is asserted.

This finite-horizon comparison isolates the actual shear/pressure geometry from singular ν-normalizations when changing viscosity with the **same initial field**. It cannot certify smooth Euler time beyond the assumed regular interval, nor show uniform NS regularity as ν→0 near hypothetical singularity. Successful finite smooth comparisons do not close the existing product-record/Osgood remainder for arbitrary initial data or time.

**GLOBAL REGULARITY — OPEN.**