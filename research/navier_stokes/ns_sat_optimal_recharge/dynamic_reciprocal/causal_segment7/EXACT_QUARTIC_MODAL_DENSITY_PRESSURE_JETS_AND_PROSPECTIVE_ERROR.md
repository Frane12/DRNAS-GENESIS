# GENESIS — exact fourth-degree full-modal density/pressure jets and prospective error

**DOKAZANO:** coefficient recursions for all raw and smooth normalized observables, including actual inherited/passive history, entropy integrals and material pressure jerk; rigorous finite local Taylor remainder conditions. **Not a numerical forecast result.** Additive to independent_prospective_Taylor_safe_horizon_protocol.md (336ab19465d02d9d69cb9a59ed1a997cf6cf9a7e) and EXACT_PASSIVE_HISTORY_REGENERATED_REYNOLDS_JERK_AND_MODAL_PROTOCOL.md. No new run duplicated; NEMESIS owns frozen actual C12 predictions and subsequent unseen outcomes. Global regularity remains open; J_E/A,¾D3 untouched.

## 1. Coefficient convention and full dynamic field

At one actual earlier anchor t_a, let h=t−t_a. Denote coefficient f_n=∂_t^n f(t_a)/n!, so (f_t)_n=(n+1)f_(n+1). The four forecasts of degrees 1,2,3,4 must be nested truncations of the **same frozen** coefficient table; never refit lower degree using later outputs. To obtain degree 4 for a derivative observable like pressure jerk, α, oscillator rate or activation return, field jets typically must extend at least through degree 5; its fifth remainder derivative needs one more order. Inspect the actual formula for any additional derivatives, not a universal four-field-jet assumption.

For a normalized periodic Fourier state, exact full PDE recursions are
    u_(n+1)(k)=[−ν|k|²u_n(k)−iΠ_k Σ_(j=0)^n Σ_(p+q=k)(u_j(p)·q)u_(n−j)(q)]/(n+1),
    o_(n+1)(k)=[−ν|k|²o_n(k)−iΣ_(j=0)^n Σ_(p+q=k)(u_j(p)·q)o_(n−j)(q)]/(n+1).
Here o=ω_o is the actual passively advected/diffused vector from original ω0, with actual u in both equations; at a late anchor use its **actual saved** o_0, not curl u_0^a. Actual vorticity w_n(k)=i k×u_n(k), r_n=w_n−o_n. Thus regenerated stretching is not independently assigned. For e=o,r reconstruct
    (u_e)_n(k)=i k×e_n(k)/|k|², k≠0; A_(e,n),ij=i k_j (u_e)_n,i.
Separate vorticities need not be solenoidal; reconstructed velocities are. Pressure source coefficients by complete convolution:
    (Q_ee)_n=Σ_(j=0)^n tr(A_(e,j) A_(e,n−j)),
    (Q_or)_n=2Σ_(j=0)^n tr(A_(o,j) A_(r,n−j)),
    (H_e)_n(k)=−(k⊗k)/|k|² (Q_e)_n(k), k≠0.
Q source zero mean exact for each, verified via double divergence; choose mean-zero pressure gauge. Sum oo/or/rr equals true full H_p each order. On R³ replacing sums with unitary convolutions gives same algebra, but finite lattice initial state is not a finite-energy R³ proof.

Every product above includes **all** generated support; do not constrain it to the initial or saved velocity cut-off. Store all mode counts and SHA/hashes of full rational or interval coefficient arrays. For an actual truncated Galerkin history its own derivative uses the same declared Galerkin projection at each stage. Such a model derivative is distinct from the full instantaneous PDE derivative of the saved finite state and from an exact true continuum trajectory derivative (the latter needs propagated field/state-error validation). It is acceptable to forecast the model, with the correct label, and independently compare full-instantaneous jets and spatial controls.

Material pressure jerk coefficients follow exactly
    (D_t H)_n=(n+1)H_(n+1)+Σ_(j=0)^n u_j·∇H_(n−j),
    j_pressure,n=−(n+1)∇p_(n+1)−Σ_(j=0)^n H_j u_(n−j).
Material derivatives at particles require actual trajectories too: with X(h)=Σ X_n h^n and X_0 actual anchor position,
    X_(n+1)=[u(t_a+h,X(h))]_n/(n+1),
computed by full spatial Taylor/chain rule, including all orientation changes in any pair observable. No presumed axial sign.

If using moving smooth output P_K, coefficient of H_L=P_K H_p uses the actual derivatives of the multiplier along K. For positive K and multiplier χ(k/K), all coefficient orders follow ordinary composition. In particular P_K′=−(K′/K)((k/K)·∇χ(k/K)). Low/high motion terms are opposite. For K^5=C_K Z²/M, M running max, its locally AC derivative is valid a.e.; higher Taylor derivatives require a certified branch (e.g. true continuous growing Z record with M=Z over the whole local interval or off-record with fixed M). No arbitrary second through fourth derivative assigned to a running-max crossing. When that cannot be certified, forecast total H_p or piecewise branch observables; full sum independent of moving cutoff. Sharp spatial receiving-mask derivatives have additional boundary terms, so do not Taylor-expand discontinuous selectors as if smooth.

## 2. Exact coefficient ring for normalized density, covariance and pressure integrals

The nonlinear functions below are pointwise actual functions of x, not finite Fourier polynomials after taking division/log. Use truncated coefficient ring with Cauchy products:
    (fg)_n=Σ_(j=0)^n f_j g_(n−j).
Apply it to spatially differentiated vector/tensor fields, dot products and spatial integrals with inner product normalization fixed. For nonzero scalar or pointwise denominator d_0, recursively
    (1/d)_0=1/d_0,
    (1/d)_n=−d_0^(-1)Σ_(j=1)^n d_j (1/d)_(n−j).
Equivalently quotient q=g/d uses q_0=g_0/d_0, q_n=(g_n−Σ_(j=1)^n d_j q_(n−j))/d_0. For a positive scalar/pointwise f and fixed real power a, coefficients of f^a follow (f^a)'=a f^a f'/f with same recurrence; do not use powers across zeros.

Write actual U=||u||², Z=||ω||², A=||∇ω||², P=∫ω·Sω, Y_ens=P−νA, c=Z/U, m=A/Z, p_e=P/Z, k=Y_ens/Z. Use coefficient products:
    U_n=Σ∫u_j·u_(n−j), Z_n=Σ∫ω_j·ω_(n−j),
    A_n=Σ∫∇ω_j:∇ω_(n−j),
    P_n=Σ_(a+b+d=n)∫ω_a·S_b ω_d,
    (Y_ens)_n=P_n−ν A_n.
Check exact signed recurrences (n+1)U_(n+1)=−2ν Z_n, (n+1)Z_(n+1)=2(Y_ens)_n, and A′=2G_A−2νB3. These catch factor-of-two/time-coefficient errors.

Density coefficients:
    ρ=|ω|²/Z, r=ρ+ε, b=log(r/ε), ε fixed>0.
Compute ρ via quotient above, r_0=ρ_0+ε≥ε, r_n=ρ_n for n>0. For n≥1,
    b_n=(1/n)Σ_(j=1)^n j r_j (1/r)_(n−j),
by differentiating b_t=r_t/r. b_0=log(r_0/ε). This is an exact recurrence, **not** polynomial interpolation of sampled entropy. The pointwise spatially varying r_0 is retained. Then
    B_n=∫Σ_(j=0)^n ρ_j b_(n−j),
    (C0density)_n=∫(ρ_n−ε b_n),
    (B_e)_n=B_n−(C0density)_n.
Here C0density is the whole density correction function, distinct from time coefficient index0. For normalized d=|∇ω|²/Z, j=ω·Sω/Z, g=j−kρ−νd, use all products. Regulated physical covariance:
    C_p=∫b(j−p_eρ),
    D_b=∫b d, I_F=∫r^(-1)|∇ρ|²,
    K=C_p+ν(mB+D_b+I_F/2).
All these coefficients follow the displayed ring, including gradients of pointwise ρ and r. Exact entropy identity check on all coefficients:
    B_e′=2K−4ν(D_b+I_F/2).
No future norm or independent covariance input assumed.

For each actual pressure Hessian piece H_j let
    P0_j=−∫ω·H_jω/Z,
    F_j=−∫b ω·H_jω/Z,
    z_raw,j=[F_j−C0density P0_j]/B_e,
    z_j=z_raw,j/(2ν²c²),
    p_hat_j=P0_j/(2ν²c²).
Use the same true denominator c and entropy field for all pieces. Sum components before positive clipping. Define Y=K/(νc B_e), χ=k/(νc), D_e=(D_b+I_F/2)/(c B_e), a_z=2+3χ+Y−2D_e. Then actual normalized jerk coefficient from full matched law
    J_j=(z_j)_t/(2νc)+a_z z_j.
This is an exact derived definition independently checkable against full material pressure formula (P),(J), not a new independent pressure input. Use one extra order of z_j to get fourth order of J_j. If ν=0 compare raw K, raw z_e, raw physical oscillator only; all ν-divided variables undefined there as in prior inviscid audit.

For full original-I ledger and jerk-free alternative, compute smooth algebra P0_alg+κP1_alg, raw pressure (1+κY)z−κY p_hat, Q_sp, Q_Ksp and actual weight derivatives from these same jets. The exact signed temporal IBP and shared low/high returns from 7a16b407 remain valid under their hypotheses. If z=0, χ threshold, ξ=0, running max or other active mask contact occurs, positive part/selector is only locally AC or piecewise smooth, not globally C⁵. Forecast the **raw** smooth margins and evaluate branch-specific algebra only on certified fixed branch. Do not assign arbitrary Taylor derivatives through clipping. Even when every bare modal polynomial is rational, b, pointwise inverse, and their spatial integrals are generally not rational. A rigorous coefficient enclosure requires validated quadrature/subdivision with actual trigonometric and log/inverse interval bounds, not FFT aliasing or floating cancellation promoted to exact integrals.

## 3. Quantitative finite local derivative and denominator reserve

This is a way to make the generic independent 336ab194 local Taylor method reproducible, not an asserted numerical C12 remainder. Fix actual certified anchor Sobolev reserves, choose integer target s≥4 for ordinary density/pressure Hessian diagnostics, with sufficient additional derivatives for the requested observable. Suppose ∥u(t_a)∥_(H^m)≤W_a, ∥ω_o(t_a)∥_(H^(m−1))≤O_a are actual known bounds. Take m sufficiently large that m−1−2(d+1+ℓ)≥s, where d=4 and ℓ counts extra physical time derivatives in the observable (ℓ=1 for J_j, α, r′). If needed use m even larger for material trajectory/spatial derivative requirements. Actual known anchor error must be included in these bounds; the norm of the saved numerical center alone is insufficient.

The old actual local commutator bound W_m′≤C_m W_m² gives t−t_a≤h_m=1/(2C_m W_a) with ∥u∥_(H^m)≤2W_a and actual existence through this local endpoint. The passive transport-diffusion energy on that actual u gives ∥ω_o∥_(H^(m−1))≤O_a exp(C_m 2W_a h_m), using same product split and no additional physical source. These constants depend on the actual anchor, not future assumed norms.

For full time derivatives (not Taylor coefficients), let B_n bound sup∥∂_t^n u∥_(H^(m−2n)), O_n bound sup∥∂_t^nω_o∥_(H^(m−1−2n)). Set B_0=2W_a and O_0 as previous. With positive conservative Sobolev product constants C_* (e.g. maximum of the verified integer derivative-norm commutator/product constants used in prior bca9002, enlarged for pointwise product without transport cancellation), one obtains
    B_(n+1) ≤ 3ν B_n+C_* Σ_(j=0)^n binom(n,j) B_j B_(n−j),
    O_(n+1) ≤ 3ν O_n+C_* Σ_(j=0)^n binom(n,j) B_j O_(n−j).
Indeed each Δ consumes two spatial derivatives and each bilinear advective term at most one; lower target H^{m−2(n+1)} and H^{m−1−2(n+1)} still algebra (s≥4). Use the exact norm convention when computing constants; factor 3 for Δ triangle in derivative norm; no loss silently ignored. Pressure Hessian jets have bounded degree-zero multipliers on gradients A_o,A_r products, so no L∞ Leray/CZ assumption. Reconstructed component gradient bounds follow degree-zero multipliers on o,r, even if separate velocities in homogeneous inverse are low-frequency sensitive. These recurrences bound all needed actual time derivatives through order d+1+ℓ on the certified local interval.

Actual ratio floor at anchor is required. First choose h≤h_m small enough that U≥U_a/2 and Z≥Z_a/2 using actual derivative bounds from fields (or exact U′,Z′). Fixed ε gives pointwise r≥ε for all times. With this Z floor, all raw density and entropy time derivatives on the interval are bounded by the previous norm estimates and chain/product recurrences: on R³, each temporal ρ derivative is L¹∩L∞ (products of two L² factors or bounded factors), b≤ρ/ε and derivatives of log use ρ derivatives and denominators≥ε. Hence spatial integrals remain finite, and every differentiated term has actual L¹ integrability. This supplies a bound for |B_e′| independent of dividing by B_e. Since B_e,a>0, shrink h again if needed to ensure B_e≥B_e,a/2, by the mean value bound. Other divided quantities (e.g. Y_ens for α, κ if inverse, χ only in active sector) need separate real floors or no division. No global future floor assumed.

For any selected smooth raw diagnostic F, the explicit above recurrences and actual compact-prefix norm, denominator and regulator bounds give M_(d+1)≥sup|∂_t^(d+1)F| by ordinary product/quotient/chain estimates or validated local polynomial derivative bounds. For a real certificate this constant must actually be evaluated or enclosed, not just asserted finite. These remain conditional bounds past anchor on this proven local window only; outside, need validated continuation with accumulated error. For sign-clipped/moving-mask diagnostic forecast raw margins instead or derive exact piecewise remainder with certified switch structure.

## 4. Four frozen predictions and reliable remainder/unique event rules

Choose one immutable prospective coefficient table (including anchor ancestry, ν, ε, mode/full-vs-Galerkin convention, quadrature and field-error information, target observable units). Freeze degree d=1,2,3,4 polynomials P_d(h)=Σ_(n=0)^d 	ilde F_n h^n and any root-selection rule, before inspecting corresponding new C12 outputs at 0.75,0.90,1.20,1.50. Record already known shorter prefix so no retroactive blindness claim. If a target is a derivative or crossing, freeze which direction, allowable root window and abstention rule; multiple polynomial roots are not automatically multiple physical events.

If rigorous actual coefficient bounds |F_n−	ilde F_n|≤δ_n and M_(d+1) as above have been obtained on h∈[0,h_cert], Taylor's integral remainder proves
    |F(t_a+h)−P_d(h)|≤E_d(h)
       =Σ_(n=0)^d δ_n h^n+M_(d+1) h^(d+1)/(d+1)!.
Also (Taylor for F_t, same M_(d+1))
    |F_t(t_a+h)−P_d′(h)|≤Σ_(n=1)^d n δ_n h^(n−1)+M_(d+1)h^d/d!.
Thus strict signs when polynomial enclosures exclude zero, and actual unique crossing on an interval where end signs are opposite plus derivative enclosure has fixed sign bounded away from zero m_*>0. For any approximate polynomial root hat h in that interval, mean value gives |h_actual−hat h|≤E_d(hat h)/m_* (include residual |P_d(hat h)| if nonzero). If derivatives or signs fail rigor criteria, report numerical prediction/unknown; no theorem of absence. Derivative jets on a truncated model alone do not bound continuum Taylor coefficient errors δ_n.

Successful agreement of all four degrees with spatial and temporal control on this one field is useful numerical validation, not a rigorous Taylor interval without these actual numerical bounds. Never extrapolate the local remainder beyond its certified horizon. A subsequently frozen refined model is a new labeled forecast, not an edit of old misses. No universal forced physical reversal, no future regularity inference and no global claim.

**GLOBAL REGULARITY — OPEN.**