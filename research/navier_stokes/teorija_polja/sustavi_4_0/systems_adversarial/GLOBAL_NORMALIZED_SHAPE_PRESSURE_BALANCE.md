# Global shape balance — one normalized vortex distribution, one pressure

Continuation of 92e13da, physics-first. Exact full neforsirana 3DNS identities on smooth finite-energy decaying fields (R³) or periodic fields, and finite periodic tests below. No new physical force, no ¾D₃, no global proof.

## 1. Normalize the actual distribution, not the fluid evolution

Let X=∫|ω|²=2Z>0, N=∫|∇ω|², K=N/X, α=P/X with P=∫ωᵀSω. Define b=α−νK, and the common sum T=α+νK. All ratios computed on the same fluid; the velocity field is not multiplied or modified in the NS evolution. Normalize only the diagnostic vorticity w=ω/√X so ||w||₂²=1.

Define

    r=(S−αI)w,
    d=ν(Δ+K)w,
    s=r+d,
    c=−∫ S:(∇w)ᵀ∇w,
    p_w=−∫ wᵀH_p w.

Then ⟨w,r⟩=⟨w,d⟩=0, and exact material tangent

    D_t w=(S−αI)w+ν(Δ+K)w=s.
    (log X)'=2b.

The pressure p_w equals the single true pressure Hessian contraction; not an independent pressure. c is spatial gradient-direction compression (signed). r is genuine deviation of stretching from global mean along the normalized vortex distribution; d is diffusion's change of normalized shape, not total kinetic energy dissipation.

For the α derivative, use D_tS=−S²−Ω²−H_p+νΔS and Ωω=0. Global cancellation ∫wᵀΔS w=0: ∆S=−sym∇curl ω, integrate by parts using div ω=0, and (ω·∇)ω=∇(|ω|²/2)−ω×curlω. This is not a local cancellation. Consequently,

    α' = −α² + ||r||² + 2⟨r,d⟩ + p_w
       = −α² + ||s||² − ||d||² + p_w.

For K derivative, use the actual material transport and L=−Δ:

    K' = 2⟨Lw,D_tw⟩ −2⟨Lw,u·∇w⟩
       = −(2/ν)⟨d,r+d⟩ +2c.

The spatial term follows by integration by parts; d=−ν(L−K)w. Thus

    T' = −α² + ||r||² − 2||d||² + p_w +2νc.     (1)
    b' = −α² + ||r+2d||² −2||d||² + p_w −2νc.  (2)

The mixed r,d term cancels *exactly* from the common sum (1); both are the same material shape reactions. Here ||d||²=ν²(M/X−K²), M=||Δω||², hence true nonnegative spectral variance, not an extra dissipation reserve. The square in (2) retains its correlation and may not be dropped.

Where α>0, R=α/(νK) gives an additional exact form

    (log R)' =
      −α + ||r+(1+R)d||²/α −(1+R²)||d||²/α
         + p_w/α −2c/K.                      (3)

The R² terms must not be separated as independent budgets. Work where α>0; (1),(2) do not require a sign or division by α. On numerical near-zero α, (3) is not evaluated.

## 2. Geometric source and concentration in the same equation

At ω≠0 put χ=ω/|ω| and write the symmetric trace-free S in an orthonormal frame with first axis χ:

    S = [ a   ξ^T ; ξ  C ],  a=χᵀSχ,  ξ=(I−χχᵀ)Sχ,
    C0=C+(a/2) I_plane, tr C0=0,
    |S|²=3a²/2+2|ξ|²+|C0|².

Let ⟨·⟩_w = ∫|w|² (·), and V=||ω||₄⁴/X. Define actual A_var=⟨(a−α)²⟩_w, B_perp=⟨|ξ|²⟩_w, C_plane=⟨|C0|²⟩_w; values at ω=0 have zero weight. Then ||r||²=A_var+B_perp. For q=−Δp=|S|²−|ω|²/2, Hdev=H+qI/3, and D_p=−∫wᵀHdev w,

    p_w =  (α²+A_var)/2 + (2/3)B_perp
            + C_plane/3 − V/6 + D_p.

Combining with (1) gives a joint exact concentration/geometry balance:

    T' = −α²/2 −2||d||² −V/6
          + (3/2)A_var +(5/3)B_perp + C_plane/3
          + D_p +2νc.                        (4)

The negative vortex concentration is real; it can be offset by the **same** pressure and the actual transverse/plane deformation. No assumption of universal negative pressure or monotone alignment.

## 3. Exact factorization of the nonlocal pressure compensation

Take the real self-adjoint trace-free Fourier multiplier Mij(k)=ki kj/|k|²−δij/3 on nonzero frequencies and zero at k=0. Let ψ=Σ Mij(D)(w_i w_j). Then D_p=⟨q,ψ⟩. On R³ by Plancherel, or periodic averaged norms, the symbol squared Frobenius norm is 2/3. M annihilates trace, and the pointwise rank-one traceless tensor w⊗w−|w|²I/3 has norm √(2/3)|w|². Therefore

    ||ψ||₂ ≤ (2/3)||w||₄².
    ρ=||q||₂/||ω||₄²,
    η=||ψ||₂ / [(2/3)||w||₄²] ∈[0,1],
    γ=⟨q,ψ⟩/(||q||₂||ψ||₂) ∈[-1,1],
    D_p=(2/3)ρ η γ V.                     (5)

If q or ψ is zero take D_p=0 and γ=0. This is exact factorization, not a favourable angle assumed independently. q strength, tensor projection efficiency, and signed alignment are separate physical data of the one state.

Then (4) becomes

    T' + α²/2 +2||d||² + V(1/6−(2/3)ρηγ)
       = (3/2) A_var +(5/3)B_perp + C_plane/3 + 2νc.  (6)

For the concentration-and-deviatoric-pressure pair alone, the sign is controlled exactly by ρηγ vs 1/4. It does NOT control the full equation (6). A bound η≤1 from Plancherel alone does not force the required strict margin; neither ρ nor γ is assumed favourable. For an exact periodic 2D horizontal field, ω vertical, H_zz=0, so q trace and dev pressure cancel in the full vortex contraction despite no 3D stretching. This illustrates why pressure compensation cannot be studied as an isolated brake.

## 4. A genuinely global signed target, without claiming closure

Integrate the exact common sum twice, with b=T−2νK:

    log[X(t)/X(a)] = 2(t−a) T(a)
                      +2∫_a^t(t−s) Q(s) ds
                      −4ν∫_a^t K(s) ds,       (7)
    Q=T' given exactly by (4) or (6).

The time factor is from ordinary double integration, not an invented weighted regularity gauge. All signed returns remain in Q. In particular a finite-time singular classical trajectory would have to exhibit unbounded positive log X. If the signed double integral of Q is uniformly bounded above on smooth prefixes of a finite interval, X remains bounded there. The more restrictive sufficient condition ∫_a^{T_*} (T_*−s) Q_+(s)ds<∞ also follows immediately; bounded H¹ gives continuation by standard local theory. Conversely a finite-time enstrophy blow-up requires this positive renewal integral to diverge. Neither criterion is claimed to hold universally.

The exact analytic target is now to use the **same** shape geometry and pressure to control the common signed renewal in (6) through all records and returns. In particular, if the concentration/pressure pair remains dissipative, the remaining possible renewal is the joint variance, transverse and plane anisotropy, and spatial compression. The target is not to force an absolute sign of Q at every instant. Ordinary scaling also warns against an energy-only bound on these positive rates: on R³, Navier–Stokes dilation uλ=λu(λx,λ²t) sends α,K to λ² times themselves, Q to λ⁴ times itself, and E to λ⁻¹ times E. One cannot count the same energy as a new independent reserve.

## 5. Existing actual fields: independent full and native checks

14 saved full trigonometric polynomials: N80half and N96 adverse initial/relative crest/first record/terminal, shear64 initial/two records/end, Taylor48 initial/end. No simulation or missing fields reconstructed. At each polynomial, compute full Poisson pressure from q on 4Kcut+2 padded grid (quartic zero-mode exact at that grid), direct full RHS derivative, and separate native projected RHS. Relative rate skipped for numerical α≈0. Thus the exact continuum identities are verified at the polynomial state; they are not presumed equal to finite Galerkin tangents at all late records. All spatial integrals are averages for these periodic tests.

Max continuum direct α′ mismatch 3.42e−12, K′ 3.64e−12; shared sum 3.69e−12. Max pressure trace decomposition 1.10e−11, pressure adjoint pairing 1.28e−11, material tangent L² 6.94e−13. Native truncation discrepancies retained. For example N96 first record full α′ −161.589 versus native −209.997 (the difference is real). At late Taylor, T′ negative; shear T′ positive at saved growing records. The signs are not universal.

### Adverse field: pressure efficiency decreases, other shape renewal grows

| state | ρ | η | γ | D_p/(V/6) |
|---|---:|---:|---:|---:|
| N80half initial | .479722 | .447033 | .863496 | .740713 |
| N80half first record | .473260 | .311590 | .697359 | .411338 |
| N96 initial | .479722 | .447033 | .863496 | .740713 |
| N96 first record | .473419 | .311219 | .696313 | .410371 |
| N96 final REFINE | .450251 | .293718 | .601125 | .317987 |

Across the different saved fields, η reaches .673919 on initial Taylor48; its D_p/(V/6)=.977778 despite α=0 there. Thus neither a universal η≤.5 nor a pressure-compensation threshold alone follows from the fields. No time-order certainty for sparse states. At first record q strength relative to vortex concentration changes little, efficiency and signed alignment fall substantially. The concentration-versus-deviatoric pressure pair is negative at all eight sampled adverse states. Its loss alone is not the whole T' balance.

Full instantaneous expanded terms at N96 first record vs last warning field:

| term | first record | final REFINE |
|---|---:|---:|
| −α²/2 | −342.886 | −336.181 |
| 1.5 A_var | +4069.711 | +4306.966 |
| (5/3) B_perp | +9496.860 | +11809.274 |
| C_plane/3 | +7998.640 | +10567.198 |
| −V/6 | −36233.864 | −38400.838 |
| D_p | +14869.316 | +12210.982 |
| −2||d||² | −1.219 | −3.255 |
| 2νc | +35.756 | +56.434 |
| T' | −107.687 | +210.579 |

Thus geometry can renew the common sum even while deviatoric compensation weakens and concentration penalty strengthens. This identifies the remaining physical interaction: the transverse and plane anisotropic shape of the same fluid, not merely pressure norm. Late endpoint is REFINE and not evidence beyond the simulated time.

## 6. Time-integrated native controls, no new evolution

Using all actual accepted rows of N80half/96/112/128, recompute α,K,T,b, their derivatives from P,D and native P′,D′. Formula (7) checked by trapezoidal integration. The normalized growth b has crest ≈31.896; in 128 final warned row b=25.467 while absolute growth Y′ remains positive. T peaks ≈32.245 near .0024 then falls and later rises, final T=27.131; do not assume future monotonicity.

N128 from t=0 to its warning at .0162012708585:

- initial normalized sum time term 2tT0 = +.9450502074,
- signed double renewal integral = −.0110582352,
- −4ν∫K = −.0216519503,
- actual log(Z/Z0) = .9123297676, numerical reconstruction error 1.03e−5.

The observed increase can be accounted for by already-present normalized growth and time even though the cumulative joint renewal is negative in that interval. Later renewal is not inferred. It cannot certify continuation or rule out singularity; upper control of the same Q on arbitrary smooth prefixes remains open.

Reproduce with analyze.py (reads only saved fields) and history.py (reads accepted histories). Scripts and results stored in alpha_K_shape. Whole field source/receiver matrices and transported marker checks in prior main remain compatible; here no fixed spatial mask enters the exact formula. All feedback is on the one full pressure and velocity history.
