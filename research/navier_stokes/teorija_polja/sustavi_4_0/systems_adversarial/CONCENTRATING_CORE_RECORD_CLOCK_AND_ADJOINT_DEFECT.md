# DRNAS — koncentrirajuća jezgra, nužna cijena rekordnog sata i adjungirani trzaj
31.12.2026. **GLOBAL REGULARITY — OPEN.** Follow-up to [RECORD-CLOCK](FIRST_PASSAGE_RECORD_NORMALIZED_WINDOW_CLOCK.md). This gives a causal concentration diagnostic on any advancing front, a quantitative CONDITIONAL test of putative concentrating histories, and a full-pressure signed adjoint identity for the instantaneous similarity defect including the physical jerk. It does not claim existence of such a history, a new unconditioned upper bound or a global exclusion. Protected ¾D₃ untouched.

## 1. Causal concentration lower bound, no fitted terminal time needed
Use E=||u||₂²/2, Z=||ω||₂²/2, n=ω/√(2Z), λ=||∇n||₂², α=Z′/(2Z), μ=α+2νλ, Z_R running actual record, ρ=log(Z_R/Z(a)), A=μ√Z/Z_R^(3/2), L_R=log(max(h₀,A)/h₀). The common upper clock is
    L_R≤W_R−3ρ/2+C_data(T),
    W_R=∫_{J_R} R_window/μ, J_R={A>h₀}.
On the advancing front F, α>0, Z=Z_R and A=μ/Z≥2νλ/Z.

For any measurable finite-volume set D with |D|>0, let f_D=∫_D |n|² be the actual enstrophy fraction. Hölder and the R³ homogeneous Sobolev inequality give
    f_D ≤ |D|^(2/3)||n||₆² ≤ C_S² |D|^(2/3)λ.           (1)
In particular define the instantaneous concentration functional
    C_n(t)=sup_D f_D/|D|^(2/3) ≤ C_S² λ.
One may restrict the supremum to balls or use any measured ball; the bound remains valid. No assumption on the center or time derivative of the ball is needed. This is a geometric lower diagnostic on actual normalized curvature, not a second energy account. On F,
    L_R ≥ [log(2ν C_n/(C_S² h₀ Z))]_+,
    W_R ≥ 3ρ/2 + [log(2ν C_n/(C_S² h₀ Z))]_+ − C_data(T).    (2)
For a zero diagnostic the bracketed clipped log means zero. These statements require no terminal time estimate. Equation (2) quantifies the signed work a geometrically concentrating actual fluid would HAVE to sustain. No upper bound on that work or on C_n/Z is asserted.

## 2. General conditional shrinking-core family
Suppose on a single putative R³ history ending at finite T, with τ=T−t, there are fixed positive constants c_−,c_+,f₀,R such that for every sufficiently late t
    c_− τ^(-β) ≤ Z(t) ≤ c_+ τ^(-β),
    ∫_{B(x(t), R τ^γ)}|n|² ≥ f₀,
where β,γ>0. Constants include fixed dimensional reference scales. Ordinary energy already excludes β≥1; the case of interest is 0<β<1. Equation (1) gives λ≥d τ^(-2γ) with d=f₀/[C_S²(4π/3)^(2/3)R²]>0. Also Z_R is comparable to τ^(-β): the record includes Z(t), while every earlier late value is at most c_+ τ(t)^(-β), and the earlier compact prefix is bounded.

Assume 2γ>β. On all sufficiently late advancing fronts, μ≥2ν d τ^(-2γ), so
    A≥c Z_R^(2γ/β−1),
    L_R≥(2γ/β−1)ρ−C_data,
    W_R≥(1/2+2γ/β)ρ−C_data(T).                          (3)
The last step uses the actual signed upper clock with already finite paid terms and bounded skipped-front energy cost. Thus it is a LOWER necessary work slope in this conditional family. Parabolic core with β=γ=1/2 has
    L_R≥ρ−C_data,   W_R≥(5/2)ρ−C_data(T).              (4)
This exceeds the proposed sufficient 3ρ/2+O(log ρ) upper bound by order ρ. It is an adversarial calibration: if that core is realized, a genuine proof must find a contradiction to its required work, NOT impose the lower slope away.

## 3. What real threshold resets would require
At any sufficiently late time A≤h₀ (including exact threshold contacts, whether μ positive or not),
    μ≤h₀ Z_R^(3/2)/√Z≤C τ^(-β).
With the same core condition and 2γ>β, α=μ−2νλ≤−νd τ^(-2γ) eventually. Hence
    Z′/Z ≤ −2νd τ^(-2γ)  whenever A≤h₀ late.              (5)
A small sign oscillation of α about zero cannot reset this clock while the proposed core persists. It requires a real negative relative enstrophy rate of that spatial-curvature scale. This is not a claim that such a drop cannot occur.

For any wholly inactive late interval [s,t], integrate (5) and independently use the two-sided Z law:
    log(c_−/c_+)+β log(τ(s)/τ(t))
        ≤ log(Z(t)/Z(s)) ≤ −2νd∫_s^t τ(r)^(-2γ)dr.
Thus
    β log(τ(s)/τ(t)) + 2νd∫_s^t τ(r)^(-2γ)dr ≤ log(c_+/c_−).   (6)
For γ=1/2 specifically this gives (β+2νd) log(τ(s)/τ(t))≤log(c_+/c_−). For 2γ>1 it bounds t−s≤log(c_+/c_−) τ(s)^(2γ)/(2νd). It limits each contiguous inactive excursion, not the number of excursions; it does not imply a persistent active component. All signs and full dynamics stay unchanged.

## 4. Exact similarity coordinates, instantaneous defect and physical jerk
For a FIXED candidate center x₀ and fixed T (used diagnostically, not inferred from a snapshot), set
    τ=T−t, s=−log(τ/τ_ref), y=(x−x₀)/√(ντ),
    U=√(τ/ν)u, P=(τ/ν)p, Ω=curl_y U=τ ω.
These satisfy the true unit-diffusion similarity equation
    U_s−Δ_y U+(U+y/2)·∇_y U+U/2+∇_y P=0,
    div_y U=0.
Let D=τ∂_t−(x−x₀)·∇_x/2 and c=√(τ/ν). The instantaneous defect ∂_s U, denoted J_s here (not a record index or the physical jerk by itself), and its derivative are exactly
    J_s=c(D−1/2)u,
    ∂_s J_s=c(D−1/2)²u.                               (7)
On the original unforced physical history u_t=νΔu−u·∇u−∇p. Writing v=u_t, j=u_tt and L_x=(x−x₀)·∇_x,
    (D−1/2)²u
      = τ²j−2τv−τ L_x v+(1/4)L_x²u+(1/2)L_xu+(1/4)u.  (8)
The true physical jerk j is used, not a time difference of re-fitted profiles. The pressure derivative is part of j. A moving or rotating trial center would add explicit terms not present in (7); do not import a fixed-center criterion into such coordinates without those terms.

The derivative of the full similarity PDE gives
    ∂_s J_s−ΔJ_s+(U+y/2)·∇J_s+(J_s·∇)U+J_s/2+∇P_s=0,
    div J_s=0.                                          (9)
Here P_s denotes derivative in similarity time. In particular J_s measures instantaneous shape evolution, not return distance after one period. Small period-return mismatch gives no pointwise upper bound on J_s; an oscillating profile can return exactly and still have nonzero instantaneous speed.

## 5. Adapted adjoint identity: local signed enstrophy and defect influx
This is a self-contained adaptation of the adjoint-drift idea, not a claim that it is the theorem of Pineau–Vicol. In similarity coordinates put V=U+y/2, L=−Δ+V·∇ and spatial adjoint L* w=−Δw−div(Vw). Let w(s,y) be a smooth test weight on a fixed similarity-space domain D_y, or a decaying test on all space. For any smooth scalar F define the explicit transport-diffusion boundary flux
    B_w(F)=∫_{∂D_y} [w ∂_n F−F ∂_n w−w F V·n].
For all-space decaying integrable weights/fields this flux is absent when integration by parts is justified. On finite domains do not discard it merely by taking w=0 at the boundary, since −F ∂_n w can remain.

Curl of the full similarity equation yields
    ∂_s Ω+LΩ+Ω=(Ω·∇)U.
For F_Ω=|Ω|²/2, direct testing gives the exact signed identity
    d/ds ∫ wF_Ω
      = ∫ w[ΩᵀS_U Ω−|∇Ω|²−2F_Ω]
           +∫ F_Ω(w_s−L*w)+B_w(F_Ω).                  (10)
In the original variables total similarity enstrophy is
    Z_sim(s)=∫_{R³}F_Ω=τ^(1/2) Z/ν^(3/2),
    ∂_s log Z_sim=2τ α−1/2.
Consequently if M_w=∫wF_Ω/Z_sim (weighted normalized local enstrophy),
    M_w′ = [∫w(ΩᵀS_UΩ−|∇Ω|²)+∫F_Ω(w_s−L*w)+B_w(F_Ω)]/Z_sim
                      −(3/2+2τ α) M_w.                (11)
This connects the local adjoint-weighted mass to the SAME actual relative growth α as the record clock. If w solves the backward-in-time adjoint w_s=L*w on the same interval, the interior weight term is zero. A sequence of frozen elliptic eigenfunctions L*w=λ_s w is NOT this time-dependent adjoint automatically; w_s−λ_s w must be retained. No assumption that the adjoint is known independently of the actual U.

Use now F_J=|J_s|²/2. Equation (9), with div J_s=0, gives
    d/ds ∫ wF_J
      = −∫w[|∇J_s|²+J_sᵀS_U J_s+F_J]
          +∫ P_s J_s·∇w +∫ F_J(w_s−L*w)+B_w(F_J)
          −∫_{∂D_y} w P_s J_s·n.                      (12)
These are signed identities, not monotonicity inequalities. In particular the pressure derivative pairing remains under localization; setting it to zero would be incorrect except with appropriate constant weights/boundaries. Equations (7)–(12) give exact local influx/defect diagnostics, including the full physical jerk and pressure. They spend no D₃ and do not estimate the core fraction or the global R_window by themselves. Coupling their signed right sides to an upper bound on W_R is OPEN. No new energy reserve is appended to the record clock.

## 6. Literature gate and exact scope
[Pineau–Vicol v2, Theorem 1.9, Remark 1.11](https://arxiv.org/html/2607.09619v2#S1.SS5) (verified 31.12.2026): in their unit-viscosity normalized cylinder a local continuation criterion assumes the spatial Type-I rate, a uniform pressure bound in a fixed exterior annulus, and small instantaneous similarity defect on a sufficiently late single slice. The cited weaker version uses the Gaussian-weighted L¹ defect on the rescaled physical ball. These are joint hypotheses; period recurrence, a small core defect in a fixed smaller ball or a grid match cannot substitute for them. The adjoint Bernoulli argument of that paper is not the same as (10)–(12); this report derives and retains the time-dependent drift and boundary/pressure terms explicitly. The source also has separate rotation and discrete scale restrictions in its RDSS result; no universal exclusion of all rotating/periodic similarity profiles follows. Theorem 1.9 is conditional; thresholds depending on its constants must be proven, not selected by numerical convenience. Conversely, if the Type-I and annulus hypotheses hold at an actual singular point, the theorem forces the instantaneous defect norm to stay above its positive threshold on EVERY sufficiently late slice. Its integrated similarity-time length is therefore divergent (at least a positive multiple of elapsed s); with β=1/2, ρ=s/2+O(1). The weighted variant gives the corresponding conditional persistent lower bound in its own weight. This does not yield an upper bound or a signed physical work estimate in W_R, and neither defect length nor its lower bound may be booked as a second energy price.

The [Alpöge–Buckmaster 20 Nov 2026 manuscript](https://github.com/tristanbuckmaster/navier-stokes/blob/main/paper/finite-time-blow-up-navier-stokes.pdf) reports a conditional whole-space finite-energy transfer with ||∇u||₂ comparable to τ^(-1/4) and relative gradient error tending to zero against a nonzero repeating similarity profile. The [original paper, §1.1 and Theorem 1.1, pp. 2–3](https://wcook04.github.io/library/navier-stokes/pdf/paper.pdf#page=3) explicitly assumes a nonzero recurrent profile, with uniform spatial gradient decay (1.3), and gives a uniform positive lower bound for its whole-space gradient norm (Lemma 4.2). Conditional on this profile and transfer theorem, solenoidality gives ||curl W||₂=||∇W||₂ in homogeneous H¹; the uniform |∇W|≲(1+|y|)^(-2) decay bounds the squared curl mass outside radius R by C/R, so choosing R large retains a fixed positive mass uniformly in similarity phase. The stated relative gradient approximation transfers this fraction in L² curl to the finite-energy flow. Hence the conditional transfer really satisfies β=γ=1/2 in §2; no additional unproven core-fraction assumption is required once those profile hypotheses hold. This would meet the adversarial (4)–(6), not contradict an established DRNAS upper bound because there is none. Their authors' [public repository](https://github.com/tristanbuckmaster/navier-stokes#what-is-and-is-not-here) still explicitly omits the certificate data and interval checking computation as checked 31.12.2026. No independent certification of that claimed profile or unconditional singularity is made here; the conditional stress test holds regardless.

## 7. NEMESIS checklist on already accepted same-history fields
First reproduce original E,Z,λ,α,μ,A,Z_R, exact R_exact and masks at true record endpoints. Add ball/volume concentration f_D, |D|^(2/3)λ and (2) without fitted T. If doing a candidate similarity fit, label T,x₀ as diagnostics and keep fixed for (7); compute J_s from full pressure/viscosity/transport RHS and (8) from full jerk, not future data. Check signed adjoint identity (10) and (12) retaining explicit boundary terms before estimating local influx or applying a theorem. Compare instantaneous defect with period recurrence separately. Every continuum claim still needs original spatial and temporal gates and a genuine full-field proof. DOKAZANO: (1),(2),(7)–(12) as identities/inequalities on smooth prefixes; UVJETNO: (3)–(6); OPEN: joint cumulative upper bound and global regularity. ¾D₃ netaknuto.
