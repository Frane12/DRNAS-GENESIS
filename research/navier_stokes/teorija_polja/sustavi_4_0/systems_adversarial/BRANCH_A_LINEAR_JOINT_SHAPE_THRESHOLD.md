# Branch A — sharpened independent linear target for the common shape response

Continuation of e35dbc7064 and db713f8d, and complementary to MIDDLE_CORE_A_LOG2_FIXED_CENTER_BERNOULLI_GATE.md. Full unforced incompressible R³ NS (ν>0); one real smooth evolution, no extra restriction or reserve. GLOBAL REGULARITY OPEN. All record intervals are the actual first-hitting intervals with all returns.

## 1. Strict per-record threshold, independent of any proposed regeneration upper bound

Keep X=||ω||₂²=2Z, K=||∇ω||₂²/X, α=P/X, b=α−νK, and TΣ=α+νK. Do not confuse X(t) with the prior branch clock X_j=R_j m_j/ν³. Let R_j=2^j Z(a), t_j first hit of R_j, I_j=[t_j,t_(j+1)], m_j=∫_I_j Z, and A mean X_j≤M<∞ eventually. Viscous cost in units of log growth is β_j=ν∫_I_j K. The exact identities are

    ∫_I_j 2b = log 2,
    ∫_I_j 2α = log 2 + 2β_j,
    ∫_I_j 2TΣ = log 2 + 4β_j.                         (A1)

For any valid R³ homogeneous Sobolev constant C_S for ||f||_6≤C_S||∇f||_2, let C0=C_S^(3/2)/√2. By Hölder, interpolation, div u=0 (||S||₂²=X/2), and Sobolev applied to the vector norm via Kato's inequality,

    |α| ≤ (||S||₂/X)||ω||₄²
        ≤ C0 X^(1/2) K^(3/4).                          (A2)

Indeed ||ω||₄²≤||ω||₂^(1/2)||ω||₆^(3/2)≤C_S^(3/2) X K^(3/4). On the entire I_j, even during any negative returns, X≤4R_j and ∫_I_j X²≤8R_j m_j≤8Mν³. Hence temporal Hölder gives

    (log 2)/2 + β_j = ∫_I_j α
        ≤ C0(∫X²)^(1/4)(∫K)^(3/4)
        ≤ D_M β_j^(3/4),  D_M=C0(8M)^(1/4).            (A3)

Consequently, with l=(log 2)/2,

    β_j ≥ b_M:=(l/D_M)^(4/3)>0,   β_j ≤ D_M^4.          (A4)

No lower bound for Z within a record is needed for this proof. A sharper constant is the smaller positive root of l+β=D_M β^(3/4) when roots exist (the maximum on β≥0 of D_M β^(3/4)−β is 27D_M^4/256; if it is less than l, that value of M is already excluded). Equality at tangency is allowed. The explicit b_M is weaker but sufficient. The upper and lower bounds apply to every eligible completed record, not merely a subsequence.

Thus **the actual common shape rate** 2TΣ has the necessary mean ≥log 2+4b_M per record. This is not a new independent dissipation; β_j is the already included viscosity in the exact identity, only moved to the required production side. This threshold is for 2TΣ and its exact double-integrated derivative below, NOT automatically for the different ideal aligned numerator of L1/L2 in MIDDLE_CORE_A_LOG2_FIXED_CENTER_BERNOULLI_GATE.md.

## 2. Local block target without any old-history gain

Let Q=TΣ'. The preceding exact common shape identity integrated twice is

    log[X(t)/X(s)]
       = 2(t−s)TΣ(s) + 2∫_s^t(t−r)Q(r)dr − 4ν∫_s^t K.  (A5)

We need a uniform bound on the boundary term for a fresh anchor within each block; pointwise control of TΣ at a first hitting time is not assumed.

From (A2) maximize C0√X K^(3/4)−νK over K≥0:

    b≤ c X²/ν³,   c=27 C0⁴/256,  X'≤2c X³/ν³.           (A6)

In a hypothetical finite smooth breakdown T with unbounded enstrophy and t_j↑T, integration of (X^(-2))'≥−4c/ν³ up to t_n and passage to the limit yields X(t)≥ν^(3/2)/(2√c√(T−t)). This implies

    ∫_(t_j)^T Z≥ν^(3/2)√(T−t_j)/(2√c).

On a late A tail, ∫_(t_j)^T Z=Σ_(k≥j)m_k≤2Mν³/R_j. Therefore

    T−t_j≤16c M² ν³/R_j².                              (A7)

Even on the last passage from R_j to 2R_j (which is entirely contained in I_j and has Z≥R_j), (A6) implies duration ≥3ν³/(64c R_j²). Since ν∫_(I_j)K≤D_M⁴, select s_j in this passage with

    K(s_j)≤K_M R_j²/ν⁴,  K_M=64c D_M⁴/3.

Continuity or the integral mean value inequality suffices; endpoints are allowed. There X(s_j)∈[2R_j,4R_j]. By (A2),

    |TΣ(s_j)|≤H_M R_j²/ν³,  H_M=2C0 K_M^(3/4)+K_M.

All quantities are on the same real putative path. The scaled boundary contribution in (A5) is at most B_M=32c M² H_M in absolute value for every later t≤T. This is merely a selection of a diagnostic time, not selecting different fluids; the record-time bounds use the complete real intervals.

Taking t=t_(j+L), L≥1, the log ratio ≥(L−1)log2 and the full L−1 intervals after t_(j+1) cost ≥(L−1)b_M. Therefore

    2∫_(s_j)^(t_(j+L)) (t_(j+L)−r) Q(r) dr
        ≥ (L−1)(log2+4b_M) − B_M.                     (A8)

One can further strengthen the threshold for the SAME remaining regeneration after moving the already present negative square in Q to the necessary side. Define ℛ=Q+α²/2=U+Dp+2ν c_comp−2||d||². For each interior full record k=j+1,...,j+L−2, there is at least one full record after it. Thus t_(j+L)−r≥|I_(k+1)|≥3ν³/(64c R_(k+1)²), while |I_k|≤16cM²ν³/R_k². Cauchy and (A1),(A4) give

    ∫_(I_k) (t_(j+L)−r) α² dr ≥ δ_M,
    δ_M = 3(l+b_M)²/(4096 c² M²)>0.

Accordingly for L≥2,

    2∫_(s_j)^(t_(j+L)) (t_(j+L)−r) ℛ(r) dr
        ≥ (L−1)(log2+4b_M)+(L−2)δ_M−B_M.             (A8b)

The sufficient strict upper mean for this numerator is now below log2+4b_M+δ_M. The negative shape-diffusion term −2||d||² remains signed inside ℛ. The α² square is moved once from Q, not charged additionally to Q or the kinetic budget.

The statement also holds with the sharper admissible root in place of b_M. No integral of a positive part is substituted; all negative work and returns, as well as future end time *of this completed block*, are retained. The kernel is not an arbitrary prospective weight: it is the elementary double integration of the real rate derivative.

**GENESIS target (OPEN):** for this same choice or all permitted fresh anchors and an infinite subsequence of late blocks with L→∞ (e.g. j=L=2^k), independently prove

    liminf (2/L) ∫_(s_j)^(t_(j+L)) (t_(j+L)−r) Q(r)dr
       < log2+4b_M.                                    (A9)

Even an upper mean of log2 suffices; no uniform O(1), logarithmic upper bound in the number of records, or pointwise sign of Q is required. This would exclude A, not B. Deriving (A9) from (A5) by assuming the desired bound is circular. We have established only the strict necessary lower linear rate. It does not show that the full pressure can or cannot keep rebuilding it.

## 3. Mechanistic form for the same Q

Write w=ω/√X, r=(S−αI)w, d=ν(Δ+K)w, and c_comp=−∫S:(∇w)^T∇w. Use the already verified decomposition into Avar=⟨(a−α)²⟩_w, Bperp=⟨|ξ|²⟩_w, Cplane=⟨|C₀|²⟩_w, V=⟨|ω|²⟩_w=∫|ω|⁴/X. Here a=χ^TSχ and χ=ω/|ω| on the nonzero set; ⟨f⟩_w=∫|w|²f. The symbol a in this section denotes local stretching, not initial time. Let H=∇²p, q=−Δp=tr((∇u)²), H^o=H+qI/3, ψ=Σ(∂i∂jΔ⁻¹−δij/3)(w_i w_j) with the zero Fourier mode removed when periodic. Dp=−⟨w,H^o w⟩=⟨q,ψ⟩. Put

    F=1.5 Avar+(5/3)Bperp+Cplane/3
     =1.5||r||²+Bperp/6+Cplane/3,
    U=F−V/6,
    Q=−α²/2−2||d||²+U+Dp+2ν c_comp.                  (J1)

Thus the plane source and vortex concentration are a *single* signed defect J=|C₀|²−|ω|²/2. Their intrinsic material amplification is identical: (1/2)D_t J = aJ−3ξ^TC₀ξ−C₀:H−2ξ^TC₀g+νC₀:ΔS−h|ω|²/2, where g=νP_perp Δω/|ω| and h=νχ·Δω/|ω|. In particular J is not assumed nonpositive. From the exact r balance and moving-plane equations in e35dbc7064,

    U'/2+(α+b) U = N + Visc −⟨H,T_shape⟩,              (J2)
    N = ⟨(α−a)|ξ|²/6+(2a+α)J/3−ξ^TC₀ξ⟩_w,
    T_shape = (3/2)sym(r⊗w)+|w|²[sym(ξ⊗χ)/6+C₀/3],
    Visc = −(3/2)ν||∇r||²−3ν⟨r,M⟩
      +⟨ξ·[(C−aI)g+νΔSχ]+h|ξ|²⟩_w/6
      +⟨−2ξ^TC₀g+νC₀:ΔS+h|C₀|²−h|ω|²⟩_w/3,
    M=Σ_l (∂l S)(∂l w).

This derivation uses the exact local amplitude equation and (3),(12) from e35dbc7064. The trace of T_shape is not discarded; H is the full Hessian. U can have either sign, so its homogeneous term alone must not be interpreted as positive damping.

The true pressure's own source obeys, for A_mat=∇u (not branch A),

    (1/2)D_t q = −tr(A_mat³)−S:H+ν tr(A_mat Δ A_mat).    (J3)

By direct differentiation of q=tr(A_mat²) using D_t A_mat=−A_mat²−H+νΔ A_mat; no pressure Hessian closure assumption. Dp is differentiated with the actual Fourier multiplier, including transport:

    Dp'/2 = −⟨ψ,tr(A_mat³)⟩ −⟨H,ψ S⟩
            +ν⟨ψ,tr(A_mat Δ A_mat)⟩
            −⟨H^o w,D_tw⟩ + C_u,
    C_u = −(1/2)⟨ψ,u·∇q⟩+⟨H^o w,u·∇w⟩.             (J4)

For proof use the self-adjoint multiplier in Dp=⟨q,ψ⟩, with M q=−H^o, and apply the product rule to ψ through w⊗w. The displayed C_u is the exact transport commutator; for constant uniform u it vanishes by translation invariance. For actual deforming u it must not be dropped.

Combining J2–J4 builds **one common Hessian contraction** for the geometric/pressure remainder in Q:

    (U+Dp)'/2+(α+b)U
       = N+Visc−⟨ψ,tr(A_mat³)⟩
         +ν⟨ψ,tr(A_mat Δ A_mat)⟩+C_u
         −⟨H,T_shape+ψS+sym((D_tw)⊗w)^o⟩.             (J5)

No separate independent pressure is allocated to each of the three tensor summands. D_tw=r+d, as before. In the last traceless projection only the symmetric receiver tensor is made tracefree, not H itself or T_shape. Equations hold on smooth prefixes with required integrability; the local χ formulas extend in the weighted integrals under the conditions of e35dbc7064.

This is a candidate route to the independent upper rate (A9). One must still control the true coupled tensor and the transport commutator, the deformation defect J, the existing signed compression and the negative terms in J1. We do not assume sign or cancellation in J5. No ¾D₃ spent.

The commutator itself can alternatively be returned to the same pressure Hessian, leaving no separate pressure-related scalar. Incompressibility yields −⟨ψ,u·∇q⟩/2=⟨q,u·∇ψ⟩/2, and q=−tr H, hence

    −⟨H,T_shape+ψS+sym((D_tw)⊗w)^o⟩+C_u
     = −⟨H,T_shape+ψS+sym((∂_tw)⊗w)^o+(I/2)(u·∇ψ)⟩.  (J6)

This is the actual combined contraction, not separate norms. Its spatial integral is Galilean invariant (constant transport contributions cancel by the Fourier multiplier commutator). It has no predetermined sign.

## 4. NEMESIS: four full archived field tangents, no altered run

All computations use the same archived adversarial real solenoidal Fourier fields as e35dbc7064, padded to n>5Kcut, the full untruncated NS derivative and true Poisson pressure; local frame quantities are sampled quadrature (not certified continuous integrals). Dp' is independently evaluated from q_t=2tr(A_mat A_mat,t) and the self-adjoint multiplier, and U' from the direct tangent. Not a continuum time integration or an A singular witness.

| Field | U+Dp | (U+Dp)'/2 | H without transport | transport commutator | combined pressure-related H (J6) | plane-defect source |
|---|---:|---:|---:|---:|---:|---:|
| n80half/initial.f64 | 3283.14 | -719596 | -391206 | 481689 | 90483.1 | -3.06349e+06 |
| n80half/record_1.f64 | 198.594 | 62497 | 930534 | -975673 | -45138.4 | -1.23159e+06 |
| n96/record_1.f64 | 200.663 | 63173.9 | 935846 | -979227 | -43381 | -1.22803e+06 |
| n96/end.f64 | 493.582 | 54619.4 | 1.09176e+06 | -933590 | 158175 | -1.24373e+06 |

Max abs U'/2 closure 1.4e-09; max abs Dp'/2 closure 3.49e-10.

At the first record the common Hessian contribution alone is strongly positive, but the signed transport commutator overcompensates it on both N80half and N96. At N96 end (spectral warning/REFINE), the combined pressure-related work becomes positive. Thus the crucial mechanism is not the sign of the individual pressure channels: their spatial transport can reverse the net actual pressure response, and it can reverse back. The signed plane-defect source is negative in all tested fields but not proved universally. At first record U+Dp is small compared with each of U and Dp separately. None of these finite snapshots provides an A upper mean.

DOKAZANO: (A1)–(A8b) under stated scope, (J1)–(J6) on smooth prefixes. NUMERIČKI: four actual field tangents and shared pressure/transport signs. OPEN: independent upper mean for exactly the numerator of (A9) or (A8b); no global conclusion and no use of ¾D₃.
