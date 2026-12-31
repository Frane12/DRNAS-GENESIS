# Branch A — fixed finite memory of the joint geometry/pressure response

Continuation of 28f34289fa4095edd770882006f9b6221d5283f7. Full unforced incompressible R³ NS on smooth prefixes; one fluid, one pressure, actual first records, every return retained, no reserve ¾D₃. GLOBAL REGULARITY OPEN. This is a finite-memory reduction of the needed independent upper rate, not that upper rate itself.

## 1. One responding scalar, one exact source

Use the notation of BRANCH_A_LINEAR_JOINT_SHAPE_THRESHOLD.md: X=2Z, α=P/X, K=||∇ω||₂²/X, b=α−νK, TΣ=α+νK, w=ω/√X, r=(S−αI)w, d=ν(Δ+K)w. Write c_comp for the signed spatial compression of ∇w, and p_w=−⟨w,Hw⟩ with H=∇²p the full Poisson pressure Hessian.

Define B=U+Dp, where U=F−V/6 and Dp is the tracefree pressure response of (J1). The actual identity is

    B = ||r||₂² + p_w − α²/2,
    Q=TΣ' = B−α²/2−2||d||₂²+2νc_comp.
    ℛ = Q+α²/2 = B−2||d||₂²+2νc_comp.               (M1)

In particular B is signed. It is not a new conserved energy. Move ONLY the existing −α²/2 term outside ℛ, as in (A8b). Its positive necessary threshold is θ_M=log 2+4b_M+δ_M.

(J5),(J6) of the previous report give, after moving the common damping of Dp to the right,

    B'/2+(α+b)B = S_joint,                            (M2)
    S_joint = N+Visc −⟨ψ,tr(A_mat³)⟩
            +ν⟨ψ,tr(A_mat Δ A_mat)⟩ −⟨H,T_all⟩,
    T_all = T_shape + ψ S + sym((∂_tw)⊗w)^o
             +(I/2)(u·∇ψ)+(α+b)(w⊗w)^o.

Here A_mat=∇u, N and Visc exactly those in (J2), ψ the previously defined pressure dual, and ^o denotes tracefree part. T_shape retains its trace. The last tensor comes from (α+b)Dp=−⟨H,(α+b)(w⊗w)^o⟩. The transport commutator is included via (J6), rather than being an independent pressure. Every field and all pressures in this source come from the same actual time and actual trajectory. One can equivalently keep the material version of (J5) and the explicit transport commutator; the same signed integral results.

The exact scalar propagator from z to r is

    A(z,r)=[X(z)/X(r)]² exp(−2ν∫_z^r K),
    B(r)=A(z,r)B(z)+2∫_z^r A(v,r) S_joint(v)dv.        (M3)

In this document A(z,r) is not the branch label. This integrating factor comes from α+b=2b+νK and X'/X=2b; it is not an independently chosen physical weighting. It can amplify over a negative return. Retain its exact value in every source term.

## 2. A genuinely uniform old-memory estimate in branch A

Let R_i=2^i Z(a), t_i first hit, I_i=[t_i,t_(i+1)], m_i=∫_I_i Z, R_i m_i/ν³≤M on the late A tail. Let h_i=ν³/R_i² (the time scale, not a local vortex derivative). Write C0=C_S^(3/2)/√2, c=27C0⁴/256, D_M=C0(8M)^(1/4), where C_S is any admissible homogeneous R³ Sobolev constant for ||f||₆≤C_S||∇f||₂. The previous (A2)–(A7) give

    X'≤2cX³/ν³,   ν∫_I_i K≤D_M⁴,
    T−t_i≤H_time h_i,    H_time=16cM²,
    |I_i|≥3h_i/(64c).

Here T is the hypothetical same finite first breakdown. The endpoint bound follows from the actual tail energy and the enstrophy lifespan inequality, not a future guessed reset. As before choose the anchor s_i in the final passage from R_i to 2R_i so X(s_i)∈[2R_i,4R_i] and

    K(s_i)≤K_M R_i²/ν⁴, K_M=64cD_M⁴/3.

No pointwise higher regularity estimate at a record endpoint is needed. First prove a direct lower bound within each I_i, including returns. From Z'≤8cZ³/ν³ integrate (1/Z)'≥−8cZ/ν³ from any t in I_i to t_(i+1). Thus

    R_i/L_M≤Z(t)≤2R_i,  L_M=1/2+8cM.                (M4)

If the lower bound is inconsistent with Z(t_i)=R_i, the supposed M is already impossible. Otherwise all ratios below are meaningful. This argument retains every return.

We have an independent anchor estimate on B involving only X and K. The standard Sobolev inequality applies also to the norm of vector/tensor fields. Fourier identities give ||∇²u||₂²=||∇ω||₂²=XK and ||∇S||₂≤√(XK). Hence

    ||Sw||₂² ≤ ||S||₆² ||w||₃² ≤ C_S³ X K^(3/2),
    ||H||₂=||q||₂≤||∇u||₄²≤C_S^(3/2) X K^(3/4),
    ||w||₄²≤C_S^(3/2) K^(3/4),
    |p_w|≤C_S³ X K^(3/2).

Since r is orthogonal to w, ||r||²−α²/2=||Sw||²−3α²/2 and α²≤||Sw||², so its absolute value is at most ||Sw||². Thus

    |B(s_i)| ≤ 2C_S³ X(s_i)K(s_i)^(3/2)
             ≤ B_anchor h_i^(-2), B_anchor=8C_S³ K_M^(3/2).  (M5)

This bound comes from ordinary whole-field Sobolev and Poisson, and does not assume the desired regularity or spend a reserve.

Fix any integer m≥1 and a receiver time r∈I_k, with all source records k−m and later in the late A tail. The previous selected s_(k−m) is no later than t_k. By (M4),(M5) and the nonnegative viscosity in (M3),

    |A(s_(k−m),r) B(s_(k−m))|
       ≤ (2L_M)² 4^(−m) B_anchor h_(k−m)^(-2)
       = 4L_M² B_anchor 64^(−m) h_k^(-2).            (M6)

There are two distinct factors here: 4^(−m) from the homogeneous scalar propagator, and 16^(−m) from the earlier natural squared-rate scale. It is the bound on inherited *normalized* response that decays 64^(−m), not a claim that the actual pressure amplitude or individual nonlinear sources decay geometrically. The entire signed history older than s_(k−m) is represented by the one exact inherited value in (M3). No estimate of its absolute total variation or of artificial sources is needed.

## 3. One finite-window signed integral replaces the whole old history

Take a block of L complete records starting at j and ending at t=t_(j+L), anchored at s_j as in (A8b). Use receiver intervals J_k=I_k∩[s_j,t], k=j,...,j+L−1. Define the actual finite-window block functional

    F^(m)_(j,L)
       = 4 Σ_(k=j)^(j+L−1) ∫_(J_k) (t−r)
                      ∫_(s_(k−m))^r A(z,r) S_joint(z) dz dr
         +4∫_(s_j)^t (t−r)[νc_comp(r)−||d(r)||₂²] dr.   (M7)

For the first receiver records, the source cutoff can be before s_j; this is intentional: it is still the actual same fluid and at most m preceding records, not an artificial restart. All masks and projections are as in (M2); no isolated zone evolution. Fubini/interchanging finite smooth integrals is valid, but no modulus may be applied before combining the actual source components. Each source and receiver time is retained with the exact propagator.

For every r∈I_k, t−r≤T−t_k≤H_time h_k and |J_k|≤H_time h_k. Substituting (M3) into (M1) and applying (M6) only to the inherited endpoint gives

    |2∫_(s_j)^t (t−r)ℛ(r)dr − F^(m)_(j,L)|
       ≤ C_tail L 64^(−m),
    C_tail = 8L_M² B_anchor H_time².                    (M8)

This is a uniform finite-memory error *per receiver record*. No upper bound on the positive part of S_joint was used. M6–M8 remain valid for arbitrary oscillations of Z and all φ/pressure signs as long as the late A bound holds.

Combine with the already proved necessary lower bound (A8b):

    F^(m)_(j,L) ≥ (L−1)(log2+4b_M)+(L−2)δ_M
                      −B_M−C_tail L 64^(−m).             (M9)

Thus given any ε>0 choose a finite fixed m (depending only on M and ε) such that C_tail 64^(−m)≤ε. This bounds the entire contribution older than m preceding records *without* guessing how often pressure signs reverse.

For reference, if a uniform independent upper level u<θ_M is proved for (M7), choose ε≤(θ_M−u)/2 and then L large enough to dominate the fixed edge constant B_M+log2+4b_M+2δ_M. A single such sufficiently late block on each hypothetical A trajectory would contradict (M9). Alternatively a liminf upper on large blocks suffices. For u=log2 the margin is 4b_M+δ_M. Both m and a sufficient L can be fixed in terms of M and the independent margin. It is not necessary to control infinitely long memory, and not necessary to prove a uniform O(1) bound on the full cumulative regeneration.

## 4. Physical implementation and first still-open inequality

At a fixed source time z, form the entire S_joint from the actual full pressure q and all contractions in (M2). If desired use the four disjoint material/instantaneous core membership zones: old core still active, recruited, escaped, neither. Partition the spatial source densities only after forming the true nonlocal pressure and ψ. For fractional transported indicators use the four product weights; they sum to one exactly. No differentiation of a changing mask is involved in this allocation; if one instead differentiates a masked functional the transport/rubni terms must be reinserted. The geometry terms, diffusion, transport, pressure and both signs are summed before comparing with the threshold. Neither a fixed donor identity nor a fixed physical region is required.

The required first **OPEN** inequality is now a finite-history upper estimate for the actual (M7), e.g.

    liminf_(J→∞) F^(m)_(J,J)/J ≤ log2

for a finite m chosen using (M8), or more generally a strict mean upper below θ_M−C_tail 64^(−m). This is not a consequence of (M2) alone. Establish it independently from the coupled pressure tensor T_all, plane defect, compression and diffusion, or produce a countertest. No numerical sign observed on four snapshots proves this actual path bound. In particular compactness of fixed-length rescaled windows alone does not establish a uniform deficit or prohibit migration/concentration through them.

DOKAZANO: M1–M9 on the specified smooth prefixes/late A hypothesis, including explicit finite memory and edge constants. OPEN: the independent signed upper estimate and therefore exclusion of A. B not addressed by this reduction. GLOBAL REGULARITY OPEN, ¾D₃ untouched.
