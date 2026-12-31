# Branch A — the actual compatible pressure projection, a tangent cancellation and stronger clock exclusion

Follow-up to fa908bfa4f7ea88c445f41f0efd0a3226e6bc3ab. Full unforced incompressible R³ Navier–Stokes on smooth decaying finite-energy fields, one trajectory and canonical Poisson pressure. Periodic snapshot checks below are normalized spatial averages, not R³ estimates. ¾D₃ untouched. GLOBAL REGULARITY OPEN.

## 1. Exact quadratic tensor projection from velocity-gradient compatibility

Let A=∇u with A_ij=∂_j u_i, S=sym A, Ω=skew A, ω=curl u, q=tr(A²)=|S|²−|ω|²/2=−Δp, H=∇²p, H^o=H+qI/3. Superscript o removes a matrix trace. Define

    W=(4S²+ω⊗ω)^o.

There is an exact pointwise compatibility identity, independent of the enstrophy equation:

    Σ_i ∂_i (A²)_ij
      = Σ_i,k (∂_k u_i) ∂_i ∂_j u_k
      = (1/2)∂_j q.                                 (P1)

The first product term drops by div u=0. From Ω²=(ω⊗ω−|ω|²I)/4,

    4S²+ω⊗ω = 2(A²+(A²)^T)+|ω|² I.

Double divergence and (P1) give 2Δq+Δ|ω|². The trace is 4q+3|ω|². Consequently

    div div W = (2/3)Δq.                             (P2)

For symmetric matrix fields define M T=Σ_ij (∂i∂jΔ^-1−δij/3)T_ij. Its adjoint M* maps a scalar to a tracefree tensor. On nonzero Fourier frequencies its tracefree symbol is k⊗k/|k|²−I/3, of squared Frobenius norm 2/3. On R³ use the usual L² multiplier, on a torus remove the zero mode (q has zero integral). Then

    M W=(2/3)q, H^o=−M* q,
    Π_H=(3/2)M* M is an L² orthogonal projection,
    Π_H W=−H^o.                                    (P3)

This is the actual Hessian-compatible part of the tensor, not a surrogate pressure. In particular W+H^o∈ker M and

    ⟨H^o,W⟩=−(2/3)||q||₂²,
    ||H^o||₂²=(2/3)||q||₂².                         (P4)

For tracefree symmetric 3×3 S, tr(S⁴)=|S|⁴/2. Expanding W pointwise gives

    |W|²=(8/3)(|S|²−|ω|²/2)²+8|Sω|².

The decomposition is therefore quantitatively exact:

    ||W||₂²=(8/3)||q||₂²+8||Sω||₂²,
    ||W+H^o||₂²=2||q||₂²+8||Sω||₂²,
    ||Π_H W||₂² ≤ (1/4)||W||₂².                    (P5)

For W=0, both sides vanish; otherwise the fraction is exactly q²-integral divided by 4 q²-integral +12 |Sω|²-integral. This is a restriction on compatibility of the *joint quadratic tensor*, not a claim that the full pressure or its total signed work is small, or that three quarters is a new energy reserve. The trace is not projected away from full pressure work.

## 2. Apply it to exactly the finite-memory source of the preceding result

For T_all in (M2) of BRANCH_A_FINITE_MEMORY_JOINT_RESPONSE, at each actual time,

    −⟨H,T_all⟩ = ⟨q,tr T_all/3 + M T_all⟩
                = (3/2)⟨M W,tr T_all/3 + M T_all⟩.  (P6)

Equivalently the deviatoric contraction is ⟨Π_H W,Π_H(T_all)^o⟩. The trace term remains; tr T_all=(3/2)[(a−α)|w|²+u·∇ψ], with a=χ^TSχ as in J2. The projection bounds only the deviatoric source. It is not permissible to replace the signed work by the norm of the incompatible part or to infer the sign from (P5). To exploit (P6) in (M7), all source and receiver time weights remain the same and any four-zone allocation is performed only after the true full-pressure and dual fields are constructed.

## 3. Exact collapse of the pressure-source cubic, transport and viscosity terms

Keep ψ=M(w⊗w), Dp=⟨q,ψ⟩, w=ω/√X, b=α−νK, X=||ω||₂², and X'/X=2b. The full Eulerian velocity tangent v=∂_t u is solenoidal. Differentiate q directly:

    q_t=2tr(A∇v)=2div(Av),

because contracting the first derivative of A with v gives zero by incompressibility. By self-adjointness of M and H^o=−M*q,

    Dp'/2 = (1/2)⟨q_t,ψ⟩−⟨H^o w,w_t⟩
           = −⟨∇ψ,Av⟩−⟨H^o w,w_t⟩.              (P7)

The same identity follows from (J4) without using a fictitious derivative variable. Indeed

    tr A³ = div(A²u)−(1/2)u·∇q,
    −⟨ψ,tr A³⟩−(1/2)⟨ψ,u·∇q⟩ = ⟨∇ψ,A²u⟩,
    −⟨ψ,S:H⟩ = ⟨∇ψ,A∇p⟩,
    ν⟨ψ,tr(AΔA)⟩ = −ν⟨∇ψ,AΔu⟩.

Their sum is −⟨∇ψ,A u_t⟩ by the complete NS equation. The remaining receiver transport and material derivative combine to −⟨H^o w,w_t⟩. None is omitted or allocated a separate budget. In particular this cancellation avoids taking absolute values of the individually large cubic, transport and diffusion terms.

Using w_t=curl(v)/√X−b w and curl integration by parts,

    L_resp = A^T∇ψ + X^(-1/2) curl(H^o w),
    Dp'/2 + b Dp = −⟨v,L_resp⟩
                 = −⟨v,Π L_resp⟩,                 (P8)

where Π is the usual solenoidal Leray projection (different from Π_H). Thus the signed source of the same B=U+Dp in M2 can be written

    S_joint = N+Visc −⟨H,T_shape⟩
              −⟨u_t,Π L_resp⟩ + α Dp.              (P9)

The true u_t=−Π((u·∇)u)+νΔu is not a free forcing. This is precisely the previous S_joint, not a replacement model. Although individual Eulerian tangent terms change under a constant boost, the total identity is invariant under translation of the actual history. For curl(Hw) the third derivative of p multiplying w cancels by the symmetry of mixed derivatives; the derivative of the trace correction in H^o must still be kept.

This form is a candidate upper-estimate route: use only the solenoidal part of L_resp, the true instantaneous u_t, and the remaining T_shape pressure work, all under the same exact finite-window propagator. It makes no sign claim about u_t·Π L_resp. A bound on this paired signed work, not independent maxima of arbitrary velocities and receivers, is still needed.

## 4. A stricter explicitly excluded range of branch A clocks

This independent estimate strengthens the constants in 28f34289 and fa908bfa without introducing any additional conditions. For smooth finite-energy decaying solenoidal fields, the global Betchov identity (also recorded earlier in NEAR_CRITICAL_AFFINE_BETCHOV_CORE) gives

    P=∫ω·Sω = −(4/3)∫tr S³.

For completeness tr A=0 ⇒ tr A³=3 det A, whose integral vanishes since det ∇u is a null Lagrangian (Piola identity and decay), and tr A³=tr S³+3tr(SΩ²)=tr S³+(3/4)ω·Sω. Tracefree symmetric S satisfies |tr S³|≤|S|³/√6 by eigenvalue extremization at two equal eigenvalues. In addition the exact solenoidal Fourier identities are ||S||₂²=X/2 and ||∇S||₂²=XK/2, not merely upper bounds. For any admissible homogeneous R³ Sobolev constant C_S,

    |α| = |P|/X ≤ (4/(3√6 X))||S||₃³
      ≤ (4/(3√6 X)) C_S^(3/2)||S||₂^(3/2)||∇S||₂^(3/2)
      = C_B √X K^(3/4),
    C_B=C_S^(3/2)/(3√3).                             (P10)

The previous elementary vorticity bound used C0=C_S^(3/2)/√2. The new coefficient is a factor √2/(3√3) of that value. The inequality is strict on nonzero smooth R³ fields: equality of the L³ interpolation would force |S| constant on its nonzero set, which by continuity and finite L² cannot be a nonzero constant on connected R³. All statements are whole-domain, not local or isotropic assumptions.

Maximize C_B√X K^(3/4)−νK over K:

    b< c_B X²/ν³, c_B=27 C_B⁴/256=C_S⁶/6912,
    Z'< (C_S⁶/(864ν³)) Z³.                          (P11)

For every *completed* first-doubling I_j with R_j=Z(t_j), the signed integral including all returns is

    1/(2R_j)=∫_(I_j) Z'/Z²
         < (C_S⁶/(864ν³)) ∫_(I_j) Z.

Therefore

    R_j m_j/ν³ > 432/C_S⁶.                           (P12)

This excludes any bounded-clock subclass of A with bound M≤432/C_S⁶; it does not exclude arbitrary finite M. Relative to the older coefficient C0, the threshold of this same direct clock argument is stronger by 729/4=182.25. This is a sharpening of a classical strain-enstrophy estimate, not a claim to have discovered Betchov or to solve the general A branch. In the previous necessary linear threshold redo the same calculations with C_B and c_B, D_M=C_B(8M)^(1/4), b_M=(log2/(2D_M))^(4/3) and corresponding anchor and δ_M constants. This substitution is valid for both the lower clock bound and the upper tail constants, and uses no additional reserve. For M above the excluded interval, the independent upper for (M7) remains OPEN.

## 5. NEMESIS: four actual full-field tangents (no new prescribed dynamics)

The reproducer evaluates the real archived periodic solenoidal Fourier polynomials from the previous full stress case, recalculates the entire full Poisson pressure on padded grids n>5Kcut, and derives the untruncated full NS velocity tangent. The polynomial pressure projection identities are exact for the trigonometric fields, up to floating point; nonlinear receiver-frame integrals are sampled, not certified continuum quadrature. R³ Sobolev constants are not applied to periodic normalized averages.

| Field | Hessian fraction of W² | full T_all work | trace part | dev part | Dp'/2 from source tangent | receiver tangent |
|---|---:|---:|---:|---:|---:|---:|
| n80half/initial.f64 | 0.161815 | 882914 | -995670 | 1.87858e+06 | 1.39279e+06 | 739643 |
| n80half/record_1.f64 | 0.160304 | 728209 | 1.00429e+06 | -276076 | 188056 | -839085 |
| n96/record_1.f64 | 0.160246 | 729297 | 1.00959e+06 | -280297 | 188348 | -842670 |
| n96/end.f64 | 0.148572 | 784495 | 1.03322e+06 | -248724 | 273539 | -789057 |

Max projection residual RMS 7.17e-12; max null projection RMS 7.12e-12; max Betchov difference 1.46e-11; tangent identity abs error 0 at stored float precision. The Betchov and pressure compatibility quantities use the full untruncated field.

The compatible pressure fraction is 14.86–16.18% of the joint quadratic tensor's squared norm in these fields, below the proved 25% cap. Actual dev work in the *all-channel* source of M2 goes from positive initially to negative at the first record on both grids, while pressure trace work goes from negative to strongly positive. At the N96 spectral-warning endpoint the dev contraction stays negative while the full signed contraction is positive. Note that T_all here includes the exact extra (α+b)(w⊗w)^o from M2; it is not the earlier J6 tensor by itself. The tangent source into Dp stays positive and the receiver becomes negative, dominating at both first-record controls. These measured signs are not universal and do not close a block inequality.

DOKAZANO: (P1)–(P12), including the explicitly excluded low-clock A subclass; the exact projector and same-velocity tangent identities apply to all regular full NS paths. NUMERIČKI: four actual instantaneous controls. OPEN: a uniform signed upper for the paired work (P9) and the other terms of M7 below θ_M for the entire still-permitted A range. Neither a pressure norm cap nor the new clock threshold excludes all A. B is unclosed. No use of ¾D₃.
