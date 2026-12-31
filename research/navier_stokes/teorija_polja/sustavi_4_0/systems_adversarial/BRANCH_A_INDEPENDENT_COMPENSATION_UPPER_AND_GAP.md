# Branch A — independent upper estimate of the full signed compensation, and the precise remaining gap

Continuation of a241c5aa, 6602a336 and dbfb940e. Full unforced incompressible R³ NS, smooth finite-energy decaying fields, one trajectory and canonical pressure, every return retained, ¾D₃ untouched. We specifically attempt the missing independent upper, not just another necessary lower estimate. The following upper is proved but does not close the general A branch.

## 1. Combine the quartic geometric and pressure credit before norms

Use the previous notation X=||ω||₂²=2Z, K=||∇ω||₂²/X, α=P/X, w=ω/√X, d=ν(Δ+K)w, D=||d||₂², c_comp=−∫S:(∇w)^T∇w. At nonzero ω let a=χᵀSχ, ξ=(I−χ⊗χ)Sχ, C₀ the tracefree planar restriction. Avar=⟨(a−α)²⟩_w, Bperp=⟨|ξ|²⟩_w, Cplane=⟨|C₀|²⟩_w with ⟨f⟩_w=∫|w|²f. In this report Bperp denotes the geometric tilt storage, not a branch.

Recall F=(3/2)Avar+(5/3)Bperp+Cplane/3, O=(ω⊗ω)^o, H^o=H+qI/3, q=−Δp=|S|²−|ω|²/2. The exact full signed quantity for the linear gate A8b is

    ℛ = Q+α²/2
      = F+||H^o||₂²/X − ||O+2H^o||₂²/(4X)
                              +2νc_comp−2D.       (U1)

The whole Hessian, including its trace effects, was used in deriving F and U1. The square comes from the existing negative concentration term, not a new selected gauge. Use ||H^o||₂²=(2/3)||q||₂² and the exact local strain decomposition |S|²=3a²/2+2|ξ|²+|C₀|² to combine the two *positive credits algebraically*:

    F+||H^o||₂²/X
      = (1/X)∫[(2/3)|S|⁴+(1/3)|S|²|ω|²+(1/6)|ω|⁴]
                   −(3/2)α²−Bperp/3−2Cplane/3.    (U2)

Indeed F=⟨|S|²⟩_w−3α²/2−Bperp/3−2Cplane/3, and the cross term from q² is −|S|²|ω|². Taking separate norms prematurely would lose this exact negative cross contribution. Let C_S be any admissible homogeneous R³ Sobolev constant. By the exact Fourier relations ||S||₂²=X/2 and ||∇S||₂²=XK/2, plus ordinary L²/L⁶ interpolation,

    ||S||₄²≤(C_S^(3/2)/2) X K^(3/4),
    ||ω||₄²≤C_S^(3/2) X K^(3/4).

The mixed quartic term is bounded by the product of those two quantities. In (U2) the three positive upper coefficients are 1/6, 1/6, 1/6 of C_S³ X K^(3/2), respectively. Thus

    F+||H^o||₂²/X
      ≤ (C_S³/2) X K^(3/2)
                   −(3/2)α²−Bperp/3−2Cplane/3.    (U3)

This is an independent whole-field upper; no enstrophy growth identity is reused as an upper. The geometric negative terms are consequences of the same algebraic decomposition, not independent kinetic-energy debits.

## 2. Optimize actual compression against the actual spectral variance

From Hölder 6,12/5,12/5 and interpolation between 2 and 6 for ∇w, using ||Δw||₂²=K²+D/ν²,

    |c_comp|≤||S||₆||∇w||_(12/5)²
            ≤ C_0 √X K^(5/4)(K²+D/ν²)^(1/4),
    C_0=C_S^(3/2)/√2.                              (U4)

C_0 here is the compression constant, not the smaller Betchov production constant C_B. Put a_c=2ν C_0√X K^(5/4). Use the same true projected transport share λ=||L^(-1)curl N||₂²/(ν²X) of T1–T6, N=−Π div(u⊗u). Exact energy-neutral production gives D≥D_min=α²/λ if λ>0; when λ=0, α=0 and take D_min=0. Keeping one of the two existing negative D copies, maximize the scalar function

    φ(d)=a_c(K²+d/ν²)^(1/4)−d,   d≥D_min.

Its unconstrained nonnegative maximizer is d_*=[ν²((a_c/(4ν²))^(4/3)−K²)]_+ (for K=0 use the continuous zero case). The constrained optimum is d_opt=max(D_min,d_*), by concavity. Therefore

    Γ_λ=φ(d_opt),
    2νc_comp−2D≤Γ_λ−D.                              (U5)

This retains one entire copy of actual D and uses the other to optimize the compression, rather than assuming a sign or counting it again. The exact λ includes the axial pressure, transverse and planar parts of the same velocity quadratic stress in T3; a vanishing transverse share is not an allowed nonzero production source.

For the comparison without measuring λ, maximize on d≥0 instead; Γ_λ≤Γ_0. Also the elementary subadditivity (s+t)^(1/4)≤s^(1/4)+t^(1/4) and optimizing a_c d^(1/4) ν^(-1/2)−d gives the convenient weaker explicit upper

    Γ_0≤2ν C_0√X K^(7/4)
          +3(C_0/2)^(4/3) ν^(2/3) X^(2/3) K^(5/3). (U6)

U5 is sharper and can be evaluated on the actual full fields.

Consequently define the independent upper function

    J_λ=(C_S³/2) X K^(3/2)+Γ_λ.

From U1,U3,U5,

    ℛ ≤ J_λ −3α²/2−Bperp/3−2Cplane/3
                −||O+2H^o||₂²/(4X)−D.            (U7)

No pressure norm is estimated independently of the geometry in the first step, and the negative compatible/incompatible pressure square is kept. U7 does not use a future singularity assumption; it applies on every smooth full-field prefix. All the quantities are from the same real fluid. In particular this is a genuine upper bound on the joint signed compensation, not a lower bound moved to the other side.

## 3. Cumulative upper in A and sharp sufficient comparison

Use the earlier improved A constants M, c=C_S⁶/6912, L_M=1/2+8cM, H_time=16cM², h_i=ν³/R_i², θ_M=log2+4b_M+δ_M. The independent lower bounds on interior full records of a block from s_j to t=t_(j+L) are

    ∫_(I_i)(t−r)α²dr ≥ δ_M,
    ∫_(I_i)(t−r)||O_perp||₂²/(2X)dr≥δ_perp(M),
    4∫_(I_i)(t−r)D dr≥δ_spec(M).

These are precisely A8b, C8 and T7. They are bounds on different terms actually present in U7. In particular the last is used at only half strength because the other copy of D was used for U5. The full Hessian is compatible, so its square in U7 contains the same incompatible pressure/vortex part of C8. The nonnegative planar and transverse terms and the compatible amplitude and direction mismatch can only improve this upper; we do not need to estimate them yet.

Multiplying U7 by 2(t−r) and integrating the actual full block, using all returns,

    2∫_(s_j)^t (t−r)ℛ dr
      ≤ 2∫_(s_j)^t (t−r)J_λ dr
           −(L−2)[3δ_M+δ_perp+δ_spec/2].           (U8)

Here the factor 3δ_M comes from the independent geometric credit reduction in U2, not from deducting the earlier A8b original −α²/2 a second time. By A8b the true left side necessarily satisfies

    2∫_(s_j)^t (t−r)ℛ dr ≥ θ_M L−C_edge.

Thus a sufficient *independent* upper for closure of A is

    liminf_(J→∞) (2/J)∫_(s_J)^(t_(2J))(t_(2J)−r) J_λ(r) dr
          < θ_M + 3δ_M+δ_perp+δ_spec/2.             (U9)

Unlike M7/D9, this sufficient estimate uses only four actual scalar time histories X,K,α,λ, though it was derived from the entire signed pressure/geometry/transport equation and all negative terms above. This is a valid new route to a conditional exclusion, not proof that the inequality U9 always holds. An independent proof that the left mean satisfies U9 would contradict A.

## 4. What the ordinary full dynamics actually gives as an independent upper

We can prove a uniform finite linear upper on the same integral, without assuming U9. On I_i use ν=1,R_i=1 scaled variables Xtilde=X/R_i, Ktilde=ℓ_i² K, Xtilde≤4. The combination J_λ scales as time-rate squared, h_i^(-2) times the normalized J_λ, and λ is scale invariant. We already have Ktilde≤κ_M=L_M Y_M/2 from the actual past derivative estimate C5, and ∫_I_i Ktilde dτ≤D_M⁴. From U6 and t−r≤H_time h_i,

    2∫_(I_i∩[s_j,t])(t−r) J_λ dr ≤ C_upper(M),
    C_upper(M) = 2 H_time D_M⁴ [
        2 C_S³ √κ_M +4 C_0 κ_M^(3/4)
          +3(C_0/2)^(4/3) 4^(2/3) κ_M^(2/3)].       (U10)

The first and last partial intervals also satisfy this upper, using the positive upper polynomial rather than assuming J_λ≥0. Sum to obtain ≤C_upper(M)L. This is the first independent linear upper estimate here; its coefficient is explicit and finite for each fixed M, but it is NOT shown smaller than the threshold in U9. In fact these C5/Gronwall constants are much too large. A better past smoothing bound alone does not solve the sign/efficiency problem.

An optional refinement removes the exponential in the previous C5 pointwise Y estimate: in fixed scaled units choose a short preceding time interval of length ε₀=min(1/g₀,3/(16c)), which lies in at most the preceding and current records, with Xtilde≤4 and their combined ∫Ytilde≤8D_M⁴. It contains an actual point of Ytilde at most 8D_M⁴/ε₀. Apply Ytilde'≤g₀Ytilde from that point to the current time, over at most ε₀, to obtain Ytilde≤8e D_M⁴/ε₀ at every sufficiently late current time. Use the smaller of this and C5 for κ_M in U10. This uses only the actual past and no assumptions near the terminal time. It improves the coefficient while leaving the required strict comparison open.

## 5. Why ordinary clock/energy information does not yet close the upper

For diagnostic purposes consider a *scalar relaxation, NOT a solution of NS*: ν=1,T=1,

    Z(t)=A(1−t)^(-1/2),   K(t)=k/(1−t),
    b(t)=1/[4(1−t)],      α(t)=(k+1/4)/(1−t).

A,k>0. These obey X'/X=2b and b=α−K, and the signed record identities. Their m_i=A²/R_i, hence the clock M=A² is fixed, and ∫Z finite, allowing the ordinary kinetic energy equality E'=-2Z with E(a) large enough. Also α≤C_B√X K^(3/4) when A is sufficiently large at fixed k, so even the stronger production estimate is consistent. This provides no solenoidal field and is explicitly not a physical blowup model or counterexample to regularity.

However the leading positive term of J_0 alone in this scalar test has block integral

    2∫_(t_j)^(t_(j+L)) (t_(j+L)−r)
               (C_S³/2) X K^(3/2) dr
       = 2 C_S³ A k^(3/2)[2L log2−1+4^(-L)].

It grows linearly with an arbitrarily large coefficient as the allowed clock bound M increases. This demonstrates explicitly that ordinary energy finiteness, the exact log-growth identity and scale bounds cannot by themselves give the small coefficient required in U9. It does NOT disprove a true signed PDE inequality, because the necessary geometric, pressure and transport compatibility of this imagined scalar history has not been established. The task is exactly to exploit that additional full dynamics.

The classical literature also distinguishes general Type-I bounds from actual regularity: Barker and Prange, "Quantitative regularity for the Navier-Stokes equations via spatial concentration", https://arxiv.org/abs/2003.06717, develop necessary concentration properties under type-I weak-L³ control, not a general regularity theorem for such bounded norms. A bound on the critical L³ norm would be a different stronger hypothesis. The present A lower and upper estimates have not established it.

## 6. Status and next smallest genuine target

DOKAZANO: U1–U10, a sharp algebraic coupling of full strain geometry and pressure credit, optimized compression against actual spectral residual, and an independent uniform linear upper from the full regular-prefix PDE in A. U9 is a sufficient strict comparison, NOT established. The explicit estimates do not close arbitrary A. The scalar exercise is only a countercheck to deriving the needed coefficient from clocks alone.

The key remaining target is a sharper *time-averaged* upper of the exact signed compensation (U7), using the actual joint mean of K, the transport projection λ, and the pressure-compatible amplitude/directional mismatch, not a maximum of each separately. One may return to D9 with its exact finite memory, all four material zones and full trace, retaining the positive/negative cross terms; U7 provides an independent upper for each full state. The two formulas must agree as upper and exact versions of the SAME ℛ, not be added as independent dissipations. None of the derived lower deficits proves the compensation cannot recur. Global regularity A and B OPEN; ¾D₃ untouched.
