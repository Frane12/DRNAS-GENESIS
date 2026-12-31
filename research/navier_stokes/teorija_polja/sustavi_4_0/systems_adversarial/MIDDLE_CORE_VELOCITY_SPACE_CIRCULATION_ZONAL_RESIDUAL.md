# DRNAS — zonski ostatak: konzervativni transport i cirkulacija u prostoru brzina
31.12.2026. **GLOBAL REGULARITY — OPEN.** Follow-up ONLY to [MID-ZONES-TENSOR](MIDDLE_CORE_ZONAL_TENSOR_PARABOLIC_BALANCE.md). The common adjoint remainder has a further exact annihilator: the entire velocity-space gradient component of convection, even nonlinear, arbitrarily time-dependent, and not necessarily parallel to velocity. A new weighted residual bound retains actual inter-zone interfaces and uses no additional energy. A legal R³ countertest identifies the remaining velocity-space circulation. No claim that this closes the full logarithmic rate; ¾D₃ untouched.

## 1. Retain the same full-pressure all-history contraction
On a smooth finite R³ unforced incompressible NS prefix [a,τ], denote
    N=−(u·∇)u,    F=ΠN=N−∇p,    E=||u||₂²/2.
Keep the actual solenoidal all-history adjoint Φ_τ, its original record weight and the SAME negative contribution D₀:
    W_τ=∫_a^τ〈F,Φ_τ〉dv−D_τ,
    D_τ=∫_{J_R∩[a,τ]} D₀/[μ(1+ρ)]≥0.
For any admissible symmetric matrix B from MID-ZONES-TENSOR set Ψ_B=Π(Φ_τ−Bu). Exact self-adjointness of Π gives
    W_τ=∫〈F,Bu〉+∫〈N,Ψ_B〉−D_τ.                (1)
No pressure has been discarded: F remains full in the first contraction and Π remains in Ψ_B. The second pairing uses raw transport ONLY because its test at this step is solenoidal. Take B=0 if desired, retaining all original work. No separate charge of D₀ or source cost.

## 2. A larger exact cancellation than the global velocity-parallel part
Let G(v,z) be any smooth real function of the velocity coordinate z∈R³ for each physical time v, normalized G(v,0)=0. Its time dependence is arbitrary; no time derivative is taken. On finite prefixes assume integrability of the following expressions (e.g. smooth bounded derivatives on the actual bounded range of u with spatial integrations justified). The chain rule and div u=0 give
    〈N,∇_z G(v,u)〉 = −∫ u·∇_x[G(v,u(v,x))]dx = 0.    (2)
In particular G(v,z)=zᵀA(v)z/2 for ANY real symmetric spatially constant A(v) removes A(v)u from the raw transport pairing at every time. There is NO bound required on the size or time derivative of A in this exact cancellation; this is not the previous backward heat symmetric B test. One can remove nonlinear velocity-space gradients as well. A(v)u alone need not be solenoidal and its pairing with full projected F need not vanish. The proof uses (1) before (2); applying (2) to F directly is invalid.

For the existing true spatial zones χ_i(v,x)≥0, Σχ_i=1, choose separate potentials G_i(v,z) and define
    V(v,x)=Σ_i χ_i(v,x) ∇_z G_i(v,u(v,x)).
The exact signed interface identity is
    〈N,V〉 = ℐ_G(v) = Σ_i∫ G_i(v,u) u·∇χ_i dx.       (3)
Indeed integrate div(χ_i u G_i(v,u)) over space. When the potentials agree, every interface cancels. Otherwise one may replace each G_i in the RHS by G_i−G_ref, since Σ∇χ_i=0. For material markers ∂_vχ_i=−u·∇χ_i, so ℐ_G=−Σ_i∫ G_i(v,u)∂_vχ_i; it is actual label motion, not independent residual noise or a favorable sign. For finite partitions with smooth integrable expressions the identities are exact; countable variants require the indicated pairings/sums to converge, and (2) always needs no marker differentiation.

This distinguishes spatial interchange from a different obstruction inside one fluid: conservative functions of the local velocity state cannot produce net raw convective work, apart from their explicit inter-zone differences. Only the remainder not represented by these functions and the signed interface can contribute to the second term of (1). We have not assumed the actual adjoint is representable by such a gradient.

## 3. Shared analytical upper bound without extra reserve
Let m(v)=||N(v)||₁. If m=0 set d=0; otherwise define the actual probability measure dπ_v=|N|dx/m. Put
    d²_{B,G}(v)=∫ |Ψ_B−V|² dπ_v.
The exact cancellation (3), followed by spatial Cauchy, gives
    〈N,Ψ_B〉 = ℐ_G + 〈N,Ψ_B−V〉
              ≤ ℐ_G + m(v)d_{B,G}(v).              (4)
Moreover, directly from the full ordinary energy identity,
    ∫_a^τ m(v)² dv ≤∫ ||u||₂²||∇u||₂² dv
                   = [E(a)²−E(τ)²]/ν.               (5)
Here Frobenius gradient norm ensures |(u·∇)u|≤|u||∇u|. No new kinetic/viscous budget. The weight π is the actual raw transport distribution, not a numerically guessed zone mask. By Jensen
    d²_{B,G} ≤ Σ_i ∫ χ_i |Ψ_B−∇_z G_i(v,u)|² dπ_v,  (6)
so using any number of zones does not multiply the energy constant or require an absolute sum of pair contractions. All zone cross effects enter the combined test V; (6) is only an upper estimate, not the physical signed ledger.

Let m_B I≤B≤M_B I, H_−(B)=(1/2)∫[−uᵀ(B_v+νΔB)u]_+ as previously. Combining with the exact tensor test bound, the **one common inequality** is
    W_τ ≤ (M_B−m_B)E(a)+H_−(B)
            +∫_a^τ ℐ_G(v)dv
            + sqrt([E(a)²−E(τ)²]/ν) (∫_a^τ d²_{B,G} dv)^(1/2)
            −D_τ.                                   (7)
All terms for the SAME B,G,Ψ and actual history. The interface remains signed; do not move positive parts inside its zone sums. For a common potential G the interface vanishes exactly. This is a new choice of residual norm, measuring where the actual nonlinear transport is active, rather than a global supremum. The BMO route remains available in parallel as an alternative bound, not a second payment. If ψ is not solenoidal after subtracting V, this causes no issue: the remaining pairing in (4) is with N, not F.

For zero interface, at each fixed time define the closed subspace
    mathcal G_v = closure in L²(π_v;R³) of {∇_zG(u(v,x))}.
If a(v,x)=N/|N| on |N|>0, then a⊥mathcal G_v by (2). Thus the actual second work in (1) is precisely
    m〈a, P_(mathcal G_v^⊥) Ψ_B〉_(π_v).
The smallest d in this norm equals distance to mathcal G_v. At finite smooth prefixes use smooth test functions, or countable dense admissible potentials and measurable approximate minimizers with all costs defined. This is a bona fide orthogonal projection of the test under the actual transport measure, not a replacement of u by a probability model. It includes the global symmetric instantaneous cancellation of §2. An exact common potential can be applied without evaluating a division by u or requiring nonzero velocity.

## 4. CORE countertest: a real velocity-space circulation survives
The cancellation cannot extend to arbitrary vector functions of velocity. For each v, the vector measure ℐ_v=u(v,·)_*(N(v,·) dx) on velocity space has finite total variation ≤m(v). Equation (2) says div_z ℐ_v=0 in distributions. It does NOT imply ℐ_v=0. For a physical zone ℐ_(v,i)=u_*(χ_iN dx), its divergence equals −u_*(u·∇χ_i dx) in distributions, by (3). The full sum cancels these interface charges. These are signed currents in velocity coordinates, not mass transport in physical position.

An explicit periodic seed establishes that the divergence-free velocity-space current can be nonzero:
    U=(a sin y,b sin x,c sin(x+y)),   a=b=c=1.
Use spatial mean over the 2π periodic box. It is solenoidal. Let A z=(−z_3,0,z_1) be skew-symmetric, not a velocity gradient. Direct computation yields
    N_1=−ab sin x cos y,
    N_3=−c(a sin y+b sin x)cos(x+y),
    mean(N_1 U_3)=−abc/4, mean(N_3 U_1)=abc/4,
    mean(N·AU)=abc/2>0.                             (8)
The averages follow from sin(x+y)=sin x cos y+cos x sin y, cos(x+y)=cos x cos y−sin x sin y. The sign is exact. This seed by itself is not R³ finite energy. To realize legal full NS data, use the same validated curl-cutoff construction as MID-ZONES-TRANSFER: for a bounded periodic vector potential A_vec of mean-zero U and nonnegative nonzero η∈C_c^∞(R³), set u_R=curl(η(x/R)A_vec). Smooth compact, exactly solenoidal, u_R=η(x/R)U+O(R^−1) with first derivative matching to O(R^−1). By periodic averaging,
    ∫ N(u_R)·A u_R = R³(abc/2)∫η³ + o(R³)>0
for sufficiently large fixed R. These are admissible smooth finite-energy R³ initial data. Standard local unique smooth full unforced NS solution with its actual pressure exists for each ν>0; the raw pairing stays positive initially by continuity. It is therefore impossible to prove a general identity that every function of the velocity state annihilates raw transport, even on a full physical history. This does not claim that A u_R is solenoidal or that 〈F,A u_R〉 equals (8). No blow-up, no artificial force, no changed equations.

## 5. Precise remaining cumulative gap
On the same hypothetical singular history the original record estimate still requires W_τ≥(3/2)log(1+ρ(τ))−C. It would now suffice to find a bounded-spread caloric matrix B_τ as in MID-ZONES-TENSOR and a COMMON velocity-space potential G_τ such that
    (∫_a^τ d²_{B_τ,G_τ}dv)^(1/2) = o(log(2+ρ(τ)))
along an unbounded record sequence. More generally (7) permits physical zone-specific potentials if their actual signed interfaces are controlled jointly. We have **not** proved that residual condition. It is not implied by mere finiteness of m²: the actual adjoint can grow in magnitude and can have genuine circulation and different values at equal velocity states. Optimizing G by data does not eliminate those components. The entire negative D_τ stays available in the original inequality, not in a new reserve.

**DOKAZANO:** (1)–(8), exact removal of arbitrary common velocity-state gradients of the convective remainder; explicit zonal interface and one force-weighted residual estimate with sharp energy factor (5); legal full R³ witness of nonzero skew circulation. **OPEN:** cumulative control of the actual nonconservative/shared spatial residual and zone interfaces in (7). No global regularity claim; no numerical PASS; ¾D₃ untouched.
