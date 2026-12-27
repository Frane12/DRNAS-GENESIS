# Full material space-time commutator hierarchy in 3D NS

Status: PROVED operator identities and exact signed bilinear contractions on smooth finite-energy prefixes with indicated regularity. OPEN uniform cumulative pressure/commutator estimates. No new J_E/A, no D3 allocation.

Notation A_ij=∂_j u_i, S=(A+Aᵀ)/2, Ω=(A−Aᵀ)/2, L=−Δ, D_t=∂t+u·∇. Scalar gradients are columns; for vector fields G_f=∇L^(-1)f has rows equal to gradients of components. Q is orthogonal row-gradient projection, Q⊥=I−Q. Divergence acts on rows when applied to a tensor. Calculations may first be made on smooth decaying test fields and then extended to the finite-norm pairings used below. Inverse identities hold where inverses and pairings exist (on R³ use homogeneous interpretation, not a positive minimum wave number).

## Material derivative and Lagrangian geometry

[D_t,∇]f=−Aᵀ∇f. For a vector V, [D_t,div]V=−div(AV) because Σ_j ∂_j A_{ji}=0. Hence for any time-dependent matrix P,
 [D_t,div(P∇)]=div[(D_tP−AP−PAᵀ)∇].
Applying this to L=−div(I∇),
 C1=[D_t,L]=2div(S∇),
 C2=[D_t,C1]=2div(M∇),
 M=D_tS−AS−SAᵀ.
Exact NS gradient equation D_tA=−A²−H_p+νΔA gives
 D_tS=−S²−Ω²−H_p+νΔS,
 M=−3S²−Ω²−ΩS+SΩ−H_p+νΔS.
All matrices P_n in recurrence P1=2S, P_{n+1}=D_tP_n−AP_n−P_nAᵀ stay symmetric, and the iterated material commutators are div(P_n∇). These are independent of initial field geometry, not estimates of these coefficients.

For material flow X(a,t), F=∇_aX, det F=1, F'=AF, metric m=F^(-1)F^(-T). Pulling L back gives L_a=−div_a(m∇_a). Exact m' =−2F^(-1)S F^(-T), m''=−2F^(-1)M F^(-T). The time derivatives of L_a are pullbacks of C1 and C2 and more generally of C_n, since D_t becomes ∂t along material paths. Thus the spatial deformation and time evolution overlap in one material metric, not separate clocks. No uniform bounds on its eigenvalues or its future variation are assumed.

## Inverse commutator signs and exact geometric regrouping

By differentiating identity LL^(-1)=I,
 B1=[D_t,L^(-1)]=−L^(-1)C1L^(-1),
 B2=[D_t,B1]=2L^(-1)C1L^(-1)C1L^(-1)−L^(-1)C2L^(-1).
Hence for admissible real vector f,g,
 <f,B1g>=2<G_f S,G_g>,
 <f,B2g>=8<Q(G_f S),Q(G_g S)>+2<G_f M,G_g>.
Here ∇L^(-1)div=−Q. Combining the common projection norm with M, using AᵀA=S²−Ω²+SΩ−ΩS, the second formula becomes exactly
 <f,B2g>=2<G_f Aᵀ,G_g Aᵀ>−8<Q⊥(G_f S),Q⊥(G_g S)>
          −2<G_f H_p,G_g>+2ν<G_f ΔS,G_g>.
For f=g the first term is a nonnegative square, the second a nonpositive square; pressure and viscosity retain their true signs. This is a geometric cancellation, not positive damping of the whole operator. No sign asserted for f=g or f≠g, and no new dissipation credited.

## Full transport-diffusion overlap

Let 𝒟=D_t+νL, the actual material-diffusive operator. Then
 [𝒟,L]=C1,
 [𝒟,[𝒟,L]]=C2+ν[L,C1],
 [𝒟,L^(-1)]=B1,
 [𝒟,[𝒟,L^(-1)]]=B2+ν[L,B1].
Since L,C1,B1 self-adjoint at a fixed time, [L,C1] and [L,B1] skew-adjoint. Their real diagonal pairings vanish exactly; cross pairings satisfy <f,[L,B1]g>=−<g,[L,B1]f>, so retain the sign on cross terms rather than drop it. For bilinear time differentiation,
 d/dt<f,B1g>=<𝒟f,B1g>+<f,B1𝒟g>+<f,[𝒟,B1]g>−2ν<Lf,B1g>.
Equivalently symmetrize f,g to cancel the skew term and recover the two original viscous cross contractions. This does not create an additional positive viscous term. The same argument applies to analogous self-adjoint commutator levels where defined.

## Actual stretching mean commutator, all signs retained

For ω=curl u, q=Sω, F_tensor=∇p⊗ω+2νΣ_j ∂j u⊗∂jω,
 D_tω=q−νLω, D_tq=−νLq−div F_tensor.
Define J_c=<ω,B1 q>=2<G_ω S,G_q>. Then
 J_c'=<ω,B2q>+<q,B1q>−ν<Lω,B1q>−ν<ω,B1Lq>
       +2<Q(G_ω S),F_tensor>.
No freezing the commutator; pressure and mixed viscosity use exactly the same physical F_tensor as previous negative-C α ledger. With G=G_ω, H=G_q−p_mG, p_m=C/U, this is J_c=2<GS,H>−2p_m C. The latter uses <GS,G>=−C. Thus differentiating J_c concerns the true signed mean forcing J1+J2, not a new independent diagnostic source.

Regroup the actual ν terms from ΔS in B2, from explicit L contractions and from F_tensor mixed part. The product Laplacian integral cancels all three pure second derivative terms to give exactly
 V_comm=−4νΣ_j [<∂jG_ω ∂jS,G_q>+<∂jG_ω S,∂jG_q>+<G_ω ∂jS,∂jG_q>]
       +4νΣ_j<Q(G_ω S),∂j u⊗∂jω>.
Indeed 2νΔS contraction plus the two −ν B1 L contractions become 2ν times the sum of three pure Laplacian terms, and integration of Δ(G_ω S G_q) yields minus twice the three mixed derivative terms. This is the actual signed mixed viscosity/commutator source; it is not a sum of independent squares.

Regroup actual pressure terms before any absolute estimate:
 P_comm=−2<G_ω H_p,G_q>+2<Q(G_ω S),∇p⊗ω>
       =−2∫ p {Σ_jk ∂j∂k[(G_ωᵀG_q)_jk]+Σ_i ∂i[(Q(G_ω S)ω)_i]} dx,
 p=L^(-1)tr(A²) modulo pressure gauge where appropriate.
This formula integrates the Hessian term twice and the gradient-pressure term once. It is the same pressure field and combined signed kernel, but the two kernel pieces are not shown to vanish. Neither incompressibility nor the projection identities alone set this combined kernel to zero. A uniform cumulative upper bound would require further dynamic estimates; the exact Poisson law is not a sign assertion.

Substitute the geometric regrouping and these combined P_comm, V_comm into J_c':
 J_c'=2<G_ω Aᵀ,G_q Aᵀ>−8<Q⊥(G_ω S),Q⊥(G_q S)>
       +2<G_q S,G_q>+P_comm+V_comm.
This is the full signed second commutator source, with phase/geometric pressure and viscosity information kept. It can be measured on every same-history NEMESIS field using the same definitions and normalization, and checked by actual J_c endpoint differences (separate numerical quadrature/tangent error). No universal dominance of the contraction squares or mandatory pressure reversal follows.

The actual negative-C α integral additionally includes its activation derivatives and full prior joint tensor source. No independent bound of the newly explicit bilinear pressure/transport integral from the finite energy clock has been established. It would be circular to treat the commutator hierarchy as a solved regularity estimate or add its derivative squares to already-owned J_E/A or D3. GLOBAL REGULARITY — OPEN.
