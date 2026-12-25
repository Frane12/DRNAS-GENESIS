# Exact next-order feedback of the full pressure-jerk Poisson sources
26 Dec 2026. Preserve actual nonlocal Poisson projection and full original smooth NS trajectory. This derives the time evolution of the contributors measured in a9de206... and 9817abe..., not a claim that the observed sign of common jerk will persist. No D3 debit.

Use G,S,Ω,K,q_p, f_S,f_ω,f_K,f_ν,C_tr from COMMON-PRESSURE-JERK-POISSON-COMPETITION.md. Let D=D_t, P0 pressure inverse gradient operator N=−∇(−Δ)^−1, T_ij=∂i∂j(−Δ)^−1. Physical j_p=C_tr+N(f_S+f_ω+f_K+f_ν). For each source, actual D[N f]=N Df+[u·∇,N]f. Material commutator not omitted; all operators full-space or periodic with zero mean gauge gradient as appropriate.

## Exact derivative of the signed three main geometric sources
D S=−S²−Ω²−K+νΔS, Dω=Sω+νΔω, Ωω=0. Then
Df_S=6 tr S⁴+6 tr(S²Ω²)+6 S²:K−6ν tr(S² ΔS).
Isotropic part of 6 S²:K is −2 q_p tr(S²), while the previous f_K itself had NO isotropic Hessian term (tr S=0). Keep distinct.
Df_ω=−(3/2)|Sω|²+(3/2)ωᵀKω−(3ν/2)[2 Δω·Sω+ωᵀΔSω].
Df_K=2(S²+Ω²):K⁰+2||K⁰||_F²−2ν ΔS:K⁰−2 S:D K⁰.
Exact pressure Hessian commutator:
 D K_ij=∂ij Dp−(∂i u_l)K_lj−(∂j u_l)K_il−(∂ij u_l)∂l p;
 −ΔDp=Σ f−[(Δu)·∇p+2∂i u·∇∂i p].
In S:D K⁰ one may use S:D K since trace S=0.
The positive Hessian square in Df_K and the negative vortex-stretch square in Df_ω are real algebraic feedback terms, but occur as SOURCE of the nonlocal N operator. Their pointwise signs cannot be assigned directly to a longitudinal pressure jerk at a material endpoint. The actual .5615→.600 negative jerk strengthens principally because positive deformation/commutator source contribution loses strength; negative Hessian and rotation contributions weaken. This next-order law gives the physical couplings to audit, not a proof of that pattern on any other trajectory.

## Viscosity and transport source derivatives
f_ν=2ν tr(G ΔG) gives
 D f_ν=2ν tr[(DG) ΔG+G Δ(DG)−G C G],
 C F=(Δu)·∇F+2∂i u·∇∂i F componentwise. DG=−G²−K+νΔG. Thus no hidden mixed derivative omitted.
Transport C_tr,i=Σ_j [T_ij,u_j]q_p. Exact material derivative
 D C_tr,i=Σ_j([T_ij,a_j] q_p+[T_ij,u_j] Dq_p+[D,T_ij](u_j q_p)−u_j[D,T_ij]q_p),
 [D,T_ij]=[u·∇,T_ij], Dq_p=Σ f. This retains the full nonlocal common-material transport, including actual pressure in a. Uniform translation contribution cancels as before. No assumed locality or independent advective pressure model.
At a material pair, common projected derivative has orientation terms n′ and n″ when differentiating n·mean(j_p); exact axis n constant and no angular denominator. Source plus its derivative must be evaluated through full N/commutators, not simply local signs.

## Exact global cubic cancellation, not pointwise pressure sign
tr G=0 implies tr G³=3 det G exactly in 3D. Cofactor row Piola identity ∂j(cof G)_{ij}=0 gives ∂j(u_i(cof G)_{ij})=3 det G. Hence combined f_S+f_ω=−2 tr G³=−2 div(cof G^T u) (components F_j=Σ_i u_i cof G_ij). Spatial integral vanishes on periodic or decaying smooth fields; one recovers exact global deformation/rotation cancellation before applying any absolute estimates. Under local Poisson kernel or weighted pair source it remains a divergence, not zero. No new absolute amplitude bound inferred.
 
All derivatives are exact from full equations and actual commutators. Current near-source microscopic jerk action bounded separately 03e4a36...; common pressure source radius extension and old far source matching preserved. The next-order terms contain actual nonlocal source covariances; not yet a uniform bound of critical q² W_m common-pressure production or of R_rem. No new open estimate promoted to closure, original coercivity and ¾D3 whole.
