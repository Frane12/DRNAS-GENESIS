# Exact nonlinear split and generation of the *joint* pressure–strain gradient
24 Dec 2026. Preserve all earlier sectors and actual single signed heat/record ledger. Smooth full-domain incompressible NS, ν>0. No monotonicity assumed. Not a proof of the outstanding cumulative generic bound.

Use notation from JOINT-PRESSURE-STRAIN-HEAT-LEDGER.md: B⁰=K⁰+A⁰, A⁰=(S²)⁰, ℒ q=K⁰, ℒ*ℒ=2/3 I, K⁰=K+qI/3, and T=∫S:K²=−∫q S:K. The anticommutator {X,Y}=XY+YX. Define full signed N_B and mixed M_B as in the coupled heat equation.

## 1. Exact elimination of pressure-only internal exchange directly in N_B
The term −2⟨B⁰,ℒ(S:K)⟩−⟨B⁰,{S,K}⁰⟩ contains a K⁰ component and an A⁰ component. For K⁰,
```
−2⟨K⁰,ℒ(S:K)⟩ = −(4/3)∫q S:K = +(4/3)T,
−⟨K⁰,{S,K}⁰⟩ = −2∫tr(K⁰ S K)
                  = −2T−(2/3)∫q S:K = −(4/3)T.
```
These cancel **in the actual joint heat source**. This is the same pressure-exchange cancellation found earlier through C′+(3/2)Q_p′, not an additional cancellation to subtract again. Also ⟨K⁰,[u·∇,ℒ]q⟩=0 exactly. Thus the remaining whole-domain nonlinear source Frobenius pairing is precisely
```
⟨B⁰,N_B⟩ = I_cubic + I_self + I_rot + I_pressure + I_transport,
I_cubic = −2⟨ℒ* B⁰,tr G³⟩,
I_self = −2∫B⁰:S³,
I_rot = −2∫tr(B⁰ S Ω²),
I_pressure = −2⟨ℒ* A⁰,S:K⟩ −2∫tr(A⁰ S K),
I_transport = ⟨A⁰,[u·∇,ℒ]q⟩.
```
All five retain actual signs and all cross-couplings. They are NOT independent physical energies and do not have assumed signs. Mixed viscosity stays M_B from the same equation.

The exact Cayley–Hamilton identity for trace-free S gives I_self=−∫|S|² [K:S+tr S³]; substituting D_t q into that expression yields
```
I_self = (1/2)∫|S|² D_t q + (3/4)∫|S|² (ω·Sω)
         −(ν/2)∫|S|² Δq +ν∫|S|² Σ_l tr[(∂_l G)²].
```
This links self-deformation, pressure trace, and vortex stretching from the same field. It is an alternative signed identity, not a second source or a new inequality.

## 2. Derive generation of the actual joint spatial gradient
Let G_B = ||∇B⁰||₂² and ᵊ=−ΔB⁰. From (D_t−νΔ) B⁰=N_B+M_B, differentiate spatially:
```
(D_t−νΔ) ∂_l B⁰ = ∂_l(N_B+M_B) − (∂_l u)·∇B⁰.
```
Full-domain integration gives a second exact diagnostic
```
(1/2)G_B′ +ν||ΔB⁰||₂² =
   ⟨∇B⁰, ∇(N_B+M_B)⟩
   −Σ_{i,j}∫ (∇B⁰_ij)ᵀ S (∇B⁰_ij)
 = ⟨ᵊ,N_B+M_B⟩ −Σ_{i,j}∫ (∇B⁰_ij)ᵀ S (∇B⁰_ij).
```
Strain compression of gradients contributes positively to this diagnostic with the displayed minus sign; pressure transport and geometric source gradient also have their actual signs. This explains how the nonlinear deformation can build a future viscous gradient response without assuming a universally monotone gradient. Exact pointwise relation ∇A⁰={S,∇S}⁰ shows the quadratic dependence of the new gradient on actual strain and its gradient; then
```
G_B=||∇K⁰||² +||∇A⁰||² +2⟨∇K⁰,∇A⁰⟩.
```
The cross term is essential, not a separately selectable negative reserve. For this gradient test the K⁰-only pressure cancellation at zeroth order does NOT automatically carry to pairing against −ΔB⁰; the actual higher-order pressure terms and commutator are retained. The gradient heat sink ν||ΔB⁰||² belongs to THIS higher derivative diagnostic, not spare dissipation for the earlier F₀ ledger.

## 3. Actual cumulative objective, not another speculative sufficient lemma
The previously derived single causal ledger with primitive W_t retains pressure-square negative terms, joint heat νG_B, and signed N_B+M_B once. Insert the exact five-piece nonlinear split there; all complete cycle boundaries are unchanged, no independent recharging budget is invented. This yields an exact accounting identity for the whole rest of the trajectory. The stronger gradient equation quantifies whether vigorous production is actually creating its future diffusion. The integral of the combined positive and negative terms still has not been bounded by O(1+L²) for all smooth R³ initial data. The already proven record-cost contradiction would apply to such an upper bound; it cannot provide it by itself. Any apparent pressure or gradient suppression at a finite sample does not close the generic sector.
