# Global attack: genuinely local pressure flux, adjoint heat loss and compatible renewal action
2027-01-01. Full unforced smooth finite-energy incompressible R³ Navier–Stokes. Follows d1a0bd78 and 170445bf. A and B considered; GLOBAL REGULARITY OPEN. ¾D₃ untouched.

## 1. A local potential rather than an arbitrary truncated Hessian (DOKAZANO)
Let q=tr(∇u)², -∆p=q, ω=curl u, F=Sω, L=∂t+u·∇−ν∆. Let ρ_d=1_{|x|<d}/|B_d|. Split the **same canonical pressure** p=p_d+p_far with p_far=ρ_d*p, p_d=p−ρ_d*p. This split differs from the tracefree near/far split in tri-smjera.html but enjoys the same far norm bound. With N=1/(4π|x|), spherical Newton potential gives
 N_d=N−N*ρ_d=
 { (1/(4πr))−(3d²−r²)/(8πd³), r<d; 0, r≥d }.
The inner and outer value and first derivative match at d; there is no surface delta in its distributional Hessian. Thus p_d=N_d*q is a genuinely spatially local potential. ∇N_d=(−x/r³+x/d³)/(4π) for r<d and 0 outside. The far Hessian kernel of N*ρ_d is −I/(4πd³) inside and J=(3nnᵀ−I)/(4πr³) outside. Its operator norm everywhere off the interface is ≤1/(2πd³), so ||H_far||∞≤Z/(πd³). **The far pressure trace is included here**, not discarded. All signs and all cross-zone interactions retained.

Put C_ij=Σ_k ∂k u_i ∂k ω_j, T_d=∇p_d⊗ω+2ν C. Row divergence is (div_row T)_i=∂_j T_ij. Since div ω=0 and Σ∂k O ∂kω=0 (each ∂k O acts as half cross product with ∂kω), the full evolution is
 LF=−div_row T_d−H_far ω.
Thus the near pressure acceleration and mixed viscous acceleration arise from **one** compatible flux. No independently added reserves. Addition of a spatially constant pressure gradient has vanishing row divergence (c⊗ω); no rigid-force surrogate.

## 2. New necessary heat-loss/action product (DOKAZANO)
Use the same completed record as d1a0bd78, final ascent [a,b], δ=b−a, R→2R, c=a−12δ, W_b=2√R. K=(s−c)/12 on [c,a], b−s on [a,b]. Actual passive adjoint Ψ(s)=U(b,s)*ω(b)/W_b, ||Ψ(b)||₂=1. Choose d=8max{(Rδ²)^{1/3},(R²δ³/ν)^{1/4}} (or enlargement). By the three-time Duhamel identity including all returns and the far bound,
 T_near = W_b^{-1}∫_c^b K⟨∇Ψ,T_d⟩ds ≥ η = 0.14255223342735493...
because the far error is ≤13/(512π). These are actual same-time contractions, not an independently evolved test fluid. Ψ need not be divergence-free.

Let P_r be orthogonal row-gradient Fourier projection (right multiplier k⊗k/|k|²). Since ∇Ψ=P_r∇Ψ one may project the combined flux AFTER summing all pressure and mixed components. Its pressure/mixed cross term remains. The actual backward heat balance is
 L_j := 1−||Ψ(c)||₂² = 2ν∫_c^b||∇Ψ||₂² ds ∈(0,1].
The auxiliary L_j measures attenuation of the terminal response, not additional ordinary kinetic dissipation. It is strictly positive in a genuine nonzero L² terminal field over a positive time window: equality would require ∇Ψ=0 almost everywhere and hence Ψ=0 in L², contradicting continuity at b.
Define A_j=(2ν W_b²)^{-1}∫K²||P_r T_d||₂² ds.
Then Cauchy and exact squared defect yield
 A_j L_j ≥ T_near² ≥ η²,
 A_j+L_j−2T_near=∫|| K P_r T_d/(√(2ν)W_b)−√(2ν)∇Ψ ||₂² ds.
This is a simultaneous source/recipient constraint on the same pressure, viscosity, all three directions and all source times. In particular with K≤δ,
 [δ²/(νR)]∫_c^b||P_r T_d||₂² ds ≥ 8η²/L_j ≥ 0.1625691140410167.
If terminal memory becomes almost lossless, L_j→0, the required normalized action becomes arbitrarily large. Conversely a uniform normalized action cap A_j≤M forces actual adjoint attenuation L_j≥η²/M. Neither condition alone implies a contradiction. Associated alignment efficiency T_near/√(A_j L_j) lies in [η/√(A_j L_j),1].

At source time introduce any four actual material masks χ_a summing to one and PSD eigenspace projectors B_i summing to I. Exactly
 T_near = Σ_{a,i}(1/W_b)∫K⟨χ_a B_i∇Ψ,T_d⟩ds.
Here B_i acts on the **left/output** vector index of ∇Ψ; this is a flux-direction work decomposition and is not the previous source-force directional table after integrating by parts. Applying separately differentiated projectors/masks would require their derivative terms. To preserve cancellations use the unsplit combined P_r and sum all signed rows; no double counting individual actions. For localized pressure potential p_d, q in any other zone inside the radius contributes to the same interaction.

## 3. Application to A and B (DOKAZANO necessary; closure OPEN)
Every sufficiently late complete record, in either branch, needs A_j L_j≥η². In A, δ≤Mν³/R² and the lower record duration / overlap lemma of d1a0bd78 applies; bounded overlap lets any *independently proven integrable* positive majorant control the sum. In B the same exact action is necessary, with no uniform δ comparability; an infinite disjoint subsequence exists, but using it does not prove a full-block density constraint.
Consequently any class for which Σ A_j<∞ on a common infinite subsequence of late completed records is regular (contradiction to completion of infinitely many records). More generally if liminf A_j L_j<η² along the hypothetical record sequence, contradiction. These are sufficient conditional certificates, NOT yet an unconditional majorant from initial data. To close globally it suffices to prove a subsequence upper for the single *product* below η² (or the signed work directly below η), not upper bounds for individually separated pressure and viscosity.

## 4. CORE countertest: ordinary E cannot bound this flux pointwise
A legal compact finite-energy solenoidal initial field can be chosen to coincide near x=0 with u=(0,x₁²,x₁x₂). Take a smooth compact cutoff of vector potential V=(-x₁x₂²/2,0,-x₁³/3), identically one in a neighborhood of zero, and set u=curl(cutoff V). At x=0 ω=0, whereas Σ(∂k S)∂kω=(0,2,0): for k=1, ∂₁ω=(1,0,2), ∂₁S has offdiag (1,2)=1, (2,3)=1/2, so contribution (0,2,0); k=2, ∂₂ω=(0,-1,0), ∂₂S only offdiag (1,3)=1/2, hence zero; k=3 zero. Thus LF(0)=-4ν e₂, and -div_row T_d(0)=-4ν e₂ for any d>0, since pressure multiplies ω(0)=0. This is a true NS instantaneous derivative from one smooth datum with its own full pressure, not an imposed acceleration or truncated model. In particular ||P_r T_d||₂>0.
For u_λ(x)=λu(λx), d_λ=d/λ and the corresponding canonical pressure p_λ=λ²p(λx), E_λ=λ^{-1}E, T_{d_λ,λ}=λ⁵ T_d(λx), ||P_r T_{d_λ,λ}||₂²=λ⁷||P_r T_d||₂², while ordinary kinetic energy decreases with λ. Hence no pointwise bound on this actual compatible flux solely from an upper bound on E, uniform over the allowed radii. This uses different initial fields, not one singular trajectory. It does NOT disprove a dynamical cumulative bound on the same trajectory, which is exactly the missing physical mechanism.

## 5. First genuinely unproven step (OPEN)
Need control of joint near-source flux action *times* terminal-response dissipation, or its signed scalar overlap, on a common infinite sequence of full 3D records. The derived lower bound is not an upper bound. Conservation and viscosity do not separately rule out these scale-local events; they control the total kinetic energy budget, not the demonstrated high derivatives. No proof of global regularity or singularity here. No use of reserve ¾D₃. Next attack: test actual generation of C and local pressure q inside the same evolving material neighborhoods, with Ψ propagated on the same drift, and search for a uniform cumulative deficit relative to this precisely defined product.