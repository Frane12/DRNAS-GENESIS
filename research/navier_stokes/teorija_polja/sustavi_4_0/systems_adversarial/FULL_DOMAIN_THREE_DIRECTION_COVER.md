# Full 3D domain covered by the signed three-direction ledger
2027-01-01. Same smooth unforced 3DNS; full R³ identity on regular prefixes; exact periodic initial field and finite quadrature as controls. ¾D₃ untouched. GLOBAL REGULARITY OPEN.

## 1. Gap-free full-field identity: no lost volume, no fictitious axes
The actual covariance T=ω⊗ω satisfies
 (D_t−ν∆)T=S T+T S−2ν∑_k ∂_kω⊗∂_kω.
For any smooth symmetric PSD matrices B_i(t,x) summing to I, e_i=ωᵀB_iω/2 has exact
 (D_t−ν∆)e_i=½ T:(D_t−ν∆)B_i
     +½ B_i:(ST+TS)−ν∑_k ∂_kωᵀB_i∂_kω−2ν∑_k ∂_kωᵀ(∂_kB_i)ω.
Their sum is the actual full enstrophy equation (all cross terms vanish only after summing). Fixed global Cartesian projectors give three exact component ledgers at every point with no gap assumption. A local strain eigenframe is physically more informative, but identical eigenvalues do not determine individual axes: only the whole eigenspace is defined. Cannot demand unique labels where the fluid itself doesn't determine them.

Use a C¹ cutoff ψ(s)=0 for s≤1,1 for s≥2, ψ(s)=(s−1)²(5−2s) between. Ordered eigenvalues λ₁≤λ₂≤λ₃; gaps g₁=λ₂−λ₁,g₂=λ₃−λ₂. χ_δ=ψ(g₁/δ)ψ(g₂/δ), δ>0 in strain units. On simple spectrum define B_i=χ_δ P_i, P_i=e_i⊗e_i, i=1,2,3; define B_i=0 on the zero-mask set. B_*= (1−χ_δ)I. Then ∑B_i+B_*=I exactly for the ENTIRE field, all axes and all degenerate/near-degenerate regions. No missing energy and no arbitrary physical interpretation assigned to individual axes there. For smooth PDE identities of second-order weights choose C∞ cutoff with same plateaus (C¹ cutoff suffices for direct material derivative below; may interpret weakly for second derivatives). Material derivative uses real λ_i' = e_iᵀD_t S e_i with full Hessian and diffusion; no artificial reset.

Direct local material identity, all three simple directions:
 D_t e_i^δ=χ_δ[λ_i w_i²+∑_{j≠i}(J^p_ij+J^r_ij+J^ν_ij)+νw_i e_i·∆ω]+(w_i²/2)D_tχ_δ,
 D_t e_*=(1−χ_δ)(ω·Sω+νω·∆ω)−(|ω|²/2)D_tχ_δ.
These are exactly bf32d630 direction exchanges and real mask recruitment. Pointwise sum equals Y=D_t(|ω|²/2) without exception. Antisymmetric internal J pairs cancel; the mask term cancels between separated and grouped sectors. Spatial integration equals derivative of global component storage because div u=0, not because the individual components are conserved. With additional four material/active masks φ_a, each tensor χ_δ P_i can be multiplied by φ_a, with D_tφ_a retained. Sum all 4×(3+grouped) partitions recovers full field exactly; pressure and viscosity in the grouped zone remain the actual full vector equation. No additional energy or reserve.

## 2. First full-domain NEMESIS control (not merely one material point)
Use sign-reversed nonplanar four-carrier field −u of f86b8aa3, ν=.01, spatial normalized averages on [0,2π]³. This is the globally rising instantaneous case (previous material trajectory in 3265f8d1 used +u; do NOT conflate). Code and all raw controls: global_3d_directional_snapshot/snapshot.js and results.json. Analytic p, full H and ∆S, ∆ω at every sample; symmetric Jacobi eigenvectors independently verified. Grids 16³,32³,64³ and δ=.2,.4. All 262144 points at 64³ are accounted for. For δ=.2:
| global average | compressive | middle | strongest | grouped |
|---|---:|---:|---:|---:|
| storage | .606201 | 2.031106 | .656924 | .205769 |
| stretching | −1.530633 | +.101662 | +1.643462 | +.035509 |
| direct viscosity | −.024012 | −.099561 | −.027482 | −.008945 |
| pressure frame exchange | −.522188 | +.176192 | +.345996 | 0 |
| rotation frame exchange | +1.598115 | −.227916 | −1.370199 | 0 |
| viscous frame exchange | +.001277 | −.004944 | +.003667 | 0 |
| mask recruitment | +.164811 | +.002804 | −.410577 | +.242963 |
| actual instantaneous rate | −.312630 | −.051764 | +.184868 | +.269526 |
All four rates sum +.09. Actual Z=3.5, P=.25, total viscous part −.16. Pointwise complete ledger maximum remainder 1.50e−13, eigenpair residual≤1.04e−14. Completely separated axes cover 87.3% volume; grouped weighted storage is 5.88% of total. Pressure and intrinsic rotation contributions globally have substantial opposite directional signs even though each full exchange sum is zero.

Controls and limits: δ=.4 gives grouped storage .838767 (23.96%), rates (−.068795,+.139492,−.540073,+.559376), sum .09. Thus individual aggregate rate signs may depend on the separation threshold and its actual recruitment term. At δ=.2, source integrals converge well from 32³ to 64³ but mask recruitment in middle differs by .0308; individual rate not declared converged. The exact full-field sum is invariant under cutoff and all grids. This is a genuine diagnostic of where geometry is changing; no universal characteristic axis or threshold assumed. Local simple directions and grouped collision sector must remain jointly in any time-cumulative proof. Further full time paths, actual original material marker masks and independent quadrature are necessary. GLOBAL REGULARITY OPEN, no ¾D₃.
