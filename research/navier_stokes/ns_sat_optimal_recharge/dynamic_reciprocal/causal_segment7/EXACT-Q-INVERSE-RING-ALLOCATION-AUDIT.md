# Independent audit of exact Q^-1 ring absorption
Notation E=||u||²/2, Z=||ω||², M=max Z, Q=M/Z0, L=log Q. g=√(2/3)|u|^{1/2}u, D_g=ν||∇g||². On current smooth strips D_g finite locally in time but *not* assumed integrable to possible terminal singularity. d=δu, H=δh, h=|u|u, J=H·d, q=n·d, r=n·H. K0=ρ^-3(κI+3nnᵀ), κ=1/4. Use original chi_j radial annuli with nonnegative partition ∑chi_j≤1.

## Raw vs preferred geometry
ρ⁴ Hᵀ(D K0)d=3(1−κ)qJ+3r|d|²−15rq², where D is actual pair material derivative. Preferred scalar geometry in same c/3 prefactor is −3(1+κ)qJ. Their exact difference is the contraction T[d,d,H]=6qJ+3r|d|²−15rq², κ-free. Bound |T|≤24|H||d|²≤72|d||δg|² using |H||d|≤2w|d|²≤3|δg|². No loss of unrelated pressure or viscosity term: shared cutoff drift must match in both ledgers.
Spatial shift estimates, valid even without uniform max speed:
||d||₃≤(||d||₂||d||₆)^{1/2}≤(2C_S)^{1/2}√(ρ Z);
||δg||₃²≤||δg||₂||δg||₆≤2C_S ρ D_g/ν.
Thus ∫_X |T|≤72(2C_S)^{3/2}ρ^{3/2}√Z D_g/ν. Including ρ^-4 and c/3=1/(8π), integrate with pair volume 4πρ²dρ: ≤36(2C_S)^{3/2} √Z D_g/ν ∫_0^{Rphys}ρ^{-1/2}dρ = C_T √(Rphys Z) D_g/ν, C_T=72(2C_S)^{3/2}. If cutoff θ_j enabled for r_j/R≤16 and annulus support ρ≤2r_j, take Rphys=32R (do not skip √32). Canonical R=r0/Q gives Rphys Z≤32r0Z0. Choose r0≤ν²/[256·32·C_T² Z0] for D_g/16 allocation. This is a conservative explicit constant.

## Moving cutoff
F_j=(1/(8π))∫χ_j HᵀK0d≥0. Since ||K0||=13/(4ρ³), |H||d|≤3|δg|², and exact directional shift Jensen integrated over angle ∫_{S²}||δg||₂²≤(4π/3)ρ²||∇g||₂²,
F_j≤(13/8) D_g/ν ∫χ_j(ρ)ρ dρ.
The stronger individual bound F_j≤(13/8)r_j²D_g/ν requires the annulus normalized radial moment ≤r_j²; mere support [r_j/2,2r_j] does not imply it. But the needed total is proved directly:
∑_{transition}F_j≤(13/8)D_g/ν ∫₀^{32R}ρ dρ=832R²D_g/ν,
as ∑χ_j≤1. For θ decreasing, 1 below8,0 above16, |θ'|≤1/4 in its scalar argument, canonical R shrink R'=−RL' yields |dθ_j/dt|≤4L' on support. Thus |B_R|=|∑F_j θ_j'|≤3328R²L'D_g/ν. No arbitrary adaptive radius claim at Q^-1.
Full enstrophy H=P−νA², A=||∆u||₂, P≤C_S^{3/2}Z^{3/4} A^{3/2}. Maximizing in A gives H≤27/256 C_S⁶ν⁻³Z³ (maximize at A^{1/2}=3C_S^{3/2}Z^{3/4}/(4ν)). Since Z'=2H, on record set L'=M'/M≤27/128 C_S⁶ν⁻³M² a.e., off record L'=0. Canonical R=r0 Z0/M yields |B_R|≤702 C_S⁶ν⁻⁴r0²Z0² D_g. Choose r0≤ν²/(√11232 C_S³ Z0) for D_g/16 allocation.
Terminal Fθ bounded by the separate established G0 Z R² estimate, G0≤C Q, Z≤Z0Q, hence Fθ≤const r0². The pressure + viscosity full original force is recombined in raw derivative before square; square remains exactly once inside this budget. Do not retain it outside as another negative term. Using D_g/16 geometry + D_g/16 moving transfer + D_g/8 outer weak mask = D_g/4, retaining D_c/4 unchanged, leaves overall 3/4 D3. The outer weak mask needs an alternative smaller envelope; its eliminated region may be narrower than the former mask, and the newly uncovered difference remains open. This is not a monotone enlargement of all old closed sets. Only near-ring gain is unconditional under these prior identities.

## Wider arbitrary adaptive radius via integrated tail
If using an integrated tail allocation η(y)=a(1+y)^−1−γ, y=log(R0/ρ), tail=a/γ(1+Y)^−γ. Geometry radial bound ≤const√(Rbar Z). For Rbar=r0 Q⁻¹(1+L)^−p, ratio bounded uniformly if p≥2γ, choose r0 small because √r0 log^γ(1/r0)→0. For the raw Stieltjes radius proof of arbitrary nonincreasing adaptive R≤envelope, boundary transfer upper bound ∫₀^L(1+ℓ)^−2p dℓ requires p>1/2, and p=1/2 gives exact log(1+L) divergence at envelope level. Choose γ=1/4 and p>1/2 to meet both. This divergence is scalar estimate-specific, not actual NS dynamics.
