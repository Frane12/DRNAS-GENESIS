# Material three-direction vorticity handoff: signed production, exchange, diffusion
2027-01-01. Full unforced smooth 3DNS, ν>0. Local actual material point, not global covariance principal directions of 4801ec99. GLOBAL REGULARITY OPEN. ¾D₃ untouched. This builds on f86b8aa3 and 22cfdc90.

## 1. Three local principal directions, one resultant
A=∇u, S=(A+Aᵀ)/2, O=(A−Aᵀ)/2, H=D²p. D_tω=Sω+νΔω, D_t S=−S²−O²−H+νΔS, O²=(ωωᵀ−|ω|²I)/4. On a regular material segment where S has simple eigenvalues, choose orthonormal local eigenframe e_i, matrix R with columns e_i, λ_i eigenvalues of S, w=Rᵀω, Ω=RᵀD_tR skew. For i≠j,
 Ω_ij=[−w_i w_j/4−e_iᵀ H e_j+ν e_iᵀ ΔS e_j]/(λ_j−λ_i).
This follows by differentiating Rᵀ S R=diag λ. The numerator has true rotation, full pressure Hessian and diffusion, none optional. Trace pressure retained in H, even though its off-diagonal projection vanishes for an isotropic part.
 D_t w=(diag λ−Ω)w+νRᵀ Δω.
Thus for each component
 D_t(w_i²/2)=λ_i w_i²+Σ_{j≠i}J_ij+ν w_i(e_i·Δω),
 J_ij=−w_i w_j Ω_ij=−J_ji.
Here J_ij is the signed handoff into the i-th component caused by actual rotation of the strain frame relative to the vortex. Decompose Ω linearly by its three physical numerator terms to show distinct pressure, rotational and viscous frame handoffs. Each is antisymmetric on its own; not a new scalar enstrophy source. The actual component is relative to that moving physical frame, not material mass flux. Sum all three before taking signs or norms:
 D_t(|ω|²/2)=Σ_i λ_i w_i²+ν∆(|ω|²/2)−ν|∇ω|².
Viscosity in each moving component is not just ν∆w_i. Set C_k=Rᵀ∂_kR, skew. Then Rᵀ∆ω=Σ_k(∂_k+C_k)²w. This exactly keeps all spatial frame gradient, diffusion and cross terms. No new energy ledger.

At eigenvalue collisions, do not claim inverse-gap blowup: use entire spectral cluster (when separated) or any smooth orthonormal frame. In a general frame, RᵀSR is not diagonal; retain symmetric mixed stretching and the same skew handoff separately. The physical vector/tensor identity is always regular on smooth prefixes.

Alignment activation: when w_i ≠0 and w_j=0 for j≠i at some instant, D_t(w_j²/2)=0 but
 D_t w_j=−Ω_ji w_i+νe_j·∆ω.
If this is nonzero, the missing component starts to grow quadratically in elapsed material time. Thus instantaneous alignment with one stretching line is not a dynamical invariant unless this exact transverse mismatch vanishes (and higher compatibility remains). At degeneracy use transverse projector, not individual eigenvectors.

## 2. Exact full 3D local control: an apparently growing direction can actually lose
Use the actual nonplanar four-carrier field from f86b8aa3, with ν=1/100 and A_phase=x, B=y+z, C=A_phase+B:
 u=(cos B+sin C+sin z, cos A_phase+cos B−sin C,−cos B).
Canonical p as given in f86b8aa3. At x=(0,π/2,0), actual material particle has u=(1,0,0), initial data are solenoidal and depend on all coordinates. Direct differentiation gives
 S=[[0,−1/2,0],[−1/2,−1,0],[0,0,1]],
 ω=(2,0,1), ∆ω=(−4,1,−2),
 H=[[2/3,1/3,1/3],[1/3,−1/3,−1/3],[1/3,−1/3,−1/3]],
 ∆S=[[0,1,1/2],[1,2,0],[1/2,0,−2]].
All entries exact. Ordered λ=(1,(sqrt(2)−1)/2,−(sqrt(2)+1)/2), eigenvectors e1=(0,0,1), e2=(cos(π/8),−sin(π/8),0), e3=(sin(π/8),cos(π/8),0). w=(1,2cos(π/8),2sin(π/8)). Signed per-direction numbers from exact radicals:
 stretching = (1,+.707106781187,−.707106781187)
 direct visc = (−.02,−.075355339059,−.004644660941)
 pressure frame handoffs J^p_12=−1.014938499952, J^p_13=+.062557547571, J^p_23=−.589255650989
 rotation frame handoffs J^r_12=−1.076504843705, J^r_13=−.066352299152, J^r_23=−.353553390593
 viscous frame handoffs J^ν_12=+.010765048437, J^ν_13=+.000663522992, J^ν_23=0.
The reversed entries equal negatives exactly. Totals D_t(w_i²/2) = (−1.103809523810,+1.769620695764,+.234188828045), sum .9. Direct check via ω·Sω+ν ω·∆ω =1−.1=.9. The *strongest stretching* component actually loses; the compressive component actually gains. This is not a sign inferred from only positive stretching or from a fixed Cartesian derivative. Pressure and intrinsic rotation both move the relative orientation, and ν acts simultaneously. It is an instantaneous exact local calculation on the real periodic NS initial field, not evidence of an infinite temporal scenario. Strict signs transfer to valid compact R³ fields: use the expanding plateau curl cutoff of f86b8aa3; local jets exactly equal, Hessian difference from stress changes outside the expanding ball is O(L^-2), since fourth derivative of Newtonian G decays |x|^-5 and stress uniformly bounded. All simple eigenvalues and strict inequalities persist.

## 3. Next actual question, including concentration and zones
The signed exchange cancels in total |ω|², but it changes where future stretching acts. For each material marker/zone and physical evolving frame, record all three w_i, λ_i, J_ij^p, J_ij^r, J_ij^ν and actual viscous covariant term, then sum before taking any absolute value. At spatially varying frames, preserve all C_k. In material zones use true boundary/recruitment and advection terms; do not identify J_ij with spatial donor transport. Compare this with the full weighted gradient covariance and concentration radius. At future times the evolving λ_i themselves respond to the same full Hessian and O². A single sign at a point or predecessor does not guarantee a future global reversal. The unresolved physical mechanism is the duration and repeated renewal of this three-way signed alignment over consecutive actual records and migrating zones. No universal sign or global bound asserted. GLOBAL REGULARITY OPEN.
