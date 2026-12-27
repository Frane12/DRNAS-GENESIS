# Fixed cube packet periodic image margin and mesh alias control
Additive to independent3a4603eaf4b5a8b4de5a88f524f9d6494fc1e90f. No evaluated finite sign or numerical continuum certificate.
 
## Cube geometry
If actual u support contained |x|∞≤R_cube and box half B>R_cube, periodic image distance for n≠0, m=|n|∞≥1:
|x−y+2Bn|≥||x−y+2Bn||∞≥2Bm−2R_cube≥2(B−R_cube)m.
Thus absolute normalized pressure image error ≤C_img U/[2(B−R_cube)]^5 with same C_img=(1836/(4π))(77/2) from fourth Newton derivative and lattice shell count. No Euclidean B≥2R_s requirement for this sharper margin; any actual positive cube gap works. For original compact cutoff cube R_cube=L+d, d=√L, use actual support, not plateau L alone. This is still only initial fixed physical packet, not later noncompact stress. No claim bound sharp enough for tiny periodic margin before evaluation.

## Exact fixed-box sampling alias
On torus side2B, let μ=π/B, Fourier index n∈Z³, physical k=μn, normalized average convention. Actual smooth periodic packet f coefficients f_n absolutely summable for sufficient Sobolev s>3/2. Uniform grid N samples per dimension yields exact DFT alias f̃_n=Σ_{ℓ∈Z³} f_{n+Nℓ} (up to known phase if origin shifted). Retain |n|∞≤K<N/2. For ℓ≠0,
|n+Nℓ|≥|n+Nℓ|∞≥(N/2)|ℓ|∞.
Then Cauchy for each n with weights <μ(n+Nℓ)>^s:
|Σ_{ℓ≠0} f_{n+Nℓ}|²≤(2/(μN))^{2s} C_s^lat Σ_{ℓ≠0}<μ(n+Nℓ)>^{2s}|f_{n+Nℓ}|²,
C_s^lat=Σ_{m≥1}(24m²+2)m^-2s finite for s>3/2. Distinct retained n modulo N ensure each alias tail term assigned once. Therefore low retained alias error in H^r, r≥0,
||P_K f̃−P_K f||H^r ≤(1+3 μ²K²)^{r/2}(2/(μN))^s sqrt(C_s^lat)||f||H^s.
Omitted exact Fourier tail ||(1−P_K)f||H^r≤(1+μ²(K+1)²)^((r−s)/2)||f||H^s for s≥r. Triangle or orthogonal support combination gives actual fixed-box state error. Shifted sampling phases have modulus1, same bound. For numerical curl of sampled vector potential, apply this bound to potential in H^{r+1}, then actual curl multiplier maps to H^r. If velocity projection applied, its L²/H^r norm≤1 and preserves true solenoidal target. Numerical FFT rounding and actual sampling error additional.
 
Constants depend on fixed B and actual smooth packet Sobolev norm, which must be evaluated or rigorously upper bounded; no unprotected numerical certificate. If K~N/3 and fixed B, error tends0 for s>r with smooth actual packet. Separate from domain image B→∞ at fixed physical θ,a; simultaneous changes require tracking both bounds.

## Initial signed balance Lipschitz on actual fixed-box H³
Assume exact periodic packet u_B and projected approximate v have certified ||v−u_B||H³≤e and both actual H³ bounds. On fixed torus H³→W1∞ with finite box-dependent embedding. Then Z moment difference by ||ω||₂; q=Sω L² difference ≤||S_v−S_u||∞||ω_v||₂+||S_u||∞||ω_v−ω_u||₂. Full pressure Hess H=M(D)(u⊗u) order2 gives ||H_v−H_u||₂≤C||v⊗v−u⊗u||H²≤C(||u||H³+||v||H³)e. Pressure contraction difference ≤||H_v−H_u||₂||ω_v||₄²+||H_u||₂||ω_v⊗ω_v−ω_u⊗ω_u||₂, latter by L4 embedding of curl and product difference; all fixed-bounds. Divide by positive actual Z lower from state norm ball. To certify actual computed products, use full generated finite modes or padded grid sufficient for exact polynomial moment integration, else add separate product alias; no assumption native sampled q²/pressure quadrature exact. These give rigorous convergence route, not a finite result until constants/tails and rounding evaluated.
 
All labels: envelope preparation varying L independent7089..., domain images fixed packet, numerical alias fixed domain. No later periodic-to-R³ time transfer. GLOBAL REGULARITY OPEN, no reserve debit.
