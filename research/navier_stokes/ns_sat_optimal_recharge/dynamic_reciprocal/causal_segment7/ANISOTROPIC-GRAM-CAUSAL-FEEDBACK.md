# Anisotropic Gram feedback: exact singular-value/orientation balances and a causal spatial sector
24 December 2026. **Exact partial result on smooth finite-energy unforced NS on R³, ν>0. Not a global regularity proof.** Preserve previous low/zero/high receiving, low-input, angular-HH closures and all signed cross terms.

## 1. Left and right Gram tensors separate true shape from rotation
Let G_h=∇u_h=P_h(t)G, S_h,Ω_h its symmetric and skew parts; P_h is the same high-input multiplier as before, not a modified NS. The exact material equation is
```
(D_t−νΔ)G_h = −G_h²−K_h+R_h,
K_h=P_h K,
R_h=G_h²−P_h(G²)+[u·∇,P_h]G+(∂_t P_h)G.
```
Define A=G_h G_h^T, B=G_h^T G_h (positive semidefinite), U=(A+B)^0/4 (the previously isolated anisotropic Gram tensor). Denote S=S_h, Ω=Ω_h in the following formulas only. The exact product rule gives
```
(D_t−νΔ)A = −{S,A}−[Ω,A]
 −K_h G_h^T−G_h K_h +R_h G_h^T+G_h R_h^T
 −2ν Σ_j ∂_j G_h (∂_j G_h)^T,
(D_t−νΔ)B = −{S,B}+[Ω,B]
 −K_h G_h−G_h^T K_h +R_h^T G_h+G_h^T R_h
 −2ν Σ_j (∂_j G_h)^T ∂_j G_h.
```
All terms arise from the same actual velocity, pressure and cutoff. No pressure projection or component of the material transport commutator is omitted. For the unfiltered case R_h=0, K_h=K. On the full domain ∫tr A=∫tr B=||G_h||₂²≤Z; this trace is constrained by enstrophy, not a second energy account.

A and B have identical squared singular values λ_i at each point, including multiplicity. For a simple eigenpair λ_i,e_i of A, put E_A=(D_t−νΔ)A (the complete RHS above). Then
```
D_t λ_i = e_i^T(νΔA+E_A)e_i,
(D_t−νΔ)λ_i = e_i^T E_A e_i
 −2ν Σ_{j≠i,ℓ}|e_j^T(∂_ℓ A)e_i|²/(λ_i−λ_j),
e_j^T D_t e_i = e_j^T(νΔA+E_A)e_i/(λ_i−λ_j), j≠i.
```
Analogous identities hold for B. These are obtained by differentiating Ae_i=λ_i e_i, with normalized eigenvectors, and include the eigenvector-gradient term from the scalar Laplacian. Pure commutator rotation has diagonal pairing zero; it changes the orientation, not the instantaneous eigenvalues of each A or B. For E_A rotation alone, the orientation coefficient is −Ω_{ji} (with plus sign for B); deformation, pressure, R_h and viscosity may change both. At eigenvalue coincidences use the nonsingular tensor/invariant identities below or the invariant spectral subspace; no division by a vanishing gap or claim of globally smooth individual eigenvectors.

One can also write the exact globally meaningful signed equation for ∫||U||²/2 using 4(D_t−νΔ)U=(E_A+E_B)^0 and its joint gradient; it is not an independent heat debit because ∇U is a component of the original pressure–deformation gradient.

## 2. Relative orientation is a genuine reversible exchange, not a dissipative sign
Using equality of the spectra, set A0=A^0,B0=B^0. Exactly
```
||U||_F² = ||A0||_F²/4 − ||A−B||_F²/16.
```
If O_{ij}=e_i·f_j for the two orthonormal eigenbases, then
```
||A−B||_F² = Σ_{ij}(λ_i−λ_j)² O_{ij}².
```
The second equation follows by expanding tr(A−B)² and using the orthogonality row/column sums. It remains meaningful at repeated eigenvalues; changing bases within equal-eigenvalue spaces does not change it. Thus the raw anisotropic stock can change through growth of squared singular values, relative rotation of the left/right axes, or the remaining sources and diffusion. It is not simply the magnitude of the strain.

The skew terms −[Ω,A],+[Ω,B] give **zero** to tr A², tr B² and their traces. Their contribution to D_t||U||² is exactly −(1/16)D_t||A−B||² restricted to these skew terms; therefore positive and negative rotation contributions are a reversible redistribution of the relative alignment, not an extra loss. The pressure part in the sum of A,B is −2{K_h,S_h}, hence in U it is −{K_h,S_h}^0/2. Keep the pressure–orientation cross with the main storage. Even when eigenvalues are stationary, relative orientation may change U. The signed, finite matrix tests accompanying this note exhibit both signs of that exchange, not actual independent fluid trajectories.

**Passive stock control:** periodic exact unforced shear u=(a exp(−νm²t)cos(mz),a exp(−νm²t)sin(mz),0) has G²=0, u·∇G=0, K=0 and N=0; nevertheless A0,B0 and U are nonzero and decay by exp(−2νm²t). This is an exact full periodic NS solution for each m, and it can lie arbitrarily far in the high-input frequencies. It is not a finite-energy R³ nonzero example. It establishes why no inference of active nonlinear birth from raw Gram storage alone is valid. Existing helical and CORE counterexamples remain mandatory.

## 3. Additional continuum spatial closure: moderate anisotropy at arbitrary frequencies
For the actual high input, ||U||₁≤C∫|G_h|²≤CZ by the Gram trace. Choose an amplitude scale a_s=a_* M(s)²(1+L(s))², fixed a_*>0 in consistent units. Let clip_a(U)=min(1,a/|U|)U and U_e=U−clip_a(U). Then
```
||clip_a(U)||₂²≤a ||U||₁≤C a Z,
|{U_e≠0}|≤C Z/a.
∫₀ᵗ w_t ||clip_{a_s}(U)||₂² ds≤C(u₀,ν,a_*)(1+L(t))².
```
Thus moderate **actual anisotropy** (including arbitrary magnitude of the isotropic part, arbitrary orientation and receiving frequencies) is bounded at the record target. Any remaining receiving mask has operator norm ≤1; use this only as a disjoint additional tensor split of the still-uncontrolled Gram U, preserving the cross by the previous exact completed square with explicit coefficient. Do not separately use the heat of U_e: a lower bound for its gradient need not be a lower bound for the joint pressure–strain gradient. This is a closure of a stock component and its entire signed weighted net derivative (integration by parts against W_t), not of each nonlinear birth. The material derivative of the clipping amplitude is retained in that exact derivative; the complementary tensor cancels it.

## 4. New joint delayed-response sector using only a labelled fraction of the existing heat
The previous result on B⁰=K⁰+(S²)^0 (now denote this full storage tensor by V to avoid confusion with the right Gram B) gives ||V||_{L^{1,∞}}≤C Z on R³: pressure is a Riesz Hessian transform of q in L¹, and strain-square is L¹. No cutoff or source sign assumption. With the same clipping amplitude a_s define V_c=clip_a(V), V_e=V−V_c. By the distribution-function bound, layer cake, and the 1-Lipschitz radial excess map on the finite-dimensional tensor space,
```
||V_c||₂² ≤ C a Z,     |{V_e≠0}| ≤ C Z/a,
||V_e||₂² ≤ |{V_e≠0}|^(2/3)||V_e||₆²
           ≤ C (Z/a)^(2/3)||∇V_e||₂²
           ≤ C (Z/a)^(2/3) G_B.
```
Here G_B=||∇V||₂² is the **original single joint heat gradient**. The first inequality for V_c follows by ∫₀ᵃ2r|{|V|>r}|dr; the last via homogeneous Sobolev on R³ and the tensor Lipschitz chain rule. These statements hold on every smooth prefix (the tensor belongs to L² with ∇V in L² there). At |V|=a the weak chain rule suffices. No new norm assumption or instantaneous sign.

Use the actual w_t,W_t from the original record history, W_t′=−w_t. For a.e. s with w_t>0 define the available causal age τ(s)=W_t(s)/w_t(s). Use the **long-response set** defined by the explicit numerical comparison
```
τ(s) ≥ C_* ν^−1 (Z(s)/a_s)^(2/3).
```
C_* is chosen from the Sobolev/weak-L¹ constants so that, with F_mid=||θ_mid^(1/2)V||²/2, contraction of the receiving projection and ||V||²≤2||V_c||²+2||V_e||² imply
```
2 w_t F_mid ≤ 2w_t||V_c||² + (1/4)ν W_t G_B
```
on this set. Indeed 2w_t||V_e||²≤2Cw_t(Z/a_s)^(2/3)G_B≤(1/4)νW_t G_B for C_*≥8C. w_t=0 has no exposure. Observe this is a sufficient **causal elapsed-weight condition**, not a claim that the actual flow always meets it or a universal time to braking; when Z≈M the threshold scales as ν^−1 M^−2/3(1+L)^−4/3 times constants. It remains valid for variable Z.

Accounting: ZERO-LOW-HIGH-CAUSAL-SECTOR left at least (3/4)ν∫W_t G_B after the partial original heat replacement and high-receiving absorption, with the original quarter already allocated. Spend ONLY (1/4)ν∫_{long}W_t G_B now, so ≥(1/2)ν∫W_t G_B remains globally available in that ledger. The moderate term integrates to C(1+L(t))² via the actual energy clock. This closes the whole unresolved middle *linear receiving exposure* during long-response times, independent of number of episodes or spatial scale. On the complementary short-response set use the prior low-input and angular-HH decompositions, including §3 on their remainder; **time-disjoint allocations**, not additive spending. Preserve the earlier low/high receiving bounds and the exact boundary terms. No reserve from individual Gram, strain, gradient-shape or pressure tensors is used.

There is also an exact signed net recharge bound for the clipped full tensor: ∫W_t (||V_c||²/2)'=[W_t||V_c||²/2]_0ᵗ+∫w_t||V_c||²/2≤C(1+L(t))². This includes time-dependent clipping and all actual PDE source/heat pieces together. It does not bound the separated positive birth. The tensor complement and cross contributions remain in the full signed ledger.

## 5. Remaining obstruction and audit
On the complementary short-response set the extreme Gram and jointly active pressure–deformation source can still contribute. Causal age need not satisfy the long-set criterion throughout a hypothetical singular approach (existing record-speed lower bound gives only an age of order M^−2 in the worst case). Do NOT promote the long-set estimate or the singular-value/orientation identities to a global bound for J_r. Full nonlinear birth, mixed viscosity and cross history retain their actual signs. The record energy lower bound remains unchanged. This is additional partial closure using the one original joint heat; a proof of O(1+L²) for all records remains open.

The accompanying exact integer audit checks 96 traceless local matrices for paired self-source, pressure contraction, equality of Gram invariants, orientation square and rotation exchange. Both signs of relative rotation occur. These are algebraic checks, not a continuum certificate, SAT claim, or new DNS. The previous CORE nonmonotone regression and all earlier checks remain unchanged.
