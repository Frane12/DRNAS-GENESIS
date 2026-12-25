# Outer near Poisson cutoff closure: only strong compact middle source survives
25 Dec 2026. **A third actual closed pressure sub-sector** completes the exact compact/outer anchored source decomposition from the two preceding notes. Same original ℛ_j^open receiving operator, no D3 debit, no assumption of new pointwise bounds or global regularity. Existing far-source term is untouched and not separately charged twice.

Retain R_j^far=R_*(r_j/R0)^β, 0<β<1/5; compact R_j^c=c_* R_j^far strictly inside η_far=1, and all prior source/receiving split. Previous exact decomposition:
K = K_far + K^μ_{l_j} + K^{cm}_j + K_outer,near,
K_outer,near = K_near−K^μ_{R_j^c}.
The compact middle source K^{cm} is already separated exactly into weak and strong anchored increments, only weak uniformly bounded. Now observe the outer near difference has the exact identity
**K_outer,near=∂a∂i∂j(G*ψ_{R_j^c})−K_far.**
Since ψ is smooth radial of unit mass, ∂³(G*ψ_R) is smooth and of size ≤CR^-4 for |z|≤R and equals ∂³G (∼r^-4) for |z|>R by Newton shell. Its first derivative similarly scales R^-5 inside and r^-5 outside. Thus
||∂³(G*ψ_R)||₂ ≤ C R^-5/2, ||∇∂³(G*ψ_R)||₂ ≤ C R^-7/2.
With R_j^c=c_*R_j^far and previous K_far bounds, the OUTER NEAR DIFFERENCE has the same norms:
||K_outer,near||₂≤C_c (R_j^far)^−5/2,
||∇K_outer,near||₂≤C_c (R_j^far)^−7/2.
It is compactly supported because both terms equal K outside the previous far cutoffs, and smooth also at origin. No new singular contact terms. Constants depend only on fixed c and profile, not record Q or time.

For actual velocity-stress u_i u_j with ∥u_i u_j∥₁≤2E, define g_o=I_hi,j[K_outer,near*(u_i u_j)]. Keep actual pressure INPUT and still-open receiving projections contractive on L²; convolution and increments give
||g_o||₂ ≤ C E (R_j^far)^−5/2,
||δ_y g_o||₂ ≤ C E ρ (R_j^far)^−7/2,
||∇g_o||₂ ≤ C E (R_j^far)^−7/2.
The outer-near contribution to ORIGINALLY surviving scalar/traceless receiving pressure pairings is exactly ℛ_j^open(g_o) with original shell-only masks, separate from old already-closed ℛ_j^open(I_hi,j[K_far*u⊗u]). No new masks on receiving fields, no modification of projection symbol.

Repeat the matched original far-source Hölder estimate on THIS NEW exact difference:
∫_X |δ(Dh g_o)| |δu_rec| + |δh| |δg_o,rec| 
≤ C[||w||₆ ||δg_o||₂ ||δu_rec||₃ + ||d||₄ ||g_o||₂ ||δu_rec||₄]
≤ C E Z [ρ^{3/2}(R_j^far)^−7/2 + ρ^{1/2}(R_j^far)^−5/2].
Annular radial measure is fixed log factor; summing shells uses exponents 3/2−7β/2>0 and 1/2−5β/2>0. For the actual retained high scalar CONSTANT piece the first pairing obeys
|⟨Dh(u)g_o,P_hi u⟩|≤C||u||₆||g_o||₂||P_hi u||₃≤ C E Z r_j^{1/2}(R_j^far)^−5/2.
The second:
|⟨h,P_hi g_o⟩|≤ C E^{1/4} Z^{3/4} r_j||∇g_o||₂ ≤ C E^{5/4} Z^{3/4} r_j (R_j^far)^−7/2
using the actual high-receiving cutoff |k|≥1/r_j. Last shell exponent 1−7β/2>0. Time factors ∫E Z≤E0²/(2ν) and ∫ E^{5/4} Z^{3/4}≤E0^{5/4} T^{1/4}(E0/ν)^{3/4} finite. Thus every remaining outer-near projected pressure pairing of this exact difference has uniformly finite absolute cumulative action, no reliance on a velocity maximum. Although this proof uses the same norm estimate as old far source, the operator term is distinct; previous energy equality is not a spent budget needing a second debit, and no new ¾D3 is spent. One could equivalently recombine old far+outer-near into the single smooth force K*ψ_Rc; preferred ledger retains old result and adds only the newly bounded difference.

Consequently, after old closure allocations and the new three exact subpieces, the actual surviving projected pressure source is precisely the strong-source compact middle anchored increment integral:
g_j,cm,strong=I_hi,j ∫_{|z|≤R_j^c} K_j^{cm}(z) 1_{|δ_z u|>A_j(|z|)} δ_z u_i δ_z u_j dz.
Act on that remaining vector with unchanged ℛ_j^open. The exact K^{cm}=∂³(G*ψ_l−G*ψ_Rc), and full anchored stress remains. This pressure strong subset and all other surviving geometry/mixed/variable-center/boundary terms still require a uniform signed-prefix bound. No claim that small source radius by itself excludes critical divergence; new lower cutoff l_j can collapse. No reuse of pair-distance microscopic, angular, low-pressure/low-acceleration allocations, nor of K_far or compact micro terms. ¾D3 intact. R_rem open.
