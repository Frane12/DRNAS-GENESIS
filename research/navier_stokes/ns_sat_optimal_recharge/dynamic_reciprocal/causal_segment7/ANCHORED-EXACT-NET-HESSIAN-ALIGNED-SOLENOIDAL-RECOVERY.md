# Exact net half-Hessian recovery: aligned geometry, genuine defect and solenoidal realizability
25 Dec 2026. Original full h(v)=|v|v and K=(1/4)I+3nnᵀ, actual source G=Q+Γ−L and existing half-Q ownership. The only new quantity considered here is D_actual=(Q/2−G)_+, summed over the three physical gradient directions before positive part. This is not (CP−cO)_+. No new dissipation claimed. Preserve 3/4 D3 and all previously allocated squares.

## 1. Exact gap of the coarse inequality
At U,V≠0 let d=U−V, w=(|U|+|V|)/2, Δr=|U|−|V|, B=a−b,m=(a+b)/2, D=K(Dh_U−Dh_V), S=sym(K(Dh_U+Dh_V)/2).
For v=Kd, uhat=U/|U|, the matrix of D²h_U[ξ,ξ]·v is
E_U=uhat⊗v+v⊗uhat+(uhat·v)(I−uhat⊗uhat); similarly E_V.
Set A=S+(E_U−E_V)/4, X=D+E_U+E_V, M=E_U−E_V−DᵀS⁻¹D/4.
Then H_net=G−Q/2=BᵀAB+BᵀXm+mᵀMm exactly.
O=2w|m|²+(w/2)|B|²+Δr B·m, P=2w|m|²+(w/2)|B|²−Δr B·m.
The exact signed recovery H_net−(cO−CP) is
Bᵀ[A+(C−c)wI/2]B+Bᵀ[X−(C+c)Δr I]m+mᵀ[M+2(C−c)wI]m.
For the previously validated generous fixed c,C this matrix gives the *gap* of the lower estimate. Neither that gap nor CP is an independent physical energy debit. Use H_net directly. At w=0 use the undivided original expression (zero); at a single zero endpoint use the actual a.e. Hessian and limiting convention, not a division by endpoint speed.

## 2. Exactly solvable aligned same-direction family
Let U=r e,V=s e, r,s>0, e a unit eigenvector of K, in particular e=n or e⊥n. Choose an orthonormal eigenbasis with first direction e; denote k_e=eᵀKe, k_j eigenvalues and α_j=2 for j along e, 1 otherwise. For each spatial derivative direction and each velocity component j, let B_j,m_j be its difference/mean components. Set S_j=α_j k_j w, ℓ_j=α_j k_j Δr, γ_j=2α_j k_e Δr.
Then the exact half-net in this component is
H_j=S_j B_j²+(ℓ_j+γ_j) B_j m_j−ℓ_j² m_j²/(4S_j)
=S_j[B_j+(ℓ_j+γ_j)m_j/(2S_j)]²−D_j m_j²,
D_j=[ℓ_j²+(ℓ_j+γ_j)²]/(4S_j).
Consequently on this geometry the true spatial positive debit at a pair is
D_actual=[Σ_{i,j} D_j m_ij²−Σ_{i,j} S_j(B_ij+(ℓ_j+γ_j)m_ij/(2S_j))²]_+.
Keep all squares *inside the one signed defect*, not independently added to the master. This is the exact favorable gradient cone and exact adverse defect, without P/O or coarse constants. In particular for e=n, D_long=5 k_e Δr²/w, D_trans=(365/8)Δr²/w. At equal r=s the defect vanishes for every gradient. For r≠s each 2x2 block has determinant −[ℓ_j²+(ℓ_j+γ_j)²]/4<0, hence precisely one negative and one positive eigenvalue. The three pairs together have three positive and three negative eigenvalues. The adverse eigenvalues vanish quadratically with Δr at fixed w, not at a rate determined by positive partner magnitude. This exact expression recovers the full signed geometry but supplies no uniform cumulative estimate outside previous relative-speed selectors.

## 3. Exact nonconvexity with solenoidal actual gradients
Take n=e=e1, U=2e1,V=e1. A single common x3 derivative a=e2/2,b=3e2/2 and all others zero gives B=−e2,m=e2, S_j=3/8, ℓ_j=1/4, Γ=−13/2. Thus original G=−25/4, Q=1/3, and H_net=−77/12. This is a true positive defect 77/12, not an artefact of a partner bound. U,V and gradients can be realized by smooth compactly supported divergence-free data on R³ at any two distinct points separated along n: prescribe affine trace-free jets near each point. For solenoidal affine field F(y)=v+A y, use vector potential −y×v/2−y×Ay/3 in its ball, multiply by cutoff equal to one near center, and curl; supports can be disjoint. The curl identities follow from homogeneity and div F=0. The resulting smooth finite-energy NS datum has full Poisson pressure; local smooth solution and continuous dependence of the pair jet make the strict adverse sign persist on a short open material patch. No assertion of H_global>0 or survival of all old ownership masks for this example; no divergence on one trajectory.

More generally for any fixed velocities and orientation, any negative 6D endpoint Hessian vector (a,b) can be realized by trace-free rank-one jets a⊗t,b⊗t: take any unit t perpendicular to both a,b, which exists in R³. The total Hessian over spatial directions is multiplied by Σ_i t_i²=1. Compact localization as above gives the same admissible initial gradients. Consequently incompressibility by itself cannot eliminate a negative eigenvalue of the fixed-pair exact Hessian. It does constrain subsequent pressure, transport, and gradient evolution; the cumulative question requires that full history. This does not bypass earlier relative-speed or small-radius allocations.

## 4. Bookkeeping
On untouched full original shares only, G=Q/2+H_net≥Q/2−D_actual. This is the sole proper nonnegative debit if choosing to retain that half-Q pointwise. A signed sum across directions is performed before positive part. A larger signed shell sum may be used if the original master permits it; previously paid shares must not be reinserted. Existing 3/4D3 untouched. Finite pointwise/spectral characterization and actual local counterexample are not cumulative closure. The surviving exact defect and pressure sources remain open.
