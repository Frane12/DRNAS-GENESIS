# P4 projected common tensor — exact orientation and interval diagnostic design

27 Dec 2026. Finite periodic path only. This diagnostic uses same original first-segment affine center and full inherited P4 H¹/H²/H³ error as the centered-stretching audit. No omitted Fourier supports, no physical interpolation, no reset, no extra J_E/A or ¾D3.

F_ij=(∂_i π)ω_j+2ν∑_ℓ(∂_ℓ u_i)(∂_ℓ ω_j), first output index i and second spatial-divergence index j. Verify div over second index exactly against H_pω+2νΣ on the full affine polynomial; ∂_ℓ Ω·∂_ℓω=0. Q is row gradient projection -∇L^-1 div; verify exact div QF=div F and Q²F=QF. G=∇L⁻¹ω, W_q=∇L⁻¹q. ∥G∥²=U exactly. With v=q−pω, H=(I−Π_G)∇L⁻¹v=(I−Π_G) W_q; pG term cancels, preserving common signed geometry even if p degenerates. F⊥=(I−Π_G)QF. Gram expressions:
||H||²=||W_q||²−⟨W_q,G⟩²/U,
||F⊥||²=||QF||²−⟨QF,G⟩²/U,
HF=⟨QF,W_q⟩−⟨QF,G⟩⟨W_q,G⟩/U.
γ=HF/||H||² on nonzero H, F_r=F⊥−γH, ||F_r||²=||F⊥||²−HF²/||H||². Independently audit explicit tensor subtraction at exact t0, orthogonality and exact div channel −⟨v,div F⊥⟩=γV−⟨v,div F_r⟩. No sign assumed.

For interval propagation on the actual first 100 slabs, affine polynomial u0+t u_t(0) is exact initial tangent and full original O(t²) polynomial remainder plus full historical H¹/H²/H³ errors retained. For the normalized periodic torus, ∇u and ω differences in L∞ from H³ as in the previously certified diagnostic. Pressure gradient difference is bounded in L² by Hessian L² difference, with Fourier multiplier |k|≥1 (NOT an R³ estimate). For perturbation d∞=∥∇(u−w)∥∞, d1,d2 true H¹,H² differences, F error ≤ ||∇π−∇π_w||₂||ω||∞ +||∇π_w||∞d1+2ν(d∞||D²w||₂+||∇u||∞d2). Q is contractive in L². G difference norm equals dU (order-zero isometry), W_q difference norm ≤q error on this periodic lattice. Exact polynomial Gram terms plus rational interval errors certify H norm, F⊥ norm, HF, γV, (p−γ)V and residual norm; if V or H cannot be declared nonzero, leave γ undecided. No division at degeneracy.

A finite-prefix projected norm or sign cannot establish uniform cumulative control. GLOBAL REGULARITY — OPEN.
