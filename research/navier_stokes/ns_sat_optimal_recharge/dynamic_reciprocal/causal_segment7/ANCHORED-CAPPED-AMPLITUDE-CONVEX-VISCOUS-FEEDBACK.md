# Exact convexity of physical velocity amplitude, including fixed soft cap
Actual positive-excess amplitude viscosity is nonpositive under common spatial integration and has uniformly finite real dissipation on the specified high amplitude sector. This extends the homogeneous amplitude theorem to the fixed soft cap used in axial diagnostics. It is not weighted by critical q² and is not a D3 credit.

## 1. Fixed-direction homogeneous and capped amplitude convexity
For fixed unit n let f_n(v)=nᵀ Dh(v)n. Full h(v)=|v|v gives f_n=r+(n·v)²/r, r=|v|. The function is positively 1-homogeneous, radial Hessian null/cross zero. For a tangent a⊥v, t=n·v/r, Hessian is [(1−t²)|a|²+2(n·a)²]/r≥0. Continuous positive even extension at v=0 proves convexity along all lines (already known homogeneous result).

For actual fixed cap c>0, h_c(v)=e(r)v with e(r)=r²/(r+c). Then f_n(v)=e(r)+g(r)t², g=r e'. For direction x ξ+a with ξ=v/r and a⊥ξ, m=n·a, exact second derivative uses r'=x, r''=|a|²/r, t'=m/r, t''=−(2xm+t|a|²)/r²:
D² f_n(v)[xξ+a]^2
=[e''(1+2t²)+r e'''t²]x² +4t e'' x m
+[(1−t²)e'/r+t²e'']|a|²+2 e' m²/r.
Here e'=r(r+2c)/(r+c)², e''=2c²/(r+c)^3>0, e'''=−6c²/(r+c)^4. All tangent directions perpendicular to projected n have positive coefficient. For the remaining radial/projected-n tangent plane, put x0=r/c≥0, s=t²∈[0,1], β=(2−x0)/(1+x0), C=3(x0+2)(x0+1)/2. Divide matrix entries by positive e''. Radial diagonal is 1+βs>0; tangent diagonal s+C(1−s)>0; offdiagonal 2t sqrt(1−s). Determinant equals
D(s)=(1+βs)[s+C(1−s)]−4s(1−s).
With y=1−s, this is a quadratic whose constant is 3/(1+x0)>0, linear coefficient x0[9/2+6/(1+x0)]≥0, quadratic coefficient 4−β(C−1). If quadratic coefficient nonnegative, minimum on y∈[0,1] at y=0. If negative, quadratic is concave and minimum is at an endpoint, D(1)=3/(1+x0), D(0)=C>0 (here arguments in s). Thus Hessian positive semidefinite for every r>0 and direction. At r=0, f_n(v)=c^-1(|v|²+2(n·v)²)+O(|v|³), inverse-direction issue absent; continuous C¹ extension with derivative zero and convex along lines through zero. This proves convexity of the actual fixed-cap directional Jacobian, not an assumed sign from positive semidefiniteness alone.

The derivative of f_n in v is uniformly bounded (e'≤1, r e'' bounded; full homogeneous also bounded), and f_n is comparable to e(r) with fixed ratios. For both actual maps, define W_n=(κ+3)∫₀¹ f_n((1−θ)V+θ U)dθ. At fixed n this is a convex function of full endpoints (U,V) by the chord integral. On high amplitude W_n≤Cw and orientation derivative ≤C W_n as proved in previous note. All estimates retain full 3D endpoints; exact axial case only specializes B=W_n q². Moving cap c(t) would have an extra explicit derivative; no claim for it here.

## 2. Actual integrated viscous amplitude sign, including threshold boundary
For fixed y, n is constant under common X translation, though material Dn is accounted separately. Let high threshold L_j=L_*s_j^-δ Q^(1/2), E_j=(W_n−L_j)_+, same actual high selector. E_j is convex in (U,V) at fixed n,t as composition of convex W_n and convex nondecreasing positive part. With actual endpoint viscosity νΔU,νΔV and fixed n, exact common-translation chain rule (smooth convex approximation of threshold) gives
1_{W_n>L_j} D_ν W_n = ν Δ_X E_j −ν Σ_i Hess_{U,V} E_j[(∂_i U,∂_i V),(∂_i U,∂_i V)].
Threshold boundary curvature contributes nonnegative Hessian measure, with negative displayed sign; do not discard it as zero. After integration in X with the original radial shell kernel and shell-only exterior selector ζ_j (no X-dependent selector multiplying integration by parts), divergence term vanishes. E_j∈L1 (high threshold gives E_j≤C W_n²/L_j); integration cutoffs in X and smooth convex approximation justify the bound or use distributional convex chain rule. Thus the integrated actual viscous amplitude contribution is nonpositive, including true crossing boundary. This is ν times a different convex endpoint Hessian, NOT a new D3 debit or common-square allocation in critical B-weighted master.

## 3. Uniform total actual high-amplitude viscous response
At fixed y, high active set W_n≥L_j has X-measure ≤CE/L_j². Uniform endpoint derivative of f_n gives
∫_X 1_high |D_p W_n|≤C√E ||∇p||₂/L_j
≤C s_j^δ √E Z^(3/4) a_clock^(1/4)
by actual pressure Poisson L² bound Z^.75 A2^.25, a_clock=A2/M², and L_j∼s^-δQ^.5. Orientation rate contribution is bounded by
∫1_high C W_n |Dn|≤ C ||W_n 1_high||₂√Z ≤ C L_j^-1/2 E^(3/8) Z^(7/8),
since W_n³ integral ≤C E^.75 Z^.75. Same estimate for radial flux of E_j with |b| in place of |Dn|. Shell coefficients summable, time by ∫Z and ∫a_clock. Endpoint ∫ E_j≤CE/L_j, original exterior ζ derivative TV≤1. Threshold derivative cost
∫ |L_j'| 1_high ≤C E |L_j'|/L_j²
also finite shell sum via monotone record Q and reciprocal L_j boundary.

Apply exact material transport identity of ∫ζK E_j as in prior amplitude clock. Pressure and orientation terms have uniformly finite absolute action; threshold, radial boundary, exterior selector and endpoints likewise. Hence the remaining integrated viscous contribution has uniformly bounded two-sided time-prefix integral. Since it is nonpositive by convexity after common X integration, its full nonnegative magnitude is finite, without an assumed sign of pressure, compression or time evolution. This is a genuine physical amplitude viscous dissipation law on the actual high-excess amplitude of both homogeneous and fixed capped maps.

No claim for weighting this law by critical q², B or arbitrary X-dependent active masks: those produce additional cross gradients and signed boundary terms, and the actual critical source still contains endpoint/covariance from previous note. No motion of cap c included. No second dissipative allocation in master; ¾D3 whole. Full R_rem and global regularity still open.