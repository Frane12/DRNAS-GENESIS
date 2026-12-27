# CORE: actual high-density orthogonal vorticity curvature reverses full Fisher J′ while ratio>8

**DOKAZANO, local:** there are full smooth compact solenoidal R³ NS data with χ>1, Z′>0, Fisher quartic/Hessian ratio >8, and **strict positive centered viscous T_h and positive full signed J′**. This can be done by an arbitrarily small perturbation of a fixed co-located active cusp witness from CORE_COLOCATED_STRETCHING_CUSP_COMPENSATION_R3.md, inside its own high-density core, without remote growing packet, extra energy reservoir, prescribed pressure, or changing the inequality constant. This is a genuine nonlinear vector-polarization issue: orthogonal vorticity curvature can grow while curvature of the scalar density remains bounded.

## 1. Choose fixed genuine active base field and high centered weight region

Take one finite smooth compact co-located witness u from the previous archive with strict χ>1, Z′>0, Fisher ratio>8, and J′<0, viscosity ν>0 and fixed positive regularizer ε. Set ω=curl u,R=|ω|²,Z=∫R, ρ=R/Z, `W_h=log(ρ+ε)+1−∫ρ[log(ρ+ε)+1]`. Since ρ nonconstant, its ρ-weighted mean log is strictly less than its maximum log. Therefore W_h>0 on a nonempty open subset of positive vorticity. This is not a free density assumption; the base is the genuine co-located field.

We may ensure this region lies inside a locally net-growing plateau of the cusp-bearing core. In the previous construction choose the broad transverse φ plateau first, with φ≤1, and y-envelope H≤1 with nonempty plateau. The unamplified scalar shear wδ has nonconstant amplitude and positive L² mass, so its normalized w²-weighted log mean is strictly below log||wδ||∞², uniformly for small δ by bounded convergence (flat cutoffs, wδ→w_0 in L² and L∞). With φ broadened, the extra gδ²φ'² term tends uniformly zero and its weighted log integral/total mass converges to the factorized w²φ² mean. The latter is the w² mean plus nonpositive φ²-weighted logφ² mean. Multiplication by H similarly adds nonpositive H²-weighted mean logH². The same strict gap to log||wδ||∞² thus persists for a sufficiently broad fixed φ. Increasing B amplitude in the previous proof makes the fixed strain-closure vorticity portion negligible in normalized mass and centered log mean (its raw R bounded independently B, mass fraction O(B^-2); even the factor log B contributes o(1)). Raw regularization η=δ³ relative to B² does not destroy this strict gap for sufficiently small δ. Large finite L preserves it by the same centered normalization and profile convergence.

Choose x0 at an interior maximum of |wδ|>0, hence wδ'(x0)=0, and z,y in the interiors of both φ=H=1 plateaus. There the actual finite-L field is exactly the cross-sectional formula, ω=(0,0,−B wδ), so W_h>0 by the gap above. Furthermore local ω·q−ν|∇ω|²=s B² wδ(x0)²>0 (wδ'=0), so there is an open neighborhood inside the same concentration with strict pointwise positive raw enstrophy input and positive centered weight. If only global Y>0 is required, the general maximum argument in the first paragraph is sufficient even without this strengthened plateau choice. No remote reservoir.

## 2. Add orthogonal high-frequency curvature with tiny lower norms

Pick a compact smooth cutoff ζ_0≥0 supported in this open region, not identically zero, and constant unit vector k not parallel to ω on its support (on the plateau one can take k=e_x). Define smooth compact vector field β=ζ_0(k×ω), so k·β=ω·β=0 pointwise exactly. Let K→∞ through positive integers and put
`v_K=curl[K^{-7/2} β(x) sin(K k·x)],quad u_K=u+v_K.`
Every u_K is real smooth compact, exactly divergence-free, no new disconnected support. Write δω_K=curl v_K. Product differentiation yields
`v_K=O(K^{-5/2}),quad ∇v_K=O(K^{-3/2}),quad ∇²v_K=O(K^{-1/2}),`
`δω_K=K^{-3/2}β sin(Kk·x)+O(K^{-5/2}),`
`∇δω_K=O(K^{-1/2}),quad ∇²δω_K=−K^{1/2}β sin(Kk·x) k⊗k+O(K^{-1/2}).`
Here all O bounds uniform on fixed compact support, and a remainder differentiated d times has bound O(K^{-5/2+d}) in the second line. The leading curl-curl sign follows from k×(k×β)=−β and the second derivative of sine, and is immaterial for the square.

The key cancellation is ω·β=0 at *every point*. Hence
`R_K−R=2ω·δω_K+|δω_K|²`
has sup norm O(K^-5/2)+O(K^-3), first derivative o(1), and second derivatives O(K^-1/2)+O(K^-1). In particular R_K→R in C² on fixed compact support. No assumption about sign of neighboring scalar derivatives; this is vector polarization at the level of actual curl.

Consequently U_K,Z_K,A_K,P_K converge to their base values (∇u and ∇ω lower norms converge, support fixed), so χ>1 and Z′>0 persist. If the starting region was pointwise net-growing, its strict input `ω·q−ν|∇ω|²>0` persists by uniform lower derivative convergence. The normalized densities ρ_K→ρ in C² and W_{h,K}→W_h uniformly. At the same fixed ε>0 all regularized Fisher N,D integrands converge uniformly with fixed support, so ratio>8 persists. All these conditions involve actual unforced PDE initial diagnostics.

## 3. Centered high curvature production is now large and POSITIVE

Let the centered viscous T_h contribution be
`V_h[u_K]=(2ν²/Z_K)∫ W_{h,K} |
abla²ω_K|².`
The leading K^1/2 Hessian increment above has square K|β|² sin²(Kk·x) because |k|=1; cross term with fixed base Hessian is O(K^1/2) in L¹, and all other remainders subleading. By weak averaging of sin²→1/2 on smooth compact weights and uniform W_{h,K}→W_h:
`lim_{K→∞} V_h[u_K]/K = (ν²/Z)∫W_h |β|² >0.`
This term is positive precisely in higher normalized density where the weight is above its mean. It is not a positive-density-scalar Fisher source: the parallel scalar second derivative has canceled while orthogonal vector curvature has become large.

All other terms of the exact signed J′ identity remain bounded:
* q=Sω and ∇q depend on ∇u,∇²u,ω,∇ω, uniformly bounded.
* ∇ω:∇q and ∇ω:(∇ω A_mat) likewise bounded with compact support.
* The mixed pressure-viscous F divergence is `H_pω+2ν Σ (∂j∂ℓ u_i)(∂ℓ ω_j)` exactly by divω=0; it uses only the bounded derivatives above, not uncontracted Hessω.
* The actual pressure is uniquely determined up to constant by −Δp_K=tr(A_mat,K²); RHS uniformly bounded in L² since ∇u_K bounded with fixed support. Fourier Riesz products give ||H_{p,K}||₂ bounded on R³, and the weighted ω⊗ω pressure pairing bounded by Hölder (weights uniform because ε fixed). No L∞ projection, no zero-frequency gap, no prescribed pressure.
* k̄,C and 2∫g²/(ρ+ε) bounded by lower norms and fixed ε. Fisher strain bounded by C¹ density convergence, final negative Hess-log square bounded by C² density convergence.
Thus
`J′[u_K]/K → (ν²/Z)∫W_h |β|²>0.`
Choose sufficiently large finite K so both V_h>0 and full J′>0 while every original strict active condition (χ>1, Z′>0, ratio>8) holds. This is genuinely opposite to the previous unperturbed negative J′ example on a co-located active field. The operation retains divergence-free support and pressure compatibility through exact full NS equations; subsequent true smooth local NS evolution from u_K exists, and all fixed ε diagnostics with strict margins retain their signs for some data-dependent positive time. No claim persists through a K-independent interval.

## 4. Scope and physical implication

The centered viscous T term is an intrinsic *signed* vector-curvature redistribution. It may suppress a low-amplitude scalar cusp, as in the log-squared negative example, but it can feed higher-than-average density when rapidly varying vorticity is predominantly orthogonally polarized; scalar density Hessian does not detect this leading curvature. A universal instantaneous compensation sign is therefore false, even jointly with the actual Fisher ratio violation, positive excess and growing enstrophy, and inside the same contiguous concentration. This does not resolve cumulative evolution: the high-frequency perturbation has tiny lower stores and may dissipate very quickly, and these are different initial data, not infinitely repeated events of one fixed NS path. No global proof/counterproof or new dissipation debit. J_E/A and ¾D3 untouched.
