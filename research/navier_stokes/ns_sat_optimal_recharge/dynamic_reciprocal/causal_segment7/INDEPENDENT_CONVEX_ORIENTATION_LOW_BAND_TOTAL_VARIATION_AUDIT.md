# Independent convex orientation entropy and adaptive low-band total variation audit

## DOKAZANO: exact tensor-Hessian comparison

Let a>0, R=|ω|²+a, A_a=I−ω⊗ω/R, Φ_a=√R−√a. Then 0≤A_a≤I in operator order, Φ_a≥0, Φ_a≤|ω|²/(2√a), Φ_a≤|ω|. For v∈R³,
  D²Φ_a[v,v]=|v|²/√R−(ω·v)²/R^(3/2) ≥0.
For ω=re, |e|=1, put v=te+w, w⊥e. The exact second derivative of ωωᵀ/R has ee coefficient 2a(a−3r²)t²/R³−2r²|w|²/R², mixed tensor coefficient 2t(a−r²)/R² multiplying (e⊗w+w⊗e), and perpendicular tensor 2w⊗w/R. (D²A has the opposite sign.) Put X=√a t/R^(3/4), Y=|w|/R^(1/4), so D²Φ=X²+Y². The elementary inequality |1−3z|/(1+z)^(3/2)≤1 for z≥0 follows by squaring: (1+z)³−(1−3z)²=z(z−3)²≥0. Triangle bounds for the three tensor parts, using Frobenius norm √2|w| of e⊗w+w⊗e, give
  √a |D²A_a[v,v]|_F ≤ 2X²+4Y²+2√2|XY| ≤ (3+√3)(X²+Y²).
Thus the proposed factor 8 is safe; the independently verified smaller factor 3+√3 is also valid. At ω=0 directly the ratio is 2/√a, or use continuity. No singular orientation division survives in the estimate. Also for q=Sω,
  DA_a[q]=−(q⊗ω+ω⊗q)/R+2(ω·q)ω⊗ω/R²,
  |DA_a[q]|_F≤4|S|_F.

## DOKAZANO: cumulative convex entropy of the actual vorticity

On every smooth strong finite-energy NS prefix use raw U=||u||², Z=||ω||², E=U/2, q=Sω; ∂_tω+u·∇ω=q+νΔω. The exact chain equation is
  (∂_t+u·∇−νΔ)Φ_a = DΦ_a·q−νΣ_l D²Φ_a[∂_lω,∂_lω].
Since |DΦ_a·q|≤|S||ω|, its spatial integral is bounded by ||S||||ω||=Z/√2 (solenoidal gradient identity ||S||²=Z/2). Initial and every compact-prefix mass ∫Φ_a is finite by Φ_a≤|ω|²/(2√a). To justify the whole-space balance, use smooth spatial cutoffs: advection flux |u|Φ_a is L¹ by Φ_a≤|ω| and u,ω∈L²; diffusion cutoff terms vanish using Φ_a∈L¹. On compact strong prefixes D²Φ_a is bounded by 1/√a and the higher norm needed for the unweighted gradient integral exists; passage to the whole lifespan then follows by monotone convergence of the nonnegative dissipation. Hence
  ν∫_0^t ∫ Σ_l D²Φ_a[∂_lω,∂_lω] ≤ Z0/(2√a)+ (1/√2)∫_0^t Z
  ≤ Z0/(2√a)+U0/(2√2 ν).
This is a diagnostic consequence of the actual chain and finite ordinary energy budget; it does not debit an already allocated J_E/A or ¾D3 term a second time. No terminal regularity, bounded future Z or smallness of ω is assumed. The parameter a is fixed positive; the displayed bound is not uniform as a→0.

## DOKAZANO: exact low-band transport, pressure-free vorticity evolution and moving mask

Choose explicitly a smooth radial Fourier multiplier ρ(k/K), |ρ|≤1 supported in |k|≤K, with D_ρ=sup |z·∇ρ(z)| finite. For any multi-index of length j≥0 let T=∂^j P_K ω and
  F_j=∫ TᵀA_a(ω)T.
All arguments apply componentwise to several derivatives and sum with their actual multiplicity. For positive locally AC K(t) on each strong prefix,
  T_t=∂^j P_K curl(u×ω)+νΔT+K′ ∂_K T.
This uses full nonlinear vorticity, no linearized proxy and no omitted pressure (curl annihilates it). Exact differentiation and incompressibility give
  F_j′=2∫ A_a T·(T_t+u·∇T)+∫ TᵀDA_a[q]T
       +ν∫ A_a:Δ(T⊗T)−ν∫ Tᵀ(Σ_l D²A_a[∂_lω,∂_lω])T.
The transport boundary at infinity vanishes since |u||T|²∈L¹ (T band-limited, u∈L²); diffusion of A has been transferred to the smooth T tensor by integration by parts, and the Hessian is the exact remainder. This is a signed formula before estimates, not an assumption of decreasing F_j.

For unitarily normalized Fourier transform let C_j=(2π)^(-3/2) sqrt(4π/(2j+3)). Direct ball integration and Plancherel show
  ||T||₂≤K^j√Z,  ||T||₂≤K^(j+1)√U,  ||T||∞≤C_j K^(j+3/2)√Z,
  ||∇T||₂≤K||T||₂, ||ΔT||₂≤K²||T||₂,
  ||∂^j P_K curl(u×ω)||₂≤C_(j+1) K^(j+5/2)√(UZ),
  ||∂_K T||₂≤D_ρ K^(j−1)√Z.
The nonlinear bound is obtained from the pointwise Fourier L¹ estimate ||hat(u×ω)||∞≤(2π)^(-3/2)√(UZ), with no pressure projection L∞ assumption. Fixed K therefore yields uniform total variation of F_j on every finite lifespan prefix: alternatively use ||T||₂≤K^(j+1)√U and ||T||∞≤C_(j+1)K^(j+5/2)√U so each physical term is bounded by constants times 1+√Z or the entropy density, whose time integrals are finite. This alternative also makes explicit that the fixed-mode unnormalized F_j bound/variation requires no enstrophy supremum.

## DOKAZANO: normalized adaptive total variation, no upper cutoff-rate requirement

Let M(t)=max_{τ≤t} Z(τ)>0 and K(t)≥K_min>0 be a chosen locally AC adaptive cutoff. Running M is locally AC nondecreasing. Define
  W_j=F_j/[M K^(2j+3)].
Use the exact formula above and keep the denominator derivative as well. With C depending only on j,ρ and the fixed parameter a where indicated:
* Nonlinear T_t term ≤2 C_(j+1) √U/K^(1/2), because ||T||₂≤K^j√Z. This avoids ANY upper cutoff requirement K≤CM (the alternate kinetic norm estimate gives the proposed K^(1/2) U√Z/M).
* Transport ≤2 C_j √U/K^(1/2), using ||u||₂||∇T||₂||T||∞.
* All transferred physical diffusion and linear T_t diffusion together ≤6ν/K, using ||A||op≤1 and Δ(T⊗T)=ΔT⊗T+T⊗ΔT+2Σ∂T⊗∂T.
* DA_a[q] ≤(4 C_j/√2)√Z/K^(3/2).
* Hessian term ≤C_j²(3+√3)/√a times ν∫Σ_l D²Φ_a[∂_lω,∂_lω], because ||T||∞²/[M K^(2j+3)]≤C_j².
* Moving cutoff term ≤2D_ρ |K′|/K⁴.
* Denominator derivative exactly contributes −W_j(M′/M+(2j+3)K′/K); using W_j≤U/(M K), its absolute value is bounded by U[M′/(M²K)+(2j+3)|K′|/(M K²)].

For a monotone nondecreasing chosen K, the last three potentially moving-weight integrals have exact finite bounds:
  ∫ K′/K⁴ ≤1/(3 K_min³),
  ∫ M′/(M²K) ≤1/(M0 K_min),
  ∫ K′/(M K²) ≤1/(M0 K_min).
All remaining terms have uniform finite integrals on each finite physical horizon from U≤U0, ∫Z≤U0/(2ν), ∫√Z≤sqrt(T U0/(2ν)), and the convex entropy. Therefore TV(W_j;[0,t])≤C(u0,ν,T,j,ρ,a,K_min) uniformly across monotone record cutoffs, independent of future M or maximum K. There is no need to count cutoff transitions. If K is allowed arbitrary nonmonotone AC behavior, the precise extra required quantities from this estimate are ∫|K′|/K⁴ and ∫|K′|/(M K²); no general automatic bound of these follows. M′ term remains finite with just K_min. A sharp characteristic Fourier ball is not automatically locally AC as an L² multiplier path in K; the proof above rigorously uses a smooth multiplier. Sharp moving spheres or BV jumps would require a separately justified signed boundary/jump ledger rather than replacing ∂_K ρ by a finite function.

## OTVORENO (scope)

This proves finite total variation of an actual normalized low-band geometric orientation storage and independently finite fixed-band unnormalized variation. It does not bound the full-band unweighted orientation production, the unresolved F2 or the original alpha/H^-1 source. Moving cutoff normalization cannot be removed without a further matching estimate. No new J_E/A, no extra D3 debit, no assumption of positive terminal U, bounded K_rec, bounded Z or mandatory preokret. GLOBAL REGULARITY — OPEN.
