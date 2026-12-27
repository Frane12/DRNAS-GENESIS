# Adaptive full-orientation receiver variation: stronger mixed normalization

Status: PROVED adaptive normalized total variation, stronger weight and explicit arbitrary-AC cutoff cost. OPEN unweighted high derivative/mixed geometry and original I_b. No additional J_E/A or D3. Independent extension of CORE_FULL_ORIENTATION_FIXED_RECEIVER_TOTAL_VARIATION_ENTROPY_R3.md (c5d355ffa134b147bc3943dfada997277052d456).

Raw U=||u||²,Z=||ω||², M=max past Z≥M0>0, fixed orientation regularizer a>0, A_a=I−ωωᵀ/(|ω|²+a), Φ_a=√(|ω|²+a)−√a. Exact convex entropy gives ν∫ D²Φ_a(ω)[∇ω,∇ω] dt≤Z0/(2√a)+∫ Z/√2 dt, since |DΦ·q|≤|S||ω| and ||S||₂=√(Z/2). CORE Hessian domination ||D²A_a[w][v,v]||≤8/√a D²Φ_a[v,v] follows from its exact tensor formula (nn term ≤6/√a, transverse ≤4/√a, mixed ≤√2/√a); independent sharper constant from α_ac also valid. Entropy is a single direct energy-clock consequence, not another dissipative reserve.

Let smooth radial P_K support |k|≤2K, K(t)≥K0>0 AC, T=∇^j P_Kω, j=1,2, B_j=∫T·A_a(full ω) T. Exact Eulerian derivative:
 B_j'=2∫(A_a T):T_t+2∫(A_a T):(u·∇T)+∫T·DA_a[q]T
       +ν∫A_a:Δ(T⊗T)−ν∫T·D²A_a[∇ω,∇ω]T.
Physical orientation uses full unfiltered ω, not only donor direction. Cutoff derivative included in T_t. This is the actual signed coefficient modulation from full PDE.

## Mixed Fourier bounds and improved rate

Put E_K=min(Z,K² U), fixed constants absorb factors 2 from support. By Fourier Bernstein and ω=curl u,
 ||∇^m P_K ω||₂≤C_m K^m sqrt(E_K),
 ||∇^m P_K ω||∞≤C_m K^(m+3/2) sqrt(E_K).
The actual vorticity nonlinear source is curl(u×ω). Projecting and using ||u×ω||₁≤sqrt(UZ) gives ||T_t,NL||₂≤C K^(j+5/2)√(UZ). The velocity stress Fourier bound also gives ≤C K^(j+7/2)U. Taking minimum,
 ||T_t,NL||₂≤C K^(j+5/2)√(U E_K).
Viscous T_t bound ν K^(j+2)√E_K; moving derivative C |K'| K^(j−1)√E_K, from explicit ∂tφ(k/K). In particular no need K≤C M: nonlinear and transport terms in |B_j'|≤C K^(2j+5/2)√U E_K, DA[q] term ≤C √Z K^(2j+3/2) E_K, viscous ≤Cν K^(2j+2)E_K, orientation Hessian term ≤C_a K^(2j+3) E_K ν∫D²Φ_a, moving ≤C|K'| K^(2j−1)E_K. All estimates are of the actual signed derivative after exact coefficient equation. Bounds on derivative magnitude prove total variation, not presumed source sign.

## Stronger moving normalization

Define E_*(t)=min(M(t),U0 K(t)^2)>0, s̃_j=B_j/[E_* K^(2j+3)], stronger than previous M denominator when low band energy scale U0 K²≪M. Since E_K≤E_*, divide all terms above by E_* K^(2j+3):
 NL/transport ≤C(E_K/E_*) √U/K^.5,
 DA[q] ≤C(E_K/E_*) √Z/K^1.5,
 viscosity ≤Cν(E_K/E_*)/K,
 orientation Hessian ≤C_a(E_K/E_*) ν∫D²Φ,
 actual moving term ≤C(E_K/E_*)|K'|/K⁴.
The first four integrate by finite T, K≥K0, energy and single convex entropy budget. Product derivative of normalization adds exact signed B_j derivative of 1/(E_*K^(2j+3)), whose absolute is bounded by
 C(E_K/E_*) K^-3 [|E_*'|/E_*+(2j+3)|K'|/K].
On branch E_*=M≤U0K², term M'/M K^-3≤U0^(3/2) M'/M^(5/2), integrable by actual record history. On branch E_*=U0 K², derivative contributes 2|K'|/K⁴. At equality the AC min chain uses the true branch derivative a.e.; no jump. Remaining K motion requires ∫|K'|/K⁴ finite. Thus
 TV_[0,t] s̃_j ≤ C(fixed initial norms,ν,T,a,K0,actual ∫|K'|/K⁴)
uniformly to finite smooth-prefix endpoint. In particular any CHOSEN nondecreasing K≥K0 makes this motion integral finite even if K grows without bound, by endpoint formula ∫K'/K⁴≤1/(3K0³). This monotonicity is only the defined bookkeeping cutoff, not an assumption on actual modal activity, enstrophy, orientation, or recurrence. For arbitrary nonmonotone AC K retain explicit weighted total motion cost; no assumed cancellation. A sharp moving projection has surface distribution derivative and is not automatically L² differentiable; use smooth cutoff as above.

Alternatively denominator K^(2j+5) alone gives finite TV by E_K≤K²U and same energy/entropy/motion bounds. The min denominator combines this low-energy normalization and record normalization without using unknown positive lower U. Fixed K recovers CORE actual unnormalized TV. This controls bounded or normalized adaptive receiver geometry with full orientation and arbitrary reactivations on one history. It still leaves extra K volume/derivative power in moving normalization, and true high receiver plus signed mixed ∫T_L·A_a T_H in original F_j. Thus no critical I_b or unweighted high source bound. The same convex entropy budget is used once in these estimates, never counted as new D3 damping. GLOBAL REGULARITY — OPEN.
