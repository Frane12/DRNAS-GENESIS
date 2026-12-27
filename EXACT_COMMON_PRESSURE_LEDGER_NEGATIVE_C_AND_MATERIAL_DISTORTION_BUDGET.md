# Common pressure commutator, negative-C signed allocation, and finite material distortion cost

Status: PROVED exact signed identities, one conditional signed projected-block selector, and genuine finite cumulative material distortion bound from the energy identity. OPEN uniform cumulative pressure estimate and global regularity. No new J_E/A, no new D3 expenditure.

Keep raw U=||u||²,Z=||ω||²,A=||∇ω||², c=Z/U, K=UA/Z²,r=UZ/ν⁴, d0=U²/(2ν²Z³), d_H=cd0, s=log(U0/U), χ=UY/(ν Z²). Here A for scalar palinstrophy is distinguished from matrix velocity derivative by writing A_mat=∇u when needed. G=∇L^(-1)ω, q=Sω, G_q=∇L^(-1)q, H=G_q−p_m G, p_m=C/U, C=<L^(-1)ω,q>, x=C/(νZ), y=(-x)_+, η=d_H||H||². All inner products real. F_tensor=∇p⊗ω+2νΣ∂u⊗∂ω. Previous exact material commutator note supplies Q row-gradient projection, J_c=2<GS,G_q>, M=D_tS−A_mat S−S A_matᵀ and signed derivative decomposition.

## Correct cumulative weight and actual transfer

Define ℐ=d_H J_c. Since J_c=2<GS,H>−2p_m C and 2d_H p_m C=x², the actual normalized mean forcing J2=2d_H<GS,H>=ℐ+x². With J1=d_H<F_tensor,G>, mean law is
 x_s+χx=η−x²/2−π+J1+J2
       =η+x²/2−π+J1+ℐ,
 π=K+χ.
Meanwhile ℐ_s+(1+2χ)ℐ=(d0/(2ν))J_c', because (d_H)'/d_H=−2νc−4Y/Z and ds/dt=2νc. Decompose J_c'=P_comm+V_comm+D_geom with exact signed terms from the previous note. For any AC weight a(s) on a smooth prefix,
 ∫ a (d0/(2ν))P_comm ds
 =[aℐ]−∫a_sℐ ds+∫a(1+2χ)ℐ ds−∫a(d0/(2ν))(V_comm+D_geom)ds.
This is the actual signed time integration, including endpoints, and it is not an inequality with nonnegative ℐ. The earlier alpha ledger requires ξJ2, not J_c' alone. Controlling one differentiated pressure contribution does not close ξ(J1+J2) without the rest and the correct changing weights.

Pressure is already combined exactly:
 P_comm=−2<G H_p,G_q>+2<Q(GS),∇p⊗ω>
       =−2∫p{Σ_jk ∂j∂k[(GᵀG_q)_jk]+Σ_i ∂i[(Q(GS)ω)_i]}dx,
 p=L^(-1)tr(A_mat²) (up to gauge). The two terms share the same pressure, not two independent clocks. No sign has been established for their sum. The exact weighted integral above retains both without discarding pressure transport or derivatives of its actual prefactors.

## A genuine signed projected block on negative C

Before using the alternative geometric regrouping of the inverse second commutator, split G_q=p_m G+H in the projected product. On p_m<0, put T=Q(GS), B=QF_tensor+4Q(HS). The exact combination of the projected geometric terms with the actual F_tensor force is
 8<T,Q(G_q S)>+2<T,F_tensor>
 =−8|p_m| ||T||²+2<T,B>
 =−8|p_m| ||T−B/(8|p_m|)||²+||B||²/(8|p_m|).
This is a common signed geometric reaction and shared pressure/mixed force, not new physical viscosity. In particular on the exact selector <T,B>≤4|p_m| ||T||², the whole block is nonpositive without absolute estimates. Under <T,B>≤2|p_m| ||T||² it retains −4|p_m|||T||². At p_m=0 do not divide; keep original polynomial form. The adverse prior y>6 mask is separated safely from zero. The Hessian/pressure part 2<G M,G_q>, <q,B1q>, and actual viscosity still require signed control. Do not simultaneously spend the equivalent previously regrouped 2<G A_matᵀ,G_q A_matᵀ>−8<Q⊥(GS),Q⊥(G_q S)> as separate damping. Neither this selector nor its complement imposes a return in time.

For comparison only, not a paid new estimate, standard GN and Riesz bounds on a smooth prefix give ||G||₆≲Z^(1/2), ||G_q||₂≲Z^(3/4)A^(1/4), ||G_q||₆≲Z^(1/4)A^(3/4), hence ||G_q||₃≲Z^(1/2)A^(1/2). Also ||H_p||₂≲Z^(1/4)A^(3/4), ||T||₂≲Z^(3/4)A^(1/4), ||∇p⊗ω||₂≲Z^(1/2)A. Thus |P_comm|≲(ZA)^(5/4), with normalized scale (d0/(2ν))|P_comm|≲r^(3/4)K^(5/4). The Hessian branch alone can use actual L=d_H||G_q||² and ζ+π²/2=d0||q||² to sharpen this to ≲r^(1/2)K^(3/4)[L(ζ+π²/2)]^(1/4). These are dimensional diagnostics, not uniform cumulative bounds; known finite energy gives no integral of these normalized products. They may only be used on genuinely controlled selectors, not to discard the signed combined kernel.

## Exact relative material metric and finite cumulative distortion

Let X(a,t) be the actual material flow on each smooth finite prefix, F(t,t0)=∇X_{t0→t} evaluated along the same trajectory, and metric m=F^(-1)F^(-T). Volume preservation det F=1. Exact composition F(t₂,t₀)=F(t₂,t₁) F(t₁,t₀), with both factors evaluated on the correct trajectory. Thus metrics of successive relative intervals are related by congruence, not by naive additive replacement or resetting strain history; explicitly m_20=F_10^(-1) m_21 F_10^(-T).

For any unit e let n=F e/|F e|; d/dt log|F e|=nᵀS(X,t)n. Therefore each relative interval has
 log κ(F(t1,t0))≤∫t0^t1 g(X(a,t),t)dt,
 g=λ_max(S)−λ_min(S)≥0.
For any finite or countable pairwise disjoint family of intervals on the same trajectory the sum of these relative log condition numbers is bounded by the same integral ∫₀ᵀg(X,t)dt (including incomplete intervals). Because g²≤2|S|² and ||S||²=Z/2 for decaying solenoidal fields, Cauchy and volume preservation imply
 ∫da [∫₀ᵀg(X(a,t),t)dt]² ≤T∫₀ᵀZdt≤TU0/(2ν).
In particular measure{a: cumulative relative distortion≥Λ}≤TU0/(2νΛ²). This bound is uniform in the number of disjoint episodes, also if the partition depends measurably on a. It uses only the existing energy integral, not a new dissipative debit.

More precisely the relative metric speed has exact invariant norm. From m'=−2F^(-1)SF^(-T), let O=m^(-1/2)F^(-1), orthogonal since O Oᵀ=I. Then
 ||m^(-1/2)m' m^(-1/2)||_F² =4||S(X,t)||_F².
For any relative interval define length ℓ_i as the integral of this nonnegative speed (Frobenius norm). By Cauchy, ℓ_i²/(duration_i)≤∫_i 4|S(X,t)|²dt. Summing disjoint intervals and integrating labels yields ≤4∫||S||²dt=2∫Zdt≤U0/ν, irrespective of how many intervals and of their relative starting metrics. No positivity assumption on pressure, compression, expansion or metric derivatives enters.

On a hypothetical maximal time T*<∞, assume the usual smooth prefix flow exists on every compact subinterval; consistent flow maps on overlaps preserve volume. Tonelli and energy identity give
 ∫da∫₀^{T*}(|u(X,t)|²+|A_mat(X,t)|²)dt
 =∫₀^{T*}(U+Z)dt≤T*U0+U0/(2ν).
Hence for a.e. initial material label both integrals finite. Finite T* and Cauchy imply ∫|u(X,t)|dt and ∫|A_mat(X,t)|dt finite. X(t) is Cauchy along such labels. Also F'=A_mat F, (F^(-1))'=−F^(-1)A_mat; Gronwall in that individual label gives finite F and F^(-1) norms, and their derivatives integrable there, so they have finite terminal limits. Their products remain identity and terminal determinant is exactly one by continuity. This is a.e. terminal flow/metric compatibility, not a uniform deformation bound over labels. A singular concentration can live in exceptional or shrinking sets; no bound follows for inverse metric in L∞ or for the pressure kernel weighted by concentration. The metric speed controls log distortion in L² of labels, not its exponential or the full inverse operator. Thus it cannot yet supply uniform cumulative P_comm or original alpha closure.

NEMESIS may track relative metric length and the actual pressure ledger, normalized ℐ endpoint change, and each signed projected block along identical states. A finite set of trajectories is numerical evidence only. GLOBAL REGULARITY — OPEN.
