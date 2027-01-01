# One compatible pressure-viscous flux of the full physical response F=Sω
2027-01-01. Same full smooth finite-energy unforced incompressible R³ NS, ν>0. Extends 98149550 and cd5a9000. ¾D₃ untouched. GLOBAL REGULARITY OPEN.

## 1. Conservative vector law and exact signed joint square
Let A_ij=∂_j u_i, S=sym A, F=Sω=Aω (Oω=0), C_ij=Σ_k∂_k u_i ∂_kω_j, H=∇²p, Q=||F||₂².
From (D_t−ν∆)F=−Hω−2νΣ_k(∂_kS)∂_kω and (∂_k O)∂_kω=0, use div ω=div ∂_kω=0:
 Hω=div_row(∇p⊗ω),  Σ_k(∂_k S)∂_kω=div_row C,
where (div_row T)_i=∂_j T_ij. Thus the exact full physical vector equation is
 (D_t−ν∆)F=−div_row T_F,   T_F=∇p⊗ω+2ν C.             (F1)
All three actual components are in this same tensor flux. Integrate F against (F1):
 ½Q'=⟨∇F,T_F⟩−ν||∇F||₂².                            (F2)
The pressure term is equivalent to −∫F·Hω, and the mixed-viscous term to −2ν∫F·Σ∂S∂ω. No independent new sources. Subtracting any spatially constant g(t) from ∇p changes T_F by g⊗ω, whose row divergence is zero; uniform pressure acceleration cannot drive F.

Let P_grad be the true L² orthogonal projection of tensor rows onto gradient vector fields (Fourier each row multiplier kkᵀ/|k|²). Then ∇F lies in its range. Exact completed square
 ½Q' = ||P_grad T_F||₂²/(4ν)
        −ν||∇F−P_grad T_F/(2ν)||₂².                     (F3)
Apply the projection AFTER summing pressure and mixed-viscosity flux; never add their independent maxima or double-charge the existing viscosity. F3 makes precise the compatible, coherently aligned tensor flux needed for growth. In both A/B, cd5a9000 gives along actual s_j
 ∫ [||P_grad T_F||₂²/(4ν(Q+Q_*))
       −ν||∇F−P_grad T_F/(2ν)||₂²/(Q+Q_*)] dt
 ≥ j log 2+(3/2)log(m_*/m_j)−C.
The negative square is genuine, not an extra reserve. This is a necessary lower, not a proved upper of the common compatible flux. Finite upper of the first term (or of its signed difference with the negative square) would exclude an infinite record sequence; no general such estimate proved.

## 2. Full four-zone, three-component balance
Let e_F=|F|²/2. Pointwise (F1) implies
 ∂_t e_F+div(u e_F−ν∇e_F+T_FᵀF)=∇F:T_F−ν|∇F|².
Thus for any actual smooth material/active mask χ,
 d/dt ∫χ e_F=∫χ(∇F:T_F−ν|∇F|²)+∫e_F D_tχ+ν∫e_F∆χ+∫∇χ·T_FᵀF.
The same applies separately to component squares F_i²/2 and matrix cross terms F_iF_j, with T_F rows, or with smooth true 3D frame and its derivative terms. Sum all four masks; flux/recruitment cancel exactly, component resultant is the original law. Projection P_grad in F3 is GLOBAL, cannot assign it independently to four zones unless all cross terms are retained. The physical flux F1 and signed material ledger are local; no disjoint artificial fluid.

## 3. Exact signs: mixed-viscous work is not universally negative
The unprojected mixed source itself has both signs on fully 3D periodic fields with integer real mode amplitudes u=Σ[a_k cos(k·x)+b_k sin(k·x)], each k·a=k·b=0. Normalized periodic averages. Two explicit examples:
| k | positive a | positive b | negative a | negative b |
|---|---|---|---|---|
| (1,0,0) | (0,−2,2) | (0,−2,2) | (0,0,−1) | (0,−2,−2) |
| (0,1,1) | (2,−2,2) | (−2,−2,2) | (2,2,−2) | (4,2,−2) |
| (1,1,1) | (−3,1,2) | (−3,−1,4) | (−1,−1,2) | (−2,−1,3) |
| (0,0,1) | (2,2,0) | (1,−2,0) | (−1,−1,0) | (−2,1,0) |
| (1,−1,0) | (2,2,2) | (−2,−2,2) | (−1,−1,3) | (−1,−1,2) |
| (1,0,1) | (2,−4,−2) | (0,3,0) | (−2,3,2) | (2,−1,−2) |
Exact Gaussian integer Fourier convolution (2û integer, 8F̂ integer, 4Ĉ integer):
 ⟨∇F,C⟩ =4800/32=150 and −10356/32=−323.625 respectively.
 Exact Q=207792/64 and 104368/64, ||∇F||²=921488/64 and 377680/64.
Thus the mixed-viscous part 2ν⟨∇F,C⟩ has both possible signs. In these two actual examples total viscosity in F2 remains negative; do not infer otherwise merely from positive mixed work. The exact Gaussian convolution is independently consistent with 8³ trig quadrature (all Fourier frequencies below alias threshold). Strict signs transfer to compact finite-energy R³ cutoff fields via leading quartic periodic averages, as in f86b8aa3.

## 4. Stronger counterexample: even total viscosity need not decrease Q
This concerns the higher response Q, NOT ordinary E whose viscosity always dissipates. Choose smooth periodic functions f(x),g(x) of disjoint compact supports on the x circle, f nonconstant of zero mean (a bump derivative), g≥0 nonzero. Consider initial periodic solenoidal u=(0,f(x),g(x)sin y), independent of z. Exact F=Aω=(0,f'(x)g(x)cos y,0), initially identically zero by disjoint supports. Under the *linear heat flow used only to construct a witness*, f_t=e^{νt∂xx}f, g_t=e^{νt∂xx}g and third component e^(−νt)g_t sin y. Then F_t=(0,e^(−νt)f_t' g_t cos y,0). At every t>0, g_t>0 by circle heat kernel and f_t' not identically zero by injectivity; hence Q_heat(t)>0 from Q_heat(0)=0. Smooth dependence and mean value theorem give a finite t₀>0 with dQ_heat/dt(t₀)>0. AT THAT SNAPSHOT, as a legal initial condition of true NS, the full instantaneous viscous contribution to ½Q' is positive:
 −ν||∇F||²+2ν⟨∇F,C⟩>0.
Pressure and nonlinear physical terms of the actual NS snapshot still act and can change total Q'; no assertion that the heat path solves NS or that actual total grows.

The strict inequality persists under small smooth nonplanar divergence-free perturbations (e.g. add ε sin z e_x, removing z-invariance). Approximate the smooth periodic field by finitely many solenoidal Fourier modes while retaining strict sign in high Sobolev norm, then use expanding smooth compact curl cutoff of its periodic mean-zero vector potential. Leading normalized quartic integrals (derivatives of u up to order two) converge to positive periodic heat contribution times ∫χ⁴; boundary derivative errors vanish. So a legal smooth compact finite-energy genuine R³ initial field exists with **positive total viscous contribution to this higher response**, despite ordinary kinetic dissipative law. This is why the mixed-viscous geometry cannot be dropped as an always favorable sign. Diffusion can create overlap of previously separated gradients; this is a physical redistribution of spatial structure, not energy creation.

## Status
DOKAZANO exact compatible combined flux and square, true material-zone continuity, both-sign mixed term, existence of strictly positive TOTAL heat contribution in the higher response on legal R³ data. UVJETNO regularity if normalized joint compatible flux admits finite upper; OTVORENO universal bound or permanent renewal at shrinking scales. ¾D₃ untouched.
