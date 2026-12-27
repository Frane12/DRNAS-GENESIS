# DRNAS — adaptive no-C4 signed numerator: H¹-leading perturbation and shared Bessel envelope
26 Dec 2026. **Exact local a posteriori estimates and partial source-only R³ sector, not proof of global regularity.** User asks rank actual quadrature-width sources, avoid artificial interval overestimation, preserve same fluid and all history. 
U=2E, Z=||∇u||², A=||Lu||², B=||∇Lu||²; L=−Δ; N=−𝓟(u·∇u); P=<N,Lu>, G_A=<N,L²u>. Γ=2[(UA−Z²)G_A−(UB−ZA)P] exact; viscosity row cancels. Full original J_E/A and ¾D3 untouched.

## 1. Treat the linear error on the exact polynomial center in H¹, not pointwise ∇e
Let u=v+e where v is actual smooth polynomial center, e true solution minus that center (including rigorous thermal remainder and ALL prior carry). X=||∇e||₂, Y=||Δe||₂, W=||∇Δe||₂, D_e=||∇e||∞. M1=||Dv||∞, M2=||D²v||∞ are tensor Frobenius bounds; use center Z_v,A_v,B_v in same Plancherel convention. All bounds true on certified slab. On normalized periodic torus D_e≤13√(YW) from exact lattice count, with zero mode handled; no torus minimum frequency or L∞ projection used for R³, where a continuous Fourier split gives an analogous homogeneous interpolation estimate. 
Define exact trilinear
T(a,b,c)=∫ Δa_i [2∂_jb_k∂_{jk}c_i+Δc_k ∂_kb_i] dx.
For solenoidal u, G_A(u)=−T(u,u,u) by full Leray orthogonality and cancellation of u·∇Δu. General |T(a,b,c)|≤3||Δa||₂||Db||∞||Δc||₂. The formerly used telescoping difference was safe but gave a leading D_e A_u error large relative to X.

Expand all seven nonzero error terms before estimates:
linear T(e,v,v)+T(v,e,v)+T(v,v,e);
quadratic T(e,e,v)+T(e,v,e)+T(v,e,e);
cubic T(e,e,e).
First term: integrate Δe by parts onto B_k(v)=2∂_j v_l∂_{jl}v_k+Δv_l∂_l v_k. Product rule and exact L² derivative norms give
 |T(e,v,v)|≤X||DB(v)||₂≤X(3 M1√B_v+3 M2√A_v).
Second term: derivative on e already order 1; Frobenius tensor C_jk=2Σ_iΔv_i∂_{jk}v_i+Δv_j Δv_k. Hence
 |T(v,e,v)|≤(2+√3)M2√A_v X
using ||Δv||∞≤√3 M2. Third: integrate one derivative from D²e and Δe onto smooth v. Exact coefficient pairing ∂_j e_k is
 −2Σ_l∂_l(Δv_k ∂_l v_j)−∂_jΣ_i(Δv_i∂_k v_i).
Thus |T(v,v,e)|≤X[3M1√B_v+(1+2√3)M2√A_v].
Sum linear ≤X[6M1√B_v+(6+3√3)M2√A_v]≤X(6M1√B_v+12M2√A_v), using √3<2. All terms linear in e are now carried at H¹, not H³. Can improve further by computing the single actual combined linear coefficient tensor and taking its norm once rather than triangle. 
Mixed terms |T(e,e,v)|≤(2+√3)M2 X Y, |T(v,e,e)|≤3√3 M2 X Y, |T(e,v,e)|≤3 M1 Y² (each uses exact ||D²e||₂=Y). Cubic |T(e,e,e)|≤3 Y² D_e. Since 2+4√3<9 (√3<7/4), the exact sufficient bound is
 **|G_A(u)−G_A(v)|≤ X(6 M1√B_v+12 M2√A_v)+9 M2 X Y+3 M1 Y²+3 Y² D_e.**
No actual C4. M1, M2 are center derivatives, not a bound on true velocity gradient.
 
For P=∫ ωᵀ S ω, S=sym∇u, expand cubic. ||ω_e||₂=X, ||S_e||₂≤X, ||ω_v||∞≤√2 M1, ||S_v||∞≤M1. Linear pair of ω_e terms ≤2M1√Z_v X and S_e term ≤√2 M1√Z_v X. Quadratic ω_e² S_v≤M1 X² and 2 mixed ω_v ω_e S_e≤2√2 M1 X². Cubic≤D_e X². Hence 
 **|P(u)−P(v)|≤4M1√Z_v X+4M1 X²+D_e X².**
All constants rounded up rational with exact inequalities; ∇e pointwise enters only cubic remainder. Independent continuum agent checked all six mixed/linear constants (see follow-on report). Use the intersection with old proven bounds; no assumption the new one uniformly wins or ensures sign. Center M2 must be certified from actual stored polynomials/metadata; if missing, obtain exact coefficient bound, no invented M2.

## 2. Joint error in numerator before interval division
Let G=UA−Z², F=UB−ZA, Q=Γ/2=G G_A−F P. Exact expansion at the center:
δQ=G_v δG_A+G_{A,v} δG−F_v δP−P_v δF+δG δG_A−δF δP.
The linear part of this expansion is a single known functional of e. Moment linear variations δU=2<v,e>, δZ=2<∇v,∇e>, δA=2<Lv,Le>, δB=2<∇Lv,∇Le>. Compute the linear coefficients with shared v before taking a dual norm where exact Fourier center known. For signed B cross term on a finite center support with |k|≤K_c, 
 |<∇Lv,∇Le>|=|<∇L²v,∇e>|≤K_c²√B_v X.
This uses **finite center support only**, no upper bound on true fourth derivative and no positive minimal wave number on R³. True B quadratic remainder is W², not discarded. For general H¹ inhomogeneous bound use full ||e||H¹ and dual weights (1+λ)^−1, no inverse at zero. Shared Q linear functional can combine exact center coefficients of P,GA and moments before Cauchy; remaining quadratic/cubic cross products use proven error intervals and actual shared center values. This is a proposed further computational tightening (not executed yet), distinct from the proved bound §1. 
Adaptive polynomial enclosure: exact Bernstein coefficients of center p(s) on [a,b] via q(t)=p(a+(b−a)t), degree d, b_k=Σ_{j≤k}q_j binom(k,j)/binom(d,j). Convex hull is rational valid; subdivide only large-width slabs and intersect with prior proved interval. Splitting alone cannot reduce inherited state-error contribution; separate actual error and polynomial variation.

## 3. Shared physical projector ellipse on R³: new fresh source-only sector
w=∇u, r=∇(Lu−mu), n=∇N, m=A/Z. Exactly w⊥r, ||w||²=Z, ||r||²=AV, P=<n,w>. Let F_N=||n||₂, C_N=<n,r>/A. Orthogonal projection/Bessel gives
 |C_N|≤√(V/A)√(F_N²−P²/Z).
Then true common source (not isolated S_o) satisfies
 (G_A/A)_+ = (P/Z+C_N)_+ ≤ [P/Z+√(V/A)√(F_N²−P²/Z)]_+.
Keeps actual P sign and joint projection cost; no double absolute bound. If F_N=0, P=C_N=0; if V=0, C_N=0; no divide by either. On R³ use only L² Leray, F_N upper via existing differentiated product Sobolev, no C4 or L∞ projection. For α_p=P/(√Z F_N) when F_N>0, previous covariance estimate B_C can be multiplied by √(1−α_p²), using actual α_p with its certified bounds. This can be much smaller when n approaches saturation in the energy leg, and negative P can cancel the other. On fresh Ω_K={2EA/M²>1}, if shared upper ≤ C τ′ z(1+H)/X_rec or L τ′H(v_s+1+γ)/X_rec (dimensionless variables as old ledger, distinguish X_rec=M/Z0 from H¹ error X, v_s=V/m from center v), integrate via proven weighted clocks; real unweighted positive-source cost finite on that selected fresh sector. E.g. near gate z≥z*,H≤L/X_rec,δ≤L/√X_rec, covariance leg controlled by condition v_s(1+√(1+v_s))(1−α_p²)≤C/√X_rec even if v_s large. No assumed saturation and no full coverage. CORE independent derivation; scalar clock-only model remains compatible with α_p² small and adverse net (not actual NS), so Bessel alone is not general resolution.

## 4. Width ledger objective and live audit scope
On each actual rate slab [l,u], take active mask interval, inactive[0,0], or unknown hull [min(l,0),max(u,0)]. Exact signed quadrature width h(U−L) is additive across disjoint slabs; rank by this actual contribution (not by physically largest signed values). Positive width h(max(U,0)−max(L,0)), negative magnitude width h(max(−L,0)−max(−U,0)); their sum equals signed width, not independent simultaneous extrema. Subdivide only actual same history and intersect child with original parent, no mask fiction. Signed G_A/A−ν(B/A+c) deducts single true normalized cost B/A+c=J_E/A+slack+2c; don't spend J_E/A a second time. 
Live status 15:06: first1444 signed reconstructed, 557 positive,887 undecided; next lane accepted only 191 .1444→.1635 due wall guard; all191 undecided, no negative. Segment21 remaining30 gap separately continued from actual stored hash, no duplicate; later [22,26),[26,29),[29,32) running. All prior physical norm chain intact. User asked ranking and adaptive bound; actual exact width ranking pending, both perturbation and dynamic finite-time barrier checks planned. No sign-change claim, no universal proof from periodic. 
