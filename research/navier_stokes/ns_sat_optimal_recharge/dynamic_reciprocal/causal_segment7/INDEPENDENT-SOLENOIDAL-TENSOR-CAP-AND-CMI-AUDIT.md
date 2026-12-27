# Independent whole-space tensor source cap, solenoidal Hessian refinement, and CMI endpoint audit

26 Dec 2026. **Exact inequalities and conditional source sectors, no global regularity claim.** Fixed smooth unforced solenoidal Navier–Stokes on R³, ν>0. All moment identities on existing smooth prefixes, no uniform H³ or H⁴ assumption to T*. Use actual G_A=<N,L²u>=<∇N,∇Lu>, N=−𝓟(u·∇u), L=−Δ, Z=||∇u||₂², A=||Lu||₂², B=||∇Lu||₂². Thus A′/2=G_A−νB. Same as 26e415ff…, f3eeb464…, f47c593c…. The pressure is eliminated only by exact global Leray/solenoidal pairing; no pointwise pressure sign or L∞ projection assumed. Preserve entire J_E/A and original ¾D3.

## 1. Exact signed common contraction, original proposed constant validated

Put d=Δu (vector), H_{i,jk}=∂_j∂_k u_i (symmetric in j,k), S=(Du+Duᵀ)/2; tr S=0. Twice applying the product rule to N, using commutation with L, dropping gradient pressure paired with Δu by divergence freedom, and integrating the transported Δu term (u·∇|Δu|²/2) exactly gives

G_A = −∫ [dᵀ S d + 2∑_i d_i S:H_i] dx.

Skew Du vanishes in both contractions because d⊗d and H_i are symmetric. All signs belong to this **same** G_A (not separate estimates for ℓP and S_o). The trace of H_i is d_i; S trace-free removes it. On R³ by Plancherel, ||H||₂²=||Δu||₂²=A, so ||H_i^0||₂² summed over i is 2A/3. Also |(d⊗d)_0|=√(2/3)|d|². Frobenius Cauchy in the combined identity then gives |G_A|≤√6 ||S||∞ A.

With unitary inverse Fourier convention (2π)^−3/2, û solenoidal, |sym(iû⊗k)|_F=|k||û|/√2. Split the Fourier integral at radius R: ||S||∞≤(2π)^−3/2 (1/√2)[√(4πR)√A+√(4π/R)√B]. Choose R=√(B/A), for nonzero A,B, to obtain ||S||∞≤(AB)^(1/4)/π. Thus proposed |G_A|/A≤√6(AB)^(1/4)/π is correct on R³, not from periodic constants.

## 2. Sharper signed contraction from full second-derivative solenoidality

A stronger exact bound follows from enforcing divergence on H, not merely trace on S. Work on the finite real tensor Hilbert space R³⊗Sym² R³ with Frobenius norm. Define trace and divergence-index maps D(H)_i=Σ_j H_{i,jj}, T(H)_k=Σ_i H_{i,ik}. For actual NS Hessian, D H=d and T H=0. Adjoint maps are
(D* a)_{i,jk}=a_i δ_jk,
(T* b)_{i,jk}=(δ_ij b_k+δ_ik b_j)/2.
Their Gram block (in vector-valued components) is
[[DD*,DT*],[TD*,TT*]] = [[3I,I],[I,2I]],
inverse [[2I,−I],[−I,3I]]/5.

The orthogonal minimum-norm Hessian for D H=d,T H=0 is
H_min,i,jk=(2/5)d_i δ_jk−(1/10)(δ_ij d_k+δ_ik d_j).
It has ||H_min||²=2|d|²/5, and H_perp=H−H_min∈ker D∩ker T. Orthogonality gives exact ∫|H_perp|²=3A/5. Since S is trace-free, (d⊗S):H_min=−(1/5)dᵀ S d. Therefore the exact signed identity is now

G_A = −∫ [(3/5)dᵀ S d + 2(d⊗S):H_perp].

No stiffness or viscosity account added; this is algebraic elimination of a shared Hessian trace/divergence contribution with its actual sign. For F=d⊗S, D F=0,T F=S d. Projection F_perp onto ker D∩ker T removes squared norm exactly 3|Sd|²/5, by the inverse Gram block above. Hence
||F_perp||₂² = ∫ |d|²|S|²−(3/5)||Sd||₂² ≤ s² A−(3/5)||Sd||₂², s=||S||∞.
And |∫dᵀ S d|≤√A||Sd||₂. Retaining full common contraction before applying a single upper bound,

|G_A|≤(3/5)√A ||Sd||₂ + 2√(3A/5)√[s² A−(3/5)||Sd||₂²].

For A s²>0 put x=||Sd||₂/(s√A), y=√(3/5)x. The second radicand is nonnegative, so 0≤y≤1. Then
|G_A|/A ≤ s√(3/5)[y+2√(1−y²)] ≤ √3 s.
If A=0 or s=0 the undivided G_A=0, no ratio needed. This is stronger than √6 s and requires only actual Hessian structure; no condition of axial symmetry.

## 3. Sharper whole-space Fourier angular estimate, exact constant

For any real symmetric trace-free 3×3 matrix Q of unit Frobenius norm, Π_n=I−nnᵀ. The standard spherical identities ∫n_i n_j=(4π/3)δ_ij and ∫n_i n_j n_k n_l=(4π/15)(δ_ijδ_kl+δ_ikδ_jl+δ_ilδ_jk) follow from rotation invariance and trace normalization. They give

∫_{S²}|Π_n Q n|² dΩ = (4π/3)|Q|²−(4π/15)[(tr Q)²+2|Q|²]=4π/5.

Since û(k)⊥k, Q:S at x can be evaluated by contraction Π_k Q k with û(k). For any β>0, unitary Fourier Cauchy yields

|Q:S(x)|²
≤ (2π)^−3 (A+β B) ∫ |Π_k Q k|²/(|k|⁴+β|k|⁶) dk
= (2π)^−3 (A+β B) (4π/5)∫₀∞ dr/(1+βr²)
= (A+β B)/(20π√β).

Choose β=A/B; taking supremum over real trace-free symmetric Q gives **||S||∞²≤√(AB)/(10π)**. Since S(x) is a real trace-free tensor this duality is exact. No low-frequency gap or arbitrary Fourier projection norm. By sections 2–3 the stronger bound is

**|G_A|/A ≤ C_T (AB)^(1/4), C_T = √(3/(10π)).**

Intermediate bound √(3/(5π)) also valid if only section 1 contraction used. All Fourier integrals finite on H³; raw C4 is not required. The inequality is pointwise in time, not itself an upper bound on the time integral to a singular threshold.

Independent exact rational regression (c9dddd7c076315e7ba4b2b024e56b552f0406b29): file verify_solenoidal_tensor_source_cap.js. Running the exact BigInt script produced 4096 configurations, 98,304 assertions (angular/traceless/Gram/minimum/projection/slack), all passed. These checks reproduce finite contractions only, not the continuous integration or PDE proof.

## 4. Valid new alternative cap, actual strict projection gain, not proved fresh complete ownership

Use earlier z=Z/M, H=ν⁴A/(M²Z), m=A/Z, v=B/(A m)−1≥0, γ=(Z/(2E))/m, X=M/M0, τ′=M²/ν³. Actual normalized common cap is

B_ten = C_T H^(3/4)√z(1+v)^(1/4), |G_A/A|/τ′ ≤ B_ten.

Use it only as an alternative minimum (not sum) to actual gradient/mixed Bessel, existing signed one-leg and relative caps. On the still unpaid ownership part of Ω={K_rec>1}, sufficient source-only gates:

B_ten ≤ C z(1+H)/X  (finite clock),
or B_ten ≤ L H(v+1+γ)/X  (finite weighted common cost).

The right sides have established integrals uniformly over Ω from f47c593…, e71cf4…, 3c4754…. For the cost gate a simpler sufficient condition is **H(1+v)^3 ≥ (C_T/L)^4 X⁴ z²**, using v+1+γ≥v+1. Hence this tensor cap improves high-v growth of raw envelope (v^(.25) vs v^(.75)); older sufficient high-v cost condition required H v≳X⁴ z². The clock condition can likewise be written H^(3/4)(1+v)^(1/4)/[√z(1+H)]≤C/(C_T X). No division at zero field; no positive minimum wave number. On arbitrary measurable time subsets within either fixed gate the actual common source's unweighted absolute integral is finite by known weighted clocks. This is a genuine sufficient source sector, preserving full J_E/A; frozen thresholds do not assume future behavior. P≤0 is allowed because original signed total considered, no division by P. At any remaining point carry actual F=G_A/A, not upper cap as if exact. If choosing separately net-safe slack owner, use only its actual remaining unspent share c(3−γ) from f47c593…; no use of full viscous B/A plus claim J_E/A still available twice.

Strict actual improvement over both previous projection caps, not just abstract moment comparison:

Take periodic e3-passive 2D3C solenoidal U=(0,sin x,sin y−2 sin x cos y+η cos 2x sin y), η=1/10. Full periodic N=−sin x∂_y U_3 e3, no projection change here. Its shell inner products with U over normalized volume at λ=1,2,5 are −1/2,19/40,1/40 (elementary sine/cosine integration), giving P=.575, G_A=2.025, both positive. Generated λ10 term from sin x cos2x cos y is nonzero and outside U's support. As in 5a4d483…, let χ be real nonnegative Schwartz with compact Fourier support (square of a real bandlimited Schwartz), choose A_periodic=curl L_per^−1 U, define u_b=curl(χ(x/L) A_periodic) for fixed sufficiently large L. Then u_b real solenoidal Schwartz with compact spectral support near original modes. Leading χ(x/L) U plus O(L^-1) envelope derivative contributions give positive P,G_A after volume-normalized local cubic averaging (common ∫χ³ positive). The λ10 band in N(u_b) outside supp û_b is nonzero: its leading raw product χ² times periodic N coefficient has L² norm proportional to L^(3/2), the derivative-envelope errors O(L^(1/2)); Leray multiplier changes by O(L^-1) on the shrunk band away from zero and preserves e3 at center. Fix L large; scale amplitude of u_b if needed so P>νA. Thus initial t=0 lies on actual increasing-record support in Ω and F>0.

Add high-frequency real solenoidal Schwartz packet h_K=K^(-7/2) curl(ψ(x) sin(K x1) e3), ψ fixed nonzero real bandlimited Schwartz, K→∞. Fourier support disjoint from u_b. Its leading amplitude is K^(-5/2)ψ cos(Kx1) in e2 direction (sign irrelevant) and ||D^j h_K||₂, ||D^j h_K||∞=O(K^(j−5/2)), j≤3. Thus U,Z,A of u_b+h_K converge to base values, B~(1/2)||ψ||₂² K→∞. Product rule and L² Leray imply N(u_b+h_K)→N(u_b) in H¹. By the exact local cubic identity of section 1 and h_K→0 in H² and W^(1,∞), G_A→G_A(u_b); P→P(u_b) from L² pairing. Strict positive source and active record persist for large K. The actual gradient residual F_N²−P²/Z remains strictly positive in limit since equality would imply ∇N proportional to ∇u in L², then N proportional to u (both L²), contradicted by nonzero N outside support. The mixed residual ∥W^.5 N∥²−P² M0θ/Dθ likewise remains strictly positive by the generated band outside support; the limit resolvent Gram is nondegenerate. For θ=1/m, mixed Rθ~B/θ because M0θ,M1θ,M2θ,M3θ converge (M3θ≤A/θ), M4θ=(B−M3θ)/θ. Hence the actual positive b_g and b_m both grow as positive constants times √B, whereas tensor upper is O(B^(1/4)). The new cap strictly beats **both projections on actual real R³ initial fields**, not only moment boxes. This does NOT prove strict gain over every earlier actual relative or price/clock ownership gate on the same field: the relative source may already be small, and F itself stays finite. This is not a single-fluid divergent history; all K vary initial data. No claim that the full previously unpaid union strictly shrinks on a specific accepted trajectory absent checking frozen actual thresholds.

Earlier abstract clock-consistency obstruction remains compatible with tensor bound: take Z=M∼(T−t)^−α, 1/2<α<1, A=h0 Z³, B=(1+v)h0² Z⁵ with fixed v>0 and positive h0 small, E′=−νZ and E positive, define G_A from moment ODE. Then
G_A/A=ν(1+v)h0 Z² +(3/2)Z′/Z,
tensor cap=C_T h0^(3/4)(1+v)^(1/4) Z².
Second production term is lower order; for h0<C_T^4/[ν⁴(1+v)^3], tensor upper permits this scalar divergence in unweighted integral while weighted 1/X remains finite. This explicitly shows the new tensor inequality alone does not close the missing unweighted step from finite clocks. The clock model is NOT an actual NS solution and not a counterexample to regularity.

## 5. Conditional exact closing implication and official problem scope

Earlier f47c593… exact signed remainder retaining full J_E/A: if C is union of actual source-only paid Ω owners, U_rem=Ω\C and available full common slack c(3−γ) unspent, the exact integrated K-clamp is
Φ+2log X+2ν∫Ω J_E/A+2ν∫C c(3−γ)=Φ(0)+2∫C G_A/A+2∫U_rem[G_A/A−νc(3−γ)].
A new tensor selector simply enlarges the available ordered *sufficient* caps, with overlap removed. Uniform upper signed primitive on the actual remaining U_rem still **OTVORENO**. No mandatory switch, net dominance, or return assumed. A bound on a stronger source-only integral would suffice as well; weighted bound is not unweighted control. If alternative owner allocation has spent slack, use its remaining share only, no double debit.

Official CMI source: Charles L. Fefferman, [problem statement A, pp. 1–2](https://www.claymath.org/wp-content/uploads/2022/06/navierstokes.pdf). Statement A is on R³ with any ν>0, zero force, all smooth solenoidal data satisfying rapid decay of every derivative (condition (4)); asks for smooth u,p on R³×[0,∞) and uniformly bounded kinetic energy. Our admissible H^s/rapidly decaying setup includes these data; mere smooth L² without derivative integrability is a broader class not required by that statement.

If the actual remaining prefix is uniformly upper bounded along every fixed admissible smooth history up to any finite putative T*, Φ≥0 and full costs≥0 imply bounded log X and hence uniform Z and H¹. A3051f6… and 5a4d483… prove uniform strong lifespan τ=9ν³/(2K0²) for Z≤K0 with same ν, by Galerkin plus compactness and difference-energy uniqueness. Choosing t_j<T* with t_j+τ>T* yields same solution on the overlap by strong uniqueness; interior parabolic smoothing gives smooth solution through T*. No need for pre-existing high-order norm bounds at T*. For smooth rapidly decaying initial u0, local high-Sobolev theory gives all spatial derivatives and time derivatives at t=0, so no initial smoothness gap; positive-time smoothing for each compact interval extends this. Full pressure reconstruction p=Σ_{ij} R_i R_j(u_i u_j) uses Fourier multipliers −k_i k_j/|k|² (arbitrary zero-mode representative in L²). Actual products lie in all H^s locally in time once u smooth with finite spatial Sobolev norms; Riesz multipliers bounded on these spaces give actual smooth p, with time smoothness from differentiated equation and product regularity. This is a gauge choice, no harmonic forcing; Leray equation yields full NS with this pressure. Kinetic energy ≤2E0 for ||u||₂² globally if continuation succeeds. Strong uniqueness here doesn't assert arbitrary weak-solution uniqueness. Thus closing the actual residue for every such u0 would imply statement A, but neither a fixed periodic P4 certificate nor this new cap provides that missing uniform bound.

Original separate geometric stock proof with physical ¾D3 remains unchanged; no identification of these spectral moment source slices with its tagged R_rem. The tensor proof uses no C4 upper, no physical charge, and no numerical hypothesis.
