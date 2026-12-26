# Independent full Duhamel record-deficit audit and necessary terminal energy defect

26 Dec 2026. **DOKAZANO** exact identities and necessary restrictions on actual unforced smooth 3D R³ NS prefixes. **OPEN** no uniform harmonic record margin proved. Preserve J_E/A and ¾D3. Prior migration action 30fb344274a895a9abb3283e704f87a2f6a66858, phase audit f8b00c3d.

Write unitary Fourier F=û, λ=|k|², L_op=−Δ, N=−𝓟(u·∇u), U=||u||²,Z=||∇u||²,A=||L_opu||², M=running max Z, c=Z/U, K=UA/Z²,K_rec=UA/M². ν>0. U′=−2νZ and Nhat has exact convolution with all actual Leray projections. μ_M=M′/M≥0, L=log(M/Z₀). Nonzero data on each smooth prefix; separate zero solution.

## 1. Signed Duhamel telescope including moving multiplier

For any bounded real differentiable spectral multiplier w(t,k) with the integrabilities needed below (first use smooth bounded cutoffs), exact product differentiation:
```
d/dt ∫w|F|² = ∫ w_t |F|²+2 Re∫w conj(F)·Nhat−2ν∫λ w|F|².
```
For fixed terminal t=b, apply to e^(-2νλ(b-s))w(s,k) so that heat and derivative cancel:
```
∫ w_b |F_b|² −∫ e^(-2νλ(b-a)) w_a |F_a|²
 =∫_a^b∫ e^(-2νλ(b-s)) [w_s |F_s|²+2w Re(conj(F_s)·Nhat_s)] dk ds.
```
This is the actual full signed nonlinear source, not a reconstruction from independent snapshots. Moving band derivatives are genuine transfers and may not be omitted. For normalized ρ=|F|²/U one may divide the endpoint identity by U_b, replacing the heat kernel by e^(-2νλ(b-s))U(s)/U_b on the initial and source terms; its s derivative cancels both viscosity and normalization. More generally derive in exactly same way from ρ_t=2 Re(conj(F)·Nhat)/U−2ν(λ−c)ρ. Sharp w=1_{λ≥R(s)} may formally yield −R′δ(λ−R); for an arbitrary AC/nonmonotone R and low-regularity spectral density this trace and variation cannot simply be presumed. Keep smooth w or justify limit via actual weighted Stieltjes variation and all boundary terms; signed total telescope always first.

## 2. Heat window necessity, without energy floor

At a growing-record endpoint b (Z_b=M_b) with K_b≤K_*≥1, let R=c_b/2=M_b/(2U_b), H={λ≥R}. Cauchy/Paley–Zygmund gives ||P_H u_b||²≥U_b/(4K*). Define
```
h_b = (νR)^−1 log(4√(K_*U₀/U_b)),  a=b−h_b.
```
For sufficiently late records with M_b→∞, h_b→0 even if U_b→0, because U_b log(1/U_b) bounded and M_b unbounded. Thus a>0 eventually for any hypothetical T*>0. Exact initial high-band heat contribution is at most e^(-νRh_b)√U₀≤√U_b/(4√K_*).

This lower price holds for the **radial amplitude source alone**. For almost every k on each smooth finite prefix, a_k=|F(k,t)| is locally absolutely continuous and
```
a_k′=b_k−νλa_k, b_k=Re((F/a_k)* Nhat) if a_k>0, 0 at zeros.
```
Derivative of a nonnegative AC function is zero a.e. on its zero level set; no forbidden division at unoccupied mode. Exact signed amplitude Duhamel at those k:
a_k(b)=e^(-νλh_b)a_k(a)+∫_a^b e^(-νλ(b-s)) b_k(s)ds.
Angular action and zero-mode residual remain in the full shared nonlinear-action budget, not used here. Minkowski and reverse triangle on L²(H) give source term norm at least √U_b/(4√K_*). Then Cauchy in time with heat kernel, ∫_a^b e^(-2νR(b-s))ds≤1/(2νR), gives
```
∫_a^b A_rad,H(s)ds≥ν R U_b/(8K_*)=ν M_b/(16K_*).
∫_a^b A_rad,H(s)/M(s)² ds≥ν/(16K_* M_b).
```
Use actual monotone M(s)≤M_b. All times of the window included, no presumed positive transfer every instant. Independently exact signed energy Duhamel on frozen H gives
```
∫_a^b∫_H e^(-2νλ(b-s)) a_k b_k dk ds
= [||u_H(b)||²−||e^(-νL_op h_b)u_H(a)||²]/2
≥3U_b/(32K_*).
```
Normalized by U_b, this signed heat-weighted flux costs at least 3/(32K_*). No phase-rotation necessity asserted.

### Disjoint receiving ownership, even for overlapping time windows

Use finite band B_b={c_b/2≤λ≤4K_*c_b}. The second-moment Markov estimate yields upper tail at λ>4K_*c_b at most 1/(16K_*) of U_b; hence B_b contains at least 3/(16K_*) of U_b≥1/(8K_*). With h_b=(νR)^−1 log√(32K_*U₀/U_b), the initial heat norm ≤√(U_b/(32K_*)). Required signed amplitude source norm ≥√(U_b/(32K_*)). Thus
```
∫_{b−h_b}^b A_rad,B_b/M² ds≥ν/(32K_* M_b).
```
Choose full record stopping times at M_b=M₀(32K_*)^i. U nonincreasing implies c ratio≥32K_* at these endpoints, so receiving bands with width ratio 8K_* are disjoint globally, even if the heat windows overlap. Summing these actual weighted costs is legitimate within one shared A_rad/M² budget exactly once. Their lower series is geometric ∑1/M_b, which is **finite**, not the desired divergent harmonic cost. No contradiction to known finite action. A sum of the signed fluxes across overlapping all-high windows would *not* have the same disjoint ownership.

## 3. Continuous moving-band lower, independent audit

R(t)=M(t)/U(t), x=λ/R, w=x/(1+x), F_w=∫wρ, H=∫x/(1+x)^2ρ. R is positive AC on each prefix, R′/R=μ_M+2νc. The smooth multiplier derivative is −(μ_M+2νc) x/(1+x)^2. Exact normalized signed evolution:
```
F_w′=2 T_w−2ν Cov_ρ(w,λ)−(μ_M+2νc)H,
T_w=<N,w(L_op)u>/U.
```
Cov≥0 by Chebyshev monotone covariance (or independent-copy product), H≥0. Write s_x=Eρ x=Z/M≤1. Explicit Cov/R=s_x−(1+s_x)F_w. Jensen on concave x/(1+x) gives 0≤F_w≤s_x/(1+s_x)≤1/2. On growing records s_x=1 and Eρx²=K_rec≤K*. The measure xρ is a probability there, so Jensen for convex (1+x)^−2 gives
H=E_{xρ}(1+x)^−2≥(1+K*)^−2.
Integrate whole interval before estimating:
```
∫₀ᵗ T_w ≥ L/(2(1+K*)²) −F_w(0)/2 ≥ L/(2(1+K*)²)−1/4.
```
Improves conservative boundary −1/2. No lower bound on U required, any number of actual episodes; no assertion of sign of T_w individually. No known uniform upper of actual unweighted T_w from these calculations.

### Actual exact relation to the signed central source

Polynomial division:
```
w(λ)=λ/(R+c)−λ(λ−c)/(R+c)^2
     +λ(λ−c)^2/[(R+c)^2(R+λ)].
```
Thus T_w=(R+2c)P/[U(R+c)^2]−GA/[U(R+c)^2]+
<N,L_op(L_op−c)^2(R+L_op)^−1 u>/[U(R+c)^2].
For exact full-history normalization let ζ=Z/M (all times, not just records). Since U(R+c)^2=(M²/U)(1+ζ)^2, (R+2c)P=(M²/U)ζ(1+2ζ)p and GA=(M²/U)K_rec g, we have
```
T_w=[ζ(1+2ζ)p−K_rec g]/(1+ζ)^2 + E_res,
E_res=<N,L_op(L_op−c)^2(R+L_op)^−1u>/[U(R+c)^2].
```
For R=ηM/U, any pointwise η>0, the algebra generalizes to [ζ(η+2ζ)p−K_rec g]/(η+ζ)^2+E_res with actual R in the remainder. For moving η(t), the dynamical ∂t w additionally carries −(η′/η)H; the previous lower primitive uses fixed η=1 (or fixed η with appropriately recomputed Jensen constant), not arbitrary adaptation without this term. Original n=g−νc(3−γ) can be substituted in the exact full-history expression while preserving the original Ω,C,R ownership masks and all signed terms. No absolute upper for E_res or neglect of the off-record portions follows from polynomial division.

At records R=c this becomes
```
T_w=3p/4−K_rec g/4+E_res,
E_res=<N,L_op(L_op−c)^2(c+L_op)^−1 u>/(4 U c²).
```
Here p=P/Z, g=GA/A. All are actual full NS observables, pressure projection retained in N. On record |λ−c|/(λ+c)≤1 gives
|E_res|≤||∇N||√J_E/(4Uc²)
by pairing L_op^.5N against L_op^.5(L_op−c)u and bounded multiplier (L_op−c)/(c+L_op). This is an exact algebraic comparison, **not** known integrable upper. It uses no C4 bound or new J_E debit. Alternative Taylor identity
w(λ)=w(c)+R(λ−c)/(R+c)^2−R(λ−c)^2/[(R+c)^2(R+λ)]
and <N,u>=0 give on records
```
T_w=p/4−<N,(L_op−c)^2(c+L_op)^−1 u>/(4Z).
```
The residual is signed. Neither representation proves a cumulative upper on T_w or a deficit margin. No extrapolation of the record formulas to shrinking Z without the R+c factors.

## 4. Necessary genuine kinetic energy defect at finite terminal time

Assume a hypothetical finite T* and records t_i↑T* with M_i=Z_i→∞, K_rec(t_i)≤K*. U(t)↓U_*, initially allow U_*=0. Weak endpoint exists without assuming strong continuity: full Fourier convection and divergence yield |Nhat(k,t)|≤c_F |k| U(t) by convolution Cauchy (rewrite F(p)·(k−p)=F(p)·k). For any fixed bounded λ-cutoff R, ||P_{≤R}N||₂≤c_F U₀ (4π/5)^.5 R^(5/4), and ||νL_op P_{≤R}u||₂≤νR√U₀. Thus fixed low-frequency projection is strongly Lipschitz in L² on [0,T*), with terminal limit. Uniform full L² bound and density of band-limited tests imply unique weak L² endpoint u_*, every fixed projection converges strongly. No high-frequency continuity claimed.

Sharpened Cauchy lower at fixed λ-threshold R, for Z>RU:
```
Z−RU≤∫_{λ≥R} (λ−R)|F|²≤√(A ||u_H||²)
⇒ ||u_H||² ≥ (Z−RU)^2/A.
```
At records, c_i→∞ independently of energy floor, K_rec(t_i)=K(t_i)≤K*. Thus liminf_i ||u_H(t_i)||²≥U_*/K_* for EVERY fixed R. Low-band strong convergence gives
||P_{<R}u_*||²≤(1−1/K_*)U_*.
Pass R→∞ by Plancherel, yielding the genuine terminal defect:
```
U_*−||u_*||² ≥ U_*/K_*.
```
If U_*>0 this is a strict necessary defect, ruling out terminal strong L² continuity on such a purported history. If U_*=0, statement is vacuous; not assume otherwise. It is not a proof that such defect is impossible.

### Full local energy balance excludes escape to spatial infinity

Use canonical pressure p with ||p||₂≤||u⊗u||₂=||u||₄² by Fourier unit tensor multiplier. Let cutoff χ_R be 0 on |x|≤R, 1 on |x|≥2R, 0≤χ≤1, gradient≤Cχ/R, Laplacian≤Cχ/R². Full local energy equation for |u|²:
```
∂t |u|² + ∇·((|u|²+2p)u) = νΔ|u|²−2ν|∇u|².
```
For every smooth prefix, integrate against χ_R; neglect only actual nonnegative tail dissipation for upper. By Sobolev interpolation,
∫|u|³+2∫|p u|≤3 ||u||₂^(3/2)||u||₆^(3/2)≤3 C6^(3/2) U₀^(3/4) Z^(3/4).
Hölder in time bounds ∫₀^T* Z^(3/4) ≤ (T*)^(1/4)(U₀/(2ν))^(3/4). Consequently
```
sup_{t<T*}∫_{|x|≥2R}|u(t)|²
≤∫_{|x|≥R}|u₀|² + C/R + Cν U₀ T*/R² →0.
```
Constants depend on cutoff, ν,U₀,T*, not on M. No initial weighted moment needed. Likewise for every fixed compact smooth test χ, its energy pairing has an actual finite terminal limit by absolute integrability of flux, diffusion, dissipation; no requirement that sign of transfer be constant. The uniform tail estimate ensures existence of a unique finite positive energy measure e_* with total mass U_*. Weak L² lower semicontinuity under square-root nonnegative tests implies e_*≥|u_*|²dx. Hence a positive defect at U_*>0 must be a genuine spatial kinetic-energy concentration/oscillation measure, not mass escaping to infinity. The local energy balance establishes existence of this measure, but not its vanishing at a possible singular terminal time. A singular energy jump cannot be ruled out by merely invoking weak energy inequality.

The required additional claim would have to prove actual full nonlinear dynamics prevent such kinetic defect or supply a divergent margin directly. Existing finite weighted phase action, heat-window lower geometric costs, and local energy tightness do not do that. No assumption of strong continuity at unknown endpoint, no C4 or new J_E debit, no proof of global regularity.
