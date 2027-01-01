# One fluid, one history: reciprocal core/environment reaction

2027-01-01. Starting main `a884bfbf39b1c5dc72f9d328145292caea9a79c1`. Native CORE 0.42.0 full incompressible periodic Stage/Mesh for the numerical controls; all exact analytic claims below are on smooth neforsirani ℝ³ prefixes. GENESIS analytic derivation, NEMESIS independent numerical/adversarial tests, CORE independent audit and root integrated objective-tensor replay. **¾D₃ untouched. GLOBAL REGULARITY OPEN.** No duplicate use of log 2, no reset, no artificially prescribed future velocities. This report is an explanation and a reduction of the remaining obstruction, not a purported all-data proof.

## 1. Source reaction and exact reciprocal ledger — GENESIS PASS

Let `A_ij=∂_j u_i, S=sym A, Ω=skew A, H=∇²p, m=|ω|², P=ωᵀSω, q=tr(A²)=|S|²−m/2`. Write `D=D_t, L=D−νΔ, T=∇²(−Δ)⁻¹`. For smooth full NS:
```
Dω = Sω + νΔω
DS = −S²−Ω²−H+νΔS
Dq_D = −2 tr S³ − P/2 −2S:H + 2ν S:ΔS
Dq_R = −P − νω·Δω                 (q_R=−m/2, q_D=|S|²)
Dq = N−2S:H
N=−2 tr S³−3P/2+ν(2S:ΔS−ω·Δω)
Lq_D = −2tr S³−P/2−2S:H−2ν|∇S|²
Lq_R = −P+ν|∇ω|².
```
This is one source, not two independent pressures. For a finite Galerkin replay with explicit momentum projection residual r, add 2S:sym∇r−ω·curl r to N; no omission of the projected-out fields.

A new signed flux identity retains the hidden cubic compensation. Since ∂_i A_ij=0, q=div(Au), q_t=2div(Au_t). For trace A=0, adj A=A²−qI/2. Substitute the NS equation:
```
Dq = −2 div [adj(A)u + A∇p − ν AΔu]
Lq = −2 div J_L
J_L=adj(A)u + A∇p + ν Σ_l (∂_l A)∂_l u .
```
The second form follows by Δq=2div[AΔu+Σ(∂_l A)∂_l u]. They are alternative exact representations of the SAME signed source-imbalance flux, not extra usable energy. In particular tr A³=3det A.

Let μ_a≥0 partition of unity, m_a=Dμ_a; a=C core or E environment (or finer partition). q_a=μ_a q, H_a=Tq_a, H=ΣH_a. Then
```
D H_a=[u·∇,T]q_a+T(μ_a N+q m_a)−2Σ_b T(μ_a S:H_b).
R_CA=−∫ μ_C (ω⊗ω):H_A .
D_t (integrated R_CA) =
  −∫ m_C (ω⊗ω):H_A −2∫μ_C (Dω)·H_Aω
  −∫μ_C (ω⊗ω):[u·∇,T]q_A
  −∫μ_C (ω⊗ω):T(μ_A N+q m_A)
  +2Σ_B∫μ_C (ω⊗ω):T(μ_A S:H_B).
```
The last term with B=C, A=E is the exact instantaneous pressure-mediated core→environment source→core receiver. There is no reciprocity assumption. It need not have the same sign as the actual pressure sourced by environment. Signed counterpart B=E,A=C,receiver E is a separate branch.

Even more revealing, −2∫μ_A S:H_B=2∫∇μ_A·A∇p_B. Thus the integrated pressure-mediated source change is an interface flux; sum over A cancels for each B. This is NOT kinetic pressure work. For a receiver weight Φ,
```
2∫ Φ μ_A S:H_B = −2∫ A∇p_B·∇(μ_A Φ).
```
This splits interface term −2Φ A∇p_B·∇μ_A and interior receiver-sensitivity term −2μ_A A∇p_B·∇Φ. Their signs are independent.

Actual advection–diffusion V(t,s) with the full u gives
```
L(μ_A q)=−2μ_A div J_L+q(m_A−νΔμ_A)−2ν∇μ_A·∇q .
Φ_{C;t,s}=V(t,s)^* T^*(μ_C(t)ω(t)⊗ω(t)).
R_CA(t)=−<Φ_{C;t,s0},μ_A q(s0)>−∫<Φ_{C;t,s},L(μ_Aq)>ds.
```
The fresh pressure-mediated branch is +2∫<Φ,μ_A S:H_B>ds. This distinguishes old vs fresh sources transported along the same history, including mask-diffusion terms even for a material mask. Root's finite numerical history below uses the simpler **Eulerian** exact q-rate path ledger including signed transport, not this adjoint propagation; it is a separate attribution, not an additional sum or a counterfactual.

## 2. Objective three-component geometry and exact near gate — PASS

Define w=Sω, a=Dω, C=sym(ω⊗w), tr C=P. Then
```
D w=−Hω+ν(ΔS ω+SΔω)
D C=w⊗w−sym(ω⊗Hω)
  +ν sym(Δω⊗w+ω⊗(ΔS ω+SΔω)).
```
This holds because Ωω=0. In moving orthogonal frame Q, X~=QᵀXQ, W=QᵀDQ skew, DX~=QᵀDXQ+[X~,W]. For simple λ, W_ij=(Qᵀ DS Q)_ij/(λ_j−λ_i). At collisions use invariant spectral block or full tensor, no invented eigendirection. Genuine rotation of material vorticity e=ω/|ω| is De=(I−eeᵀ)(Se+νΔω/|ω|); existing viscosity contains |∇ω|²=|∇|ω||²+|ω|²|∇e|². This is not a second dissipation charge.

**New exact directional gate.** Away from ω=0 define α=P/m, b=(I−eeᵀ)Se, and B=(I−eeᵀ)S(I−eeᵀ)+(α/2)(I−eeᵀ), the embedded trace-free transverse tensor. Thus in an orthogonal frame with first axis e, S=[[α,bᵀ],[b,−α I₂/2+B]]. Direct calculation gives
```
|S|²=3α²/2+2|b|²+|B|²
tr S³=3α³/4+3α|b|²/2−3α|B|²/2+3 bᵀB b
−2 tr S³−3P/2 = 3α q−6α³−9α|b|²−6 bᵀB b .
```
**The transverse norm-squared cancels exactly.** If q<0, α>0 and b=0 then this cubic part is strictly negative. To reverse it by direct geometry alone, it is necessary that
```
(6||B||op−9α)|b|² ≥ 6α³−3αq >0.
```
Thus pure eigenaxis handoff does not magically recharge q. Off-axis b and sufficiently negative transverse orientation are required, or actual signed pressure/viscosity must provide the deficit. This is a necessary condition, not a sufficient one: the true bᵀB b may have the opposite sign.

Along any actual material interval with q<0 and α>0, write G=6α³−3αq. A signed return q(b)≥q(a) requires
```
∫G ≤ ∫[(6||B||op−9α)|b|² + Q_p + Q_ν] ,
Q_p=−2S:H, Q_ν=ν(2S:ΔS−ω·Δω),
```
where projection residual is included in finite Galerkin data. This follows by integrating the exact q equation (the endpoint difference, not another log2). Equivalently for q_-=−q>0, Dq_-−3αq_-=6α³+9α|b|²+6bᵀB b−Q_p−Q_ν. If P becomes negative, the premise changes; the full signed ledger must continue through that interval. No uniform price for axis switches near degeneracy based solely on eigenvector labels.

At N36 same material marker:
| t | q | P | |b|² | cubic q-rate | geometric needed G | upper available from b |
|---|---:|---:|---:|---:|---:|---:|
|4.68|−.182521|12.16238|.020319|−.205665|.479814|.283404|
|6.50|−1.153314|18.52022|.005177|−.656096|.789019|.133370|
|7.00|−2.129166|15.22613|.005933|−.835105|.988342|.166465|
|8.00|−9.985548|−15.57949|.008447|+4.589662|premise false|—|
|8.70|−1.318368|+.224964|.326660|−7.173872|.012929|7.883808|
The actual transverse signed contribution at 8.70 is −7.151333, despite the positive bound. At 7, b is small and the gap cannot be closed by direct cubic geometry. At 8.70 it is ~55× larger, the reorganized geometry is not the previous state. Second recovery amplitudes are REFINE. Symbolic identity exact; actual full marker residual below 7.4e−13 in independent native 30/36 replays. Near recurrence OPEN.

## 3. Complete material jerk and pressure commutator — CORE PASS

Let C_S=DS, a=Dω, w=Sω, b_w=Dw. The user's first derivative identity follows from b_w above. Differentiate without eigenvector division:
```
D²P=2w·b_w−2a·Hω−ωᵀ(DH)ω
 +ν[2(DΔω)·w+2Δω·b_w+2a·(ΔS)ω+ωᵀ(DΔS)ω].
DΔf=ΔDf−(Δu_k)∂_k f−2(∂_i u_k)∂_{ik} f.
DH=T(Dq)+[u·∇,T]q
  = ∇²Dp−AᵀH−HA−((∂ij u_k)∂kp)ij .
```
The inviscid part is −4(Sω)·Hω−ωᵀ(DH)ω, not pressure-time derivative alone. For q jerk set A1=DA=−A²−H+νΔA, A2=−A1A−AA1−DH+νDΔA,
```
D²q=2tr(A1²)+2tr(A A2)
    =−6tr(A²A1)−2tr(A1H+A DH)+2νtr(A1ΔA+A DΔA).
```
CORE exact 10,000 integer matrix-jet tests and independent root replay matched D²P, DP, DB, Dq_D/R and q jerk (zero mismatches). These synthetic algebraic jets are not full PDE fields.

For R³ kernel Kij=(3n_i n_j−δij)/(4π|z|³), T=PV K−I/3, the safe gradient-q form is
```
[u·∇,T]q = PV∫K(x−y)(u(x)−u(y))·∇q(y)dy.
```
If integrating by parts to differentiate K:
```
[u·∇,T]q = PV∫(u(x)−u(y))·∇_x K(x−y) q(y)dy + (2/5) q(x) S(x).
```
**The last local tensor is mandatory.** Inner sphere boundary tends to q/(4π)∫(3nn−I)(n·A n)dΩ=2qS/5, tr A=0. Independent Fourier-symbol check with linear u=Ax and radial q at x=0 gives (2/3−4/15)S=2S/5; formal algebra fixture, not finite-energy NS witness. Use either commutator expression, never both. Pressure reacts elliptically at each instant; the time in the mechanism is source/geometry change.

## 4. Energy, actual work, boundary motion — PASS

For k=|u|²/2, z=|ω|²/2:
```
E_A'=∫m_A k + Σ_B∫p_B u·∇μ_A +ν∫k Δμ_A−ν∫μ_A|A|²
Z_A'=∫m_A z+∫μ_A P+ν∫zΔμ_A−ν∫μ_A|∇ω|² .
```
Finite projection residual terms +∫μ_A u·r and +∫μ_Aω·curl r remain explicit. Σμ=1 and Σm=0: internal fluxes cancel, viscosity remains once. Each pressure source's total power over all receiver zones cancels; no antisymmetry of individual source→receiver terms required. Per Cartesian kinetic energy local exchange p A_ii and flux p u_i∂iμ are exact; sum of local exchange zero by trA=0. Pressure in D_tP is NOT kinetic pressure work.

B_AB=∫p_B u·∇μ_A has derivative
```
B_AB'=∫[u Dp_B+p_B(Du−Au)]·∇μ_A+∫p_B u·∇m_A,
D∇μ_A=∇m_A−Aᵀ∇μ_A .
```
For smooth radius/center ξ=(x−c)/r, μ=χ(ξ),
```
Dξ=(u−c′)/r−(r′/r)ξ,
D²ξ=(Du−c″)/r−2(r′/r)Dξ−(r″/r)ξ,
m=∇χ·Dξ, Dm=(Dξ)ᵀD²χ Dξ+∇χ·D²ξ.
```
Weighted P″=∫[(Dm)P+2m DP+μ D²P]. Material zone m=0 is not a fixed spatial shell; ∇μ still deforms. Moving grid maximum not generally differentiable; never use its movement as material jerk. For arbitrary receiver x(t) pressure-source Hessian derivative adds (x′−u(x))·∇H_A. A sharp moving domain has outward kinetic flux −∫∂Ω k(u−v_b)·n−∫∂Ω p u·n+ν∫∂Ω∂n k. No extra reserve cost.

## 5. Whole-space nonreciprocity and exact adversaries — PASS (instantaneous)

### 5.1 Previous coaxial swirl fixture, now its mutual time response
At t=0 both compact packets purely azimuthal around same axis, S:H_c=S:H_o=0 pointwise although remote Hessian gives D_tP>0 at core. Thus instantaneous feeding need not produce instant environmental source change. At both centers S=0. For a_a center swirl strength and H_b=diag(−b_b/2,−b_b/2,b_b),
```
D[−2S_a:H_b]=2(.6 a_a² b_b+1.5 b_b²).
```
For core a_c=1, E_c=.0614879515894, environment E_o=60, d=3, a_o²=E_o/E_c, b_o=−6E_o/(πd⁵)=−.4715702, b_c=−6E_c/(πd⁵), obtain approximately +.10125 (outside→core) and −.56588 (core→outside). Opposite signs on the SAME full initial fluid, no forecast imposed. At center S=0 so term involving DH_b vanishes there.

### 5.2 Hidden matched-direction cancellation
Exterior compact radial e-swirl pressure p_c=−E_c K_e, K_e=∂eeG. For any compact smooth solenoidal environment v disjoint from core, μ_o=1 on its support, matched direction e:
```
eᵀT(S_v:H_c)(0)e = ∫K_e S_v:H_c
 =−∫v·H_c∇K_e = (E_c/2)∫v·∇|∇K_e|²=0.
```
A direct external H_o response can still be active and future loop need not vanish. Unmatched directions can be nonzero: curl(H_c∇K_b) is determined by the commutator of symmetric Hessians (third derivatives cancel). At n=(1,0,1)/√2, Hess K_z and Hess K_x xz blocks in units 1/(4πr⁵) are [[14.25,3.75],[3.75,−9.75]] and [[−9.75,3.75],[3.75,14.25]], commutator xz=180. Take compact v=curl(φ a) in small ball, a aligned local curl, φ≥0, so ∫v·H_c∇K_b≠0. Change v→−v flips sign with same E,Z,q_v,H_v. Add second tiny disjoint x-swirl in core mask near original z-axis core if b must equal actual central ω direction: noncommutation persists by continuity. Same legal full R³ initial field, no glued future. This refutes universal instantaneous loop sign and inference from q/H/E/Z alone.

### 5.3 CORE all-four-sign adversary, equal local A and global E AND Z
Central compact solenoidal u_c=curl[−χ x×(A0 x)/3], with χ=1 near origin, A0=S+Ω, S=diag(−1,−2,3), Ω12=−√7, Ω21=√7. At center q=0, ω=(0,0,2√7), m=28, P=84; ΔA=0. Three disjoint distant radial swirls with same support/shape and axes e_i at d e_i. Their exact exterior Hessian is c(ΣE_i I−3diag E_i), c=3/(πd⁵). For desired signs σ_P,σ_q∈{−1,+1}, take h3=−σ_P, h2=4h3+σ_q, h1=−h2−h3, H_remote=M diag h, and E_i=(E_tot−M h_i/c)/3 with a single common E_tot>6M/c. E_i>0; E and Z identical in all four because same shape and disjoint supports. For large finite M, D_tP=base+28Mσ_P and D_tq=base+2Mσ_q. Every sign pair realizable, same full local A and global E,Z. This is exact initial response, not arbitrary forcing. Rotating remote eigensystem realizes arbitrary symmetric traceless H_remote with large enough common E_tot. At center D²ω=−Hω (local derivative/viscosity terms vanish), so off-diagonal Hω activates initially zero transverse ω at order t². Axis handoff intrinsically part of full geometry, not independent trajectories.


## 6. Cumulative remote exclusions — analytical PASS, comparable core OPEN

Use distinct symbols: Z=∫|∇u|²/2, E=∫|u|²/2, first-hit record R_j=2^j R*, J_j between last/first appropriate hits with global prefix cap Z≤2R_j; choose M_j=2R_j, λ_j=M_j²/ν³, ℓ_j=ν²/M_j, τ_j=1/λ_j, X_j=(R_j/ν³)∫_{J_j} Z. All constant factors due M_j/R_j=2 are harmless. Ordinary energy identity ∫ Z≤E_0/(2ν). No reserve. Use fixed radius ρ_j=L_j ℓ_j on each record, smooth far cutoff, jump terms at record boundaries. Moving radius inside record would add its explicit derivative term; do not silently assume its variation paid.

### 6.1 Direct far pressure and separated instantaneous loop (GENESIS)

From previous main Hfar≤min{Z/(πr³),153E/(πr⁵)}, any receiver/direction gives ∫ r³ |eᵀHfar e|dt≤E0/(2πν). Thus for r_j=A_jν²/R_j,
```
Σ τ_j∫_{J_j}|eᵀHfar e|dt
 ≤ Σ [R_j/(πν³ A_j³)]∫_{J_j}Zdt <∞ if A_j³≳R_j/R*.
```
This is an additive physical pressure term in Dα:
`Dα=|Se|²−2α²−eᵀHe+ν[eᵀΔS e+2 Δω·(Se−αe)/|ω|]`, not kinetic work. If actual normalized constructive response is non-summable, near-current source/history channels must carry it. This does not imply the old/remote source was created nearby; it can advect inward.

Separated instantaneous double-pressure loop: support μ_c⊂B(x,r/2), μ_o=0 on B(x,r), M_c=∫μ_c |q|. For |y−x|≥r, ||H_c(y)||F≤2√6 M_c/(π |y−x|³). Two kernels and Cauchy (∫_{|z|≥r}|z|^-12=4π/(9r⁹)) give
```
||2T(μ_o S:H_c)(x)||op
 ≤ (4√6/(3π^(3/2))) M_c (∫_{|y−x|≥r}|S|²)^(1/2) r^(-9/2)
 ≤ (8√6/(3π^(3/2))) Z^(3/2) r^(-9/2).
```
Normalize derivative by τ³ (time^-3 Hessian derivative); hence Στ²∫||loop||≤C Σ[R_j/(ν³ A_j^(9/2))]∫Z. Finite if A_j^(9/2)≳R_j/R*, or r_j≳constant R_j^(-7/9). This controls **instantaneous separated** pressure-mediated loop, not the complete time-history receiver.

### 6.2 Full remote Hessian jerk along actual material particles — CORE

On late first-hit prefix, prove uniform derivative scale from mild NS, only prefix cap Z≤2R. Standard Sobolev and heat estimates on preceding interval length h=cν³/R² give ||u||∞≤C R/ν: use L6≤C√R in the bilinear Duhamel term, ∇e^{νθΔ}Π: L6→L∞ bounded by C(νθ)^(-3/4), and weighted M=sup (t−s)^(1/4)||u(t)||∞. The Beta convolution gives M≤Cν^(-1/4)√R + Cν^(-3/4)√R h^(1/4)M; choose universal c small, absorb. Three nested short subwindows then give ||∇^k u||∞≤C_k(R/ν)(R/ν²)^k, k=1,2,3. For each k use heat on ∇^(k−1)u, derivative Oseen kernel L∞→L∞ C(νθ)^(-1/2), top nonlinear term ||u||∞||∇^k u||∞ and lower derivative induction; weighted sup (t−s)^(1/2)||∇^k u||∞ absorbs with C||u||∞√(h/ν). These are smooth-prefix estimates, not assuming continuation beyond a hypothetical T. They use no D₃. Pressure full ||H||∞≤Cλ² by splitting PV at ℓ, local subtract q(x) and use ||∇q||∞≲λ²/ℓ, local contact and far L1≤2Z. Hence |ω|,|S|≲λ and |Dω|,|DS|≲λ².

For fixed radius ρ, cutoff-split stress representation
```
Hfar_ij(x)=∫ L_ij,kl(x−y)(u_k−U_k)(u_l−U_l)dy,
L_ij,kl=∂kl(χ K_ij),
```
where U is spatial mean of u in B_ρ(x). Cross terms vanish exactly by div u and ∫L=0. Differentiate along x′ using full momentum stress PDE; U′ terms also vanish by identical cancellation. If x′=U, advection combines with v=u−U. Pressure flux and pA remain (not dropped); visc ∆L supported cutoff annulus by harmonic K outside origin. With ||∇L||₂≲ρ^-9/2, ||∇L||₁≲ρ^-3, ||∇L||_{3/2}≲ρ^-4, ||L||₆≲ρ^-9/2, ||L||∞≲ρ^-5, use ||u||₆≲√Z, |U|≲ρ^-1/2√Z, ||p||₃≲Z. Poincaré against U on B_2ρ gives ∫|v|²≲ρ²Z there. The bound is
```
|dHfar(x(t))/dt|
 ≤ C[ρ^-9/2 Z^(3/2) + νρ^-5 Z + ρ^-4 Z |x′−U|].
```
For a differentiable varying ρ add C|ρ′|ρ^-4 Z from ∂ρL; theorem uses fixed radius on the interval then explicit jumps. For a true material label x′=u(x), use previous uniform cap |x′−U|≤CR/ν. Arbitrary grid maximizer not covered by this estimate. Therefore
```
∫_{J_j} |D Hfar|/λ_j² dt
 ≤ C(L_j^-4+L_j^-9/2+L_j^-5) X_j.
```
For G_P=−ω·Hfarω and G_q=−2S:Hfar, differentiate actual local factors as well:
```
∫ |D G_P|/λ_j⁴ + ∫ |D G_q|/λ_j³
 ≤ C(L_j^-3+L_j^-4+L_j^-9/2+L_j^-5) X_j.
```
The extra L^-3 comes from Dω and DS, cannot drop it or pay it twice. Far normalized amplitudes and jumps bounded by C L^-3. Choose L_j=(R_j/R*)^(1/3): ΣL_j^-3 X_j=(R*/ν³)Σ∫Z≤R*E0/(2ν⁴); faster-decaying powers also finite. Jumps summable. This is **all-branch A/B**, using first-hit cap but no bound on X_j. For normalized Hfar derivative alone, L_j=(R_j/R*)^(1/4) suffices (physical ρ~R^-3/4). For full contraction derivatives use ρ~R^-2/3. Signed endpoint telescoping is separate from absolute total variation. All such exclusions concern sufficiently enlarged far scales; actual comparable-core L=O(1) not excluded.

### 6.3 The remaining sharp obstruction
Comparable-core loops allow m_j~ν³/R_j, record times ~ν³/R_j², kinetic expense ~2ν⁴/R_j, both geometric summable; this is only budget compatibility, not a constructed NS evolution. Exact NS dilation u_λ=λu(λx,λ²t) sends E→E/λ,Z→λZ,H→λ⁴H,instantaneous loop→λ⁶loop, τ→τ/λ². It preserves normalized local pressure-loop action and reduces absolute energy price. No scale-independent absolute price follows merely from dimensional instantaneous constraints. Need cumulative near-history/geometric deficit on a SAME actual path, with all necessary conditions together. No log2 identity used to claim contradiction.

## 7. Root numerical reciprocal source→receiver ledger — identities PASS, magnitudes REFINE

Native periodic oblique pre-sheared field, ε=.002, ν=.0005, seed 4, same fixed initial phase (0,0,π). At each actual stage/diagnostic node center follows marker; smooth radius ρ=.2+.4 Z0/(Z0+Z) with exact ρ′ from native Z′. Resolved diagnostic zone, not the unresolved ℓ=ν²/Z. Mask C² quintic inside ρ, zero outside 2ρ. Receivers and source zones are partitioned separately. Padded cubic grid 6K+3. Use spectral derivatives of sampled mask for exact discrete integration-by-parts; analytic moving-mask time derivative, full quadrature difference recorded. If using analytic spatial mask derivatives on this finite grid, local flux error up to 1.6e−5, explicitly not promoted. With consistent spectral mask gradient/laplacian, local energy and enstrophy identities close ≤4.8e−17 and ≤1.34e−15. Full actual q derivative independently reconstructed from A_t: max residual <4e−14. Pressure receiver derivative matrix and objective C trace identities close <1e−16. Full retained Galerkin residual included.

Important scalar correction: if storing coordinatewise matrix C_ij=−ω_i H_ij ω_j, its scalar contraction is SUM OF ALL NINE ENTRIES, NOT its trace. The trace of the **objective** matrix −sym(ω⊗Hω) independently gives that sum. Early diagonal-only provisional values were explicitly corrected in user conversation; raw nine entries unchanged. Both forms computed independently, objective trace-source agreement ≲3.21e−17. This is why off-axis terms cannot be ignored.

At t=4.68 instantaneous **full** integrated receiver/source feedback scalars:
| grid dt | core→environment→core | environment→core→environment |
|---|---:|---:|
|12×128×12 .02|+0.000361298|−0.011648230|
|12×128×12 .01|+0.000361296|−0.011648238|
|18×192×18 .02|−0.000469113|−0.002262035|
|24×256×24 .02|−0.000564456|−0.001496542|
|24×256×24 .01|−0.000564459|−0.001496520|

Finest dt/2 core→env→core independently equals interface −.000125573 plus receiver sensitivity −.000438885 (product-rule quadrature residual −1.46e−9); direct vs whole flux error 1.39e−10. Reverse full flux error 7.2e−11. Signs match the two finest; coarse branch sign reversal is a warning. In the complete q source loop all 3×3 entries and other sources are retained. The whole Hessian-contraction receiver matrix scalar on finest .02 is approximately [[−.00485704,+.00324648],[+.00490080,−.00319890]]. Thus core receives positive env contribution but negative total; reciprocal source-change channels are not the same quantities as that current work.

**Finite Eulerian history:** from t=2.32 to t=4.68 integrate q_A,t=−u∇q_A+μ_A N+q m_A−2μ_A S:H_C−2μ_A S:H_E on actual state sequence and contract with terminal receiver. No reset. For receiver C, environmental source E:
| control | old | transport | nonpressure | moving mask | created by core pressure | env pressure | actual env response |
|---|---:|---:|---:|---:|---:|---:|---:|
|12 base dense .04 sampling|−.00007441|+.00361827|+.00763249|+.00235540|−.00088742|−.00206409|+.01058161|
|18 .08 sampling|−.00026345|+.00056693|+.00326361|+.00133719|−.00087043|+.00043118|+.00446715|
|24 dt/2 .16 sampling|−.00011980|+.00017202|+.00256645|+.00116442|−.00091059|+.00037121|+.00324648|
Terminal contraction defects 1.37e−6,2.11e−6,2.78e−6 respectively; full spectral source-reconstruction relative defects .000519,.007057,.047775 (refined quadrature coarse, REFINE high-frequency source history). The pressure-mediated core-origin piece is negative on all tested grids although the full environmental pressure contribution is positive. This is a signed Eulerian attribution, **not** an advection–diffusion counterfactual or proof of unconditional negative feedback.

## 8. NEMESIS actual trajectory through second record — finite periodic evidence

Native Stage with fixed material label and separate instantaneous peak, no reset, 30×320×30, 36×384×36, both time controls recross; width factors .75/1.25, increased pure quadrature, edge tails and projection explicit. N36 recross t4.68 pressure −.183913387 (dt/2 −.183913537), Pdot +4.928217350 (dt/2 +4.928217132), near/mid1/mid2/far [−1.5362453,+.7011195,+.6364681,+.0147444]; radial width changes far sign, hence no unconditional far sign. Pressure, viscosity/projected gradient magnitudes REFINE, particularly recross. Actual enstrophy recross initial Z bracket [4.70,4.72], first doubling [6.04,6.08], second global doubling [8.4,8.5]. Same-label Pdot crosses from +.3633 at 6.36 to −.1249 at 6.40 while global Z increases. At t=6.5 same marker D_P −1.5379213 (geometry +4.3721564, pressure −4.5354737, viscosity −1.3748040, projection +.0002000); at t=7 D_P −12.7540983 (geometry +2.9026638, pressure −14.4097202, viscosity −1.2351627, projection −.0118791). At t=7 actual moving peak pressure +15.3473, opposite sign to marker. N30 dt/2 agrees within ~.5% D_P. This is physical local braking, not global enstrophy reversal.

Continuous material audit [4.68,7], 59 native samples, spacing .04: actual ΔP +3.0637482314; Simpson sum +3.0637479983 (defect −2.33e−7). Geometry +10.75735639, total pressure −5.98491346, viscosity −1.74785252, projection +.03915759. Pressure source distance bands near −25.01933161, middle1 +18.09013578, middle2 +1.27978161, far −.33549924. Deformation and rotation source integrals individually much larger and cancel (raw summary). Trapezoid .08/.04 defects −.01520143/−.00380053. This is finite time integration of same path, not sampling extrapolation. Strongest observed full-cycle interval through t7, global scalar still rising.

Second cycle: N36 P(7.6)>0, P(7.7)<0, P(8.6)<0, P(8.7)>0 (N30 also same brackets), second Z doubling [8.4,8.5]. At 8.5 P remains −16.7648, but D_P=+62.93077 and pressure +27.17934; source bands −89.8143,+94.7831,+18.9417,+3.2688. At 8.7 P=.225, at 8.8 P=11.028; N30 amplitudes differ. N36 edge tail rises .00215 at8.5 to .00936 at8.8 and .02420 at9; t9 projection −32.931, N30 −215.780. Thus second regeneration amplitudes FAIL spatial convergence / REFINE as a physical replay. Never a claim of infinite recurrence or singularity. Independent NEMESIS raw key rows and summary relayed; full dense original array was not transferable from read-only child, reproducible code and precise aggregate values preserved.

### The rotation-dominated source and its material isotropic jerk
At center, full pressure contraction −ωHω = m q/3 + dev. At t=6.5 N36 isotropic −33.645943, dev +29.110469; t7 isotropic −71.344635, dev +56.934915. At t7 near isotropic −70.174459, near dev +34.644978. Thus the entire pressure braking is not explained by environment ceasing to feed. Near and mid1 dev continue constructive, but local q imbalance outweighs them.
Exact Dq rates t7: cubic strain +22.004086, −1.5P −22.839191, pressure −2.246214, visc+projection +.102466 => Dq −2.978853. At t6.5 corresponding +27.124232, −27.780328, −.630877,+.052717. Pressure q-band contractions t7 [−3.863249,−.659318,+.926999,+1.349354]; outer parts oppose the negative near q change. This is observable signed feedback not universal sign.
```
G_iso=m q/3,
DG_iso=((2P+2ν ω·Δω+2ω·curl r)q +m Dq)/3.
```
At t7 DG_iso=−114.319261, split −21.612639 stretching, +7.109529 visc/proj through m′, −99.816150 q renewal. At t8.5 DG_iso=+800.787355, split +101.901267,+48.167733,+650.718355. While P still negative, q′ turns positive (+24.522074) and releases isotropic brake; at 8.8 q becomes positive. This is a possible physical precursor of the next response. Later viscosity/projection and resolution are REFINE, combined terms explicitly flagged; no missing separate numerical values invented.

## 9. Status and next target

**GENESIS PASS:** exact signed reciprocal/source flux/history, objective tensor, moving boundaries, directional q gate, separated loop estimates. **CORE PASS:** independent exact algebra, singular contact term, all-four-sign adversary, remote normalized Hessian and contraction-jerk cumulative bound in both branches. **NEMESIS PASS:** finite signed material budget and first recovery→brake through t7; **REFINE:** second cycle amplitude, finest projection/tails, moving peak vs label. **Root numerical PASS:** exact discrete tensor/source/energy/enstrophy reconstruction; **REFINE:** reciprocal magnitudes/source-history quadrature. **GLOBAL OPEN.**

The meaningful remaining target is not a far-field singularity nor independent axes, but whether near-history regeneration on comparable shrinking cores can satisfy simultaneously:
1. sustained normalized constructive pressure/deformation response,
2. enough transverse and orientation activity to overcome the rotation-dominated cubic q gate or leave it through local P<0 periods,
3. true material geometry/diffusion and all signed surrounding-source returns,
4. sufficiently favorable joint time sets despite irreversible viscosity.
The distant normalized jerk is now cumulatively paid; old vs fresh near-source Duhamel terms remain to close. No proof that the required simultaneous near regime is impossible. No use of log 2 twice, no additional charge of already-paid viscous alignment, no claim of global proof.

### Checkpoint and next refinement

The numerical axes/pressure study is deliberately a checkpoint, not a closed research program. Further same-marker 42×448×42 and 36×384×36 dt/2 to t=8.8 are being checked separately; no outcome for those new extended runs is claimed here. The terminal source-history deficit is explicitly archived rather than silently removed. Full checkpoint SHA-256 `d1aa462afd430bf4046a2d67212cc12ed8cfa710e8780db6494af01ffb316499` (data/archive preceding plotting additions); compact selected JSON includes raw matrix values and terminal defects. Plot is generated from transcribed NEMESIS observed rows and root actual reciprocal ledger, not invented interpolation.
