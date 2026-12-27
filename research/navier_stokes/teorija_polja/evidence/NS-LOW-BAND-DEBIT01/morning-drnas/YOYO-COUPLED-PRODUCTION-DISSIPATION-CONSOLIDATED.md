# DRNAS YOYO — coupled production–dissipation ratio: consolidated exact findings

23 Dec 2026. Definitions D=ν||∇ω||², Z=||ω||²/2, R=P/D. The signed target J=log Z/Z0 is unchanged, and the previous actual-B endpoint record coercivity is retained. Ratio derivative signed identity and Betchov viscosity reduction independently checked. Unweighted Poisson contraction holds per spectral band; it is not the previous weighted B stock. Exact physical obstructions on smooth compact R³ data exclude a universal immediate sign or energy/ν-only delay bound. A genuine short-time wave asymptotic shows finite positive ratio change with log-enstrophy change O(n^-2), including advancing and inactive→active cases, but only for the constructed initial-data family. This is not a uniform same-data many-wave proof, and no existing reserve is consumed. Targeted periodic numerical check is separate.

---

## YOYO-COUPLED-PRODUCTION-DISSIPATION-RATIO.md
SHA256 e21b4a35f65ffb53e72443873a018ae676d3033dd0781035c870865565c9ed81

# DRNAS YOYO — coupled production–dissipation ratio (full unforced 3D)

Notation on R³, smooth decaying solution up to any time before continuation:
Z=1/2||ω||₂²; E=1/2||u||₂²; P=∫ω·Sω; D=ν||∇ω||₂² (viscosity included); H=P−D=Z′; R=P/D where D>0. For nonzero finite-energy solution D>0 before the zero state; the identically zero solution is trivial. On Z>0,
J(T)=∫₀ᵀ(P−D)/Z dt=log(Z(T)/Z₀).
Thus uniform J upper over each finite time is a continuation criterion, not a separate easier scalar lemma. In the actual B-vector record formulation, the previously preserved record sink controls ∫record F²dτ only after paying the actual open signed source; no extra reserve is available here.

## Exact coupled signed evolution

Let A=∇u, S=sym A, Ω=skew A, H_p=∇²p, B=Sω, G_j=∂jω,
X=∑∫G_j·S G_j, Y=∑∫G_j·(∂j S)ω, I=∑∫S_{jk}G_j·G_k, L=||Δω||₂².

Material equations
(D_t−νΔ)ω=Sω, (D_t−νΔ)S=−S²−Ω²−H_p, Ωω=0,
and ∂j material equation introduces −(∂j u·∇)ω. Integrate the spatial divergences on R³ (with justified smooth exhaustion or decay):
P′=||B||₂²−∫ω·H_pω−2νX−4νY;
D′=2ν(X+Y−I)−2ν²L.
Skew velocity derivative drops in I only because the derivative-index Gram matrix is symmetric. I and X are generally distinct contractions.

Exact R evolution:
D R′=P′−R D′
=||B||₂²−∫ω·H_pω−2ν(1+R)X−2ν(2+R)Y+2νR I+2ν²R L.

This retains signs. In particular the last term is positive for R>0: rapid destruction of palinstrophy can *increase* production/dissipation ratio even though dissipation damps vorticity. Treating viscosity as always reducing the ratio would be false.

## Exact algebraic reduction by Betchov and pressure Poisson

For traceless A=∇u, ∫tr(A³)=0 (integration by parts, solenoidal). Since tr(A³)=tr S³+3 tr(S Ω²)=tr S³ +3/4 ω·Sω, P=−4/3∫tr S³. Differentiate this static identity in the heat direction u_t=νΔu at any smooth solenoidal datum. Then P′_ν=−4ν∫tr(S² ΔS)=8ν∑∫tr(S (∂jS)²) by cyclic trace and IBP. Comparing with the exact curl-based P′_ν gives
X+2Y=−4W, W=∑∫tr(S (∂jS)²).
Hence the combined signed viscous part of D R′ reduces exactly to
ν[(8+4R)W−R X+2R I]+2ν²R L.
No independent Y term remains. This is an algebraic identity, not proof of a universal favorable sign or a debit against the old weighted B stock.

Pressure contraction: with q=tr(A²)=|S|²−|ω|²/2=−Δp,
∂i∂j(A²)_{ij}=Δq/2. Also ω⊗ω+4S²=4sym(A²)+|ω|² I. Therefore global integration by parts gives
∫(ω⊗ω+4S²):H_p = −2∫|S|² q.
For a fixed spatial Fourier pressure band H_{p,χ}, the same identity holds replacing q by q_χ. This is exact only for the specified unweighted trace combination, not arbitrary local gates/weighted vector stock. In particular the P′ pressure term can be written
−∫ω H_p ω =4∫S²:H_p +2∫|S|²q.
For trace-free 3×3 S, tr S⁴=|S|⁴/2, so the equivalent strain form is
P′=||B||₂²+4∫tr S⁴−∫|ω|²|S|²+4∫S²:H_p+8νW.
This checks the sign and factor of all heat coefficients independently.

## Exact spectral mechanism (heat part only)

For Fourier convention with k and |k|² as Laplacian eigenvalues, choose any ordered trilinear representation of P on triads k1+k2+k3=0, symmetrized or not; denote its signed real production density after integration by `p(k1,k2)`, so ∫p=P. Under the heat-direction derivative at this instantaneous state,
P′_ν=−ν∫(|k1|²+|k2|²+|k3|²) p(k1,k2).
Write D=∫d(k), d(k)=ν|k|²|ω̂(k)|² (positive with the same Fourier normalization), then D′_ν=−2ν∫|k|²d(k). Put μ_D=∫|k|²d(k)/D=L/||∇ω||₂². Therefore
(P′−R D′)_ν=−ν∫[|k1|²+|k2|²+|k3|²−2 μ_D] p(k1,k2).
This is an exact signed spectral pairing, not a replacement inequality. A fixed sign of the kernel is not enough because p is signed. If the high-frequency dissipation stock grows and is subsequently rapidly diffused, it changes μ_D and the balance of the triad rates. Pressure and all nonlinearity still act in the full R′ expression. This spectral separation explains why a growing R is compatible with a decreasing Z. The identity can be checked for clean finite spectral data but is not a Galerkin-only assertion; for smooth decaying fields the integrals follow directly by the heat-direction derivative.

## Research gate

The prior exact B-stock closures are not re-proved, their reserves are not duplicated. Neither the unweighted pressure transfer, the algebraic removal of Y, nor the signed heat-triad formula controls the cumulative generic recent high-frequency residual by itself. A per-data, time-uniform J bound is still open; a sign failure of R′ at a finite datum is not a singularity or a counterexample to cumulative regularity. Physical question is whether signed energy transfer across complete activation/decay episodes has a uniform cost, not whether R(t) is monotone. No global proof claimed.


---

## YOYO-COUPLED-PRODUCTION-DISSIPATION-AUDIT.md
SHA256 79a2683c1422d61a433c71160b466cccc4da9b3c162750e01870171f69f785a3

# Coupled production–dissipation ratio: exact unweighted reductions

Use E=||u||²/2, Z=||ω||²/2, D=ν||∇ω||², P=∫ω·Sω, R=P/D, H=Z'=P−D. On any nonzero finite-energy smooth interval D>0. Define G_j=∂jω,
A_s=∫Σ G_j·S G_j, B_s=∫Σ G_j·(∂jS)ω,
C_s=∫Σ_{j,k}S_jk G_j·G_k, L=||Δω||² and T_s=∫Σ tr[S(∂jS)²].
The exact differentiation formulas are
D'=2ν(A_s+B_s−C_s)−2ν²L,
P'=||Sω||²−∫ω·Hpω−2νA_s−4νB_s.
In D' the transport deformation is the contraction of ∇u with the Gram matrix G_j·G_k on derivative indices; only its symmetric part survives. It is not A_s, which contracts vector indices. For P', material advection integrates to zero, Ωω=0, and the two Laplacians in ω and one in S combine by global integration by parts into the stated coefficients.

The Betchov identity P=−(4/3)∫tr S³ holds for smooth solenoidal whole-space fields. Differentiate it along arbitrary scalar heat evolution, not along Euler: its derivative is −4ν∫S²:ΔS=8νT_s, since ∂j(S²)=S∂jS+∂jS S. The other derivative is −2νA_s−4νB_s, so A_s+2B_s=−4T_s. Therefore
D R'=||Sω||²−∫ω·Hpω +4ν(2+R)T_s−νR A_s+2νR C_s+2ν²R L.
No sign is implied for T_s, A_s or C_s by this scalar redundancy.

There is also a static pressure transfer for each spatial frequency band, including the full pressure. Put A=∇u, q=tr A²=|S|²−r²/2; then ∂i∂j(A²)_ij=(Δq)/2. In fact ∂i∂j[(∂k u_i)(∂j u_k)] gives two terms ∂j∂k u_i ∂i∂j u_k and ∂k u_i ∂iΔu_k after using div u=0, exactly half Δq. Also ω⊗ω+4S²=4sym(A²)+r² I. For a spatially filtered p_χ with −Δp_χ=q_χ, global integrations by parts then give
∫(ω⊗ω+4S²):H_χ=−∫(2q+r²)q_χ=−2∫|S|² q_χ.
For the full pressure this equals ∫r²|S|²−2|S|⁴. This removes one independent scalar contraction exactly. Inserting a spatially varying or nonlinear stock weight produces additional product derivatives, so it does not transfer directly to the vector B=Sω cubic source |B|B·Hpω, nor bound it. No B-heat or record reserve has been counted.

Finally ∫₀ᵀ(P−D)/Z dt=log(Z(T)/Z0) exactly. Bounding it above uniformly before a putative finite endpoint is precisely the enstrophy continuation target, not a result of changing variables. Integration by parts in time of D R' recreates R D' unless one has a separately controlled weight or rate. These exact reductions do not close the joint high-frequency B obligation.


---

## YOYO-COUPLED-PRODUCTION-DISSIPATION-NEMESIS.md
SHA256 d48f91ae6546263924942fa10794930019754430c74aac0d2febdc52186d7b13

# Coupled production–dissipation ratio: two actual physical obstructions

Conventions: P=∫ω·Sω, D=ν||∇ω||₂², L=||Δω||₂²,
H=P−D=Z′, R=P/D where D>0. These exact constructions
use unforced smooth solenoidal velocities and their actual
Poisson pressure, including the complete joint signed derivative.
They reject universal instantaneous signs or a positive minimum
delay before renewed production; they do not prove a same-flow
cumulative obstruction.

## Full joint signed derivative
Let B=Sω, G=∇ω, and scalar densities
Q=Σ_j ∂jω·(∂jS)ω,
U=S:GGᵀ=Σ_j ∂jω·S∂jω,
V=S:GᵀG=Σ_j ∂jω·((∂j u·∇)ω).
The exact material B equation and the vorticity equation imply

 P′=∫(|B|²−ω·Hpω)−4ν∫Q−2ν∫U,
 D′=2ν∫(Q+U−V)−2ν²L.

For the first identity, apply product heat to ω·B:
L_material(ω·B)=|B|²−ωHpω−2ν ω·C−2νΣ∂jω·∂jB,
C=Σ(∂jω·∇)∂ju. Expanding ∂jB with A=∇u shows
ω·C+Σ∂jω·∂jB=2Q+U, since the two ∂jA terms
symmetrize and the remaining antisymmetric contraction vanishes.
The second identity follows by differentiating ∇ω and using
transport cancellation and integration by parts.
Consequently

 P′−R D′=∫(|B|²−ωHpω)
       −ν(4+2R)∫Q−ν(2+2R)∫U+2νR∫V+2ν²R L.

This is the actual joint sign (R′=(P′−RD′)/D); there is
no generic cancellation of the mixed viscous terms. The
positive L contribution is real: rapid decay of D can
raise R even when P is not growing. The following two
mechanisms have opposite signs of D′.

## Increasing dissipation during genuine refeeding
On a periodic 2π normalized cell take
u=(cos(k y),0,cos(l x)+c sin(lx+ky)), k,l positive integers,
c>0. The actual pressure is zero: u·∇u=(0,0,U w_x)
is divergence free. Write D_u=D/ν, L as above. Exact formulas:

 P=c k²l/4,
 D_u=(k⁴+l⁴+c²(k²+l²)²)/2,
 L=k⁶+l⁶+c²(k²+l²)^3,
 P′=k²l²(1+c²)/4−2ν(k²+l²)P,
 D_u′=c l k²(k²+2l²)/2−ν L.

For P′, differentiate −∫U′ w_x w_y using w_t=−U w_x+νΔw,
U_t=νU_yy. Inviscid x-transport integrates to zero leaving
∫(U′)² w_x²=k²l²(1+c²)/4. Viscous triad exponent is
−2ν(k²+l²). For D_u′, the advective w_t has modes
(lx±ky) sine with coefficient l/2, and lx, lx+2ky cosine
with coefficient −cl/2; only lx and lx+ky overlap initial
modes. This yields the stated nonlinear derivative.

Tune ν*=P/D_u. With fixed k,l and sufficiently small c>0,
D_u′/c approaches
(l k²/2)[(k²+2l²)−(k⁶+l⁶)/(k⁴+l⁴)]>0,
while H′=P′−ν*D_u′→k²l²/4>0.
Thus D′>0 and R′>0 at R=1. The mixed viscous contribution
in P′−R D′ at this threshold is exactly
−2ν*(k²+l²)P+ν*²L=−ν*²k²l²(k²+l²), strictly negative;
actual nonlinear production overwhelms it. This is not a
claim that viscosity alone raises R in this family.

### R³ localization and genuine positive forward delay
The periodic velocity has zero mean. Curl-localize its smooth
periodic vector potential with nonnegative smooth slow envelope
η(x/R_big). Choose η close to a flat plateau: η=1 on a cube,
supported in a slightly larger cube, so ∫η^j are arbitrarily
close for the finite powers j=2,3,4 used below. Fix this envelope
before increasing R_big. For compact fields all needed initial
spatial derivatives approximate those of η_R u uniformly,
and the actual pressure Hessian (degree-two multiplier of
velocity stress) approximates zero uniformly: for each
periodic nonzero harmonic the multiplier localization converges
by Fourier dominated convergence, mean mode gives O(R_big^-2).
Higher fixed derivatives obey the same argument. Exact
periodic averaging yields R_big^-3 limits of P,D_u,L and
the Euler/viscous derivatives P′,D_u′ with their amplitude
powers: P degree3, D_u,L degree2, P′ Euler degree4,
P′ visc degree3, D_u′ Euler degree3, D_u′ visc degree2.
Thus the plateau choice can preserve all strict sign margins
at the exact compact-field normalized threshold
ν_R*=P_R/D_{u,R}. Choose c small first, envelope close to
plateau next, and large finite R_big last. This produces a
fixed compact smooth solenoidal field U with actual P>0,
H=0,D′>0,H′>0,R′>0 at its effective viscosity ν*=P/D_u.

For ν_eff=ν*+δ with small δ>0, H(0)=−δ D_u<0.
Smooth local solution and continuity in positive viscosity
near ν* give a common short forward interval on which H′
is bounded below by a positive constant, D′>0, and R′>0
by continuity at the threshold. Thus H crosses zero at
some t_δ>0 with t_δ→0 as δ→0; before and after that crossing
the dissipation is strictly increasing. This is actual
positive-time refeeding, not changing viscosity along a flow:
each member has one fixed viscosity and one actual trajectory.

To keep *physical* viscosity ν>0 and energy E0>0 fixed,
write u_phys=A U(x/ℓ), with A²ℓ³ E(U)=E0 and
ν/(Aℓ)=ν*+δ. These equations uniquely determine positive
A,ℓ continuously near δ=0:
ℓ=[√(E0/E(U))(ν*+δ)/ν]^2 and
A=√(E0/E(U))ℓ^-3/2.
The dimensionless trajectory uses ν_eff=ν/(Aℓ),
physical time is (ℓ/A) times dimensionless time, and
H_phys=A³ H_eff, R_phys=R_eff. Hence the positive
crossing delay tends to zero also in physical time with
E0 and ν held fixed. No positive lower bound on delay
depending solely on these two parameters can hold.
This concerns changing initial data δ, not endless
reactivations on one fixed flow.

## Rapidly decreasing dissipation: unbounded positive R′ at fixed energy
Choose compact smooth solenoidal base v with P0>D0>0.
Such base exists at any prescribed E0,ν by fixed-energy
concentration of a positive-P seed (P scales λ^(9/2), D λ⁴).
In a disjoint distant ball add exact solenoidal carrier

    u_N=N^-3 curl(χ(x) cos(N y)e1),

where χ is fixed nonzero smooth compact, small in amplitude.
Its leading u3=N^-2 χ sin(Ny), ω1=N^-1 χ cos(Ny),
∂yω1=−χ sin(Ny)+O(N^-1),
Δω1=−Nχ cos(Ny)+O(1). Uniform differentiation and oscillatory
averaging give
E_N=O(N^-4), Z_N=O(N^-2),
D_N→ν||χ||₂²/2, L_N/N²→||χ||₂²/2.
S_N,ω_N=O(N^-1), ∇S_N,∇ω_N=O(1).

The actual pressure Hessian of the carrier is uniformly O(N^-2):
||∇u_N hat||₁=O(N^-1) by frequency shifting of smooth χ,
so ||tr(∇u_N²) hat||₁=O(N^-2), and Hp is an order-zero
multiplier of this Poisson source. Disjoint stresses imply
pressure Hessians add exactly. In the exact joint derivative,
P_N=O(N^-3), nonlinear/pressure terms of its P′ tend to zero
(including bounded base-pressure action on ω_N²), viscous
cubic terms Q,U=O(N^-1). Base P′ changes O(N^-2) from the
carrier pressure; all local velocity products are disjoint.
The carrier's D′ is −2ν²L_N+O(N^-1), since Q,U,V all
O(N^-1). Thus total P′ remains bounded whereas
D′/N²→−ν²||χ||₂².

Choose χ amplitude small so P0>D0+ν||χ||₂²/2. Then
D_*:=D0+ν||χ||₂²/2>0, R→R_*=P0/D_*>1, H>0, and
R′/N²→ν² R_* ||χ||₂²/D_*>0.
Thus R′ can be arbitrarily positive even on genuine
advancing initial records. Exact total energy E0 is preserved
by a common amplitude multiplier tending to 1, which does
not change any limiting margins. Local smooth forward
existence gives a positive advancing interval for each N.
This mechanism is fast decay of a small-energy fine-gradient
stock, not growth of dissipation or cancellation of the
coupled viscous terms.

Both are actual physical full-space examples. They rule out
universal instantaneous suppression of R′ or minimum
refeeding delay at fixed energy/viscosity. They say nothing
about a per-full-data cumulative bound, an infinite sequence
of records on one trajectory, or global regularity. No DNS,
negative time, independently prescribed pressure tensors,
or double counting of dissipation.


---

## YOYO-RATIO-FAST-CARRIER-TIME-AUDIT.md
SHA256 15b6874ef6b7da9139ac5b73d30fe42cc4ec6c8362cc68da1edb8cf05da0240b

# Actual short-time ratio response of the high carrier

Let v be a smooth compact solenoidal field, v≠0 and P_v>0, and let χ be a nonzero smooth compact cutoff. Start unforced R³ NS from v_n=v+n^-3 curl(χ cos(ny)e1). Fix ν>0. The sequence is bounded in H² and converges strongly to v in H¹. Local H² theory gives a common lifespan and a common H² bound: the projected nonlinear term is bounded in H¹ by C||u||_{H²}² (use H²→L∞ and ∇u∈L⁴); the heat H¹→H² norm is O(t^-1/2), so the mild-solution bootstrap is uniform. At all such short times the Duhamel part is O(√t) in H².

The leading ∇curl carrier is, up to sign and the fixed unit tensor, χ times sin(ny) or cos(ny); derivative-of-χ remainders are O(n^-1) in L². At t=a/(ν n²) the heat on each shifted Fourier transform χ_hat(k∓n e_y) multiplies the leading carrier asymptotically by e^-a, uniformly on bounded a intervals: after translation the multiplier e^(-a|±e_y+k/n|²)→e^-a uniformly for bounded nonnegative a, then dominated convergence in L². The cross term with the base tends to zero by oscillation and the base heat converges strongly in H². The carrier squared L² norm tends to ||χ||²/2. With d=ν||χ||²/2, D=ν||∇ω||², this proves D_n(a/(ν n²))→D_v+d e^-2a. Meanwhile Z_n→Z_v and P_n→P_v uniformly on these time intervals: H¹ convergence and H² boundedness imply strong convergence of ∇u in L³, and P is cubic in first derivatives.

It follows for every fixed a>0 that R_n(a/(ν n²))−R_n(0) tends to the strictly positive quantity P_v[(D_v+d e^-2a)^-1−(D_v+d)^-1]. In contrast ν n² log[Z_n(a/(ν n²))/Z_n(0)] tends exactly to [a(P_v−D_v)−d(1−e^-2a)/2]/Z_v by the exact enstrophy equation and uniform convergence. If P_v>D_v+d these short intervals are all active for n large. If D_v<P_v<D_v+d, the sign transition from inactive to active occurs in arbitrarily small rescaled neighborhoods of a*=(1/2)log[d/(P_v−D_v)] for large n, by continuity and opposite signs either side; uniqueness is not claimed. A compact base with P_v>0 can meet P_v>D_v by amplitude, then d is selectable by the cutoff amplitude.

This is an actual short-time separation of ratio rise and enstrophy gain in a family of forward solutions (not a frozen initial derivative). It neither proves nor refutes a per-data cumulative bound over a single infinite sequence, and spends no reserve.


---

## YOYO-RATIO-FAST-RECORD-FINE-SCALE-NEMESIS.md
SHA256 060f0ee0a66bb1a5d387a961d413e3ed8343898bae07d1e079687fb59b48459e

# Coupled ratio: genuine compact forward advancing record with arbitrarily positive R′

Fix ν>0 and a smooth compact divergence-free velocity v on R³ with P_v>D_v, e.g. take any compact solenoidal seed of strictly positive cubic production from previous compact localization, and multiply its amplitude until the cubic dominates viscous quadratic. Choose smooth compact nonzero χ supported disjointly from v, with ν||χ||₂²/2 < P_v−D_v. For each integer n let
w_n=n^-3 curl(χ(x) cos(n x₂) e₁),    u_n=v+w_n.
Each datum is exactly solenoidal, smooth, compact. No prescribed independent pressure/strain/ω. It has a forward smooth local solution by standard local theory.

Taking derivatives explicitly, w_n= n^-2 χ sin(n x₂)e₃ + O(n^-3), up to a harmless overall sign, curl(w_n)=n^-1 χ cos(n x₂)e₁+O(n^-2). Then
∂₂ curl(w_n)=−χ sin(n x₂)e₁+O(n^-1);
Δ curl(w_n)=−n χ cos(n x₂)e₁+O(1).
All remainders supported in fixed compact set with uniform indicated sup bounds, with transverse derivatives lower order. Riemann-Lebesgue gives
||w_n||₂=O(n^-2), ||curl w_n||₂=O(n^-1);
||∇curl w_n||₂²→||χ||₂²/2;
n^-2||Δcurl w_n||₂²→||χ||₂²/2.
In particular D_n=D_v+D_{w_n}→D_*=D_v+ν||χ||₂²/2 and P_n=P_v+O(n^-3) (compact disjoint supports; |∇w_n| and |curl w_n|=O(n^-1)). Thus H_n>0 and R_n=P_n/D_n→R_*>1. These are advancing initial records, not an inactive-ratio artifact.

The true pressure is Poisson pressure of u_n: q_n=tr(∇u_n²)=q_v+q_{w_n} because local gradients have disjoint support. Each differentiated carrier in ∇w_n is a finite sum of fixed smooth envelopes translated in Fourier with amplitude O(n^-1), hence ||q̂_{w_n}||₁=O(n^-2) by convolution. Actual Hessian difference ||H_{p,n}−H_{p,v}||∞≤C n^-2 follows from the bounded double-Riesz multiplier on Fourier L¹. No independent pressure assumption. Consequently original P′_n is uniformly bounded: the Euler part ||Sω||₂²−∫ωH_pω has fixed limit, while X,Y and I for the high packet are O(n^-1) from ∇ω=O(1), S=O(n^-1), ∇S=O(1), ω=O(n^-1). All local cross terms vanish by support separation.

By the full coupled identity, D′_n=2ν(X+Y−I)−2ν²L_n, where L_n=L_v+||Δcurl w_n||₂²~(n²/2)||χ||₂². Therefore
D_n R′_n = P′_n−R_n D′_n = ν² R_*||χ||₂² n² + o(n²),
so R′_n/n²→ν² R_*||χ||₂²/D_*>0. The sequence can have **exactly fixed initial energy E_v** by multiplying v by sqrt(1−E(w_n)/E(v)), tending to 1; all margins and limits persist. Fixed ν, fixed E, advancing record, R>1, while R′ is unboundedly positive.

This is a rigorous instantaneous obstruction to an energy-only R′ cap or the sign assertion R′≤0, not a counterexample to same-initial-data cumulative control or regularity. Physical cause: tiny-amplitude extremely fine derivative modes add bounded palinstrophy but arbitrarily fast initial palinstrophy loss, increasing P/D even without large new production. No reserve spent, and no implication for ratio on an arbitrarily long single trajectory is claimed.

