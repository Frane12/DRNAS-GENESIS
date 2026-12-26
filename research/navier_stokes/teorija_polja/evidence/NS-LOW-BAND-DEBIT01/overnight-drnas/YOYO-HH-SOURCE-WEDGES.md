# YOYO — remote and asymmetric direct nonlinear forcing (exact reference refinement)

Overnight local evidence, pending one consolidated commit after user wakes. Full R³ unforced smooth strong solution, u0∈H^5 as preceding transport proof. Independently reviewed by NEMESIS. This REPLACES the previous reference's corresponding residual decomposition; no accumulation of duplicate source debits. Constants may depend on fixed initial-data norms, E0,Z0,ν,δ,h0,Λ0. No claim universal regularity.

## Common notation and exact direct source ledger
Use the endpoint window and weighted K-only estimates of YOYO-LOW-TRANSPORT-RESPONSE.md. At each t set R=M/Z0, h=h0 R^-4/7, input cutoff Λ=Λ0 R^(8/35), L=√(νh), s=max(0,t−h). Fix h and cutoff on this window. U=P_≤Λ u, H=u−U, div both zero. Write actual NS forcing as
u_σ−νΔu=−P(U·∇u+u·∇U−U·∇U)+F_HH,
F_HH=−P div(H⊗H).
Here P is Leray. We will split F_HH exactly without a numerical Fourier limit. The earlier reference omitted all of F_HH and already absorbed every direct low-input interaction. We now absorb two further genuinely infinite input/output families. No derivative in t of endpoint masks/reference is taken.

## F. Very remote-input HH direct advection source, endpoint exponent 13/2

Set f=Λ0 R^(36/175), γ=13/2. For output k define R_F(k)=Λ max(1,(|k|/f)^γ). Define symmetric Fourier stress A_far(k) as the exact convolution of H(p)⊗H(q), p+q=k, restricted to min(|p|,|q|)≥R_F(k); convention inverse Fourier factor (2π)^−3. F_far=−P div A_far. Exchange and simultaneous sign-reversal invariance preserve real fields and exact original source; the complement F_HH−F_far is defined by the complementary mask. For |k|≤f all direct HH forcing at those outputs is included, and for arbitrarily large |k| the remote-input wedge is included. This is a source decomposition, NOT invariant support of the response.

Pointwise Cauchy with actual tail yields
|Ahat_far(k)|_F≤tail_H(R_F(k)):=||P_≥R_F(k) H||₂²,
|Fhat_far(k)|≤|k|tail_H(R_F(k)).
Thus for integers j=0,…,4, since tail²≤2E0 tail,
||∇^jF_far||₂² ≤ E0/π² ∫₀^∞ ρ^(2j+4) tail_H(R_F(ρ)) dρ.
Use nonnegative Fubini with actual tail, NOT a total-energy replacement inside an infinite integral. For an input p with |p|≥Λ, upper radial output is f(|p|/Λ)^(1/γ). Therefore
∫₀^{f(|p|/Λ)^(1/γ)} ρ^(2j+4)dρ
= f^(2j+5)(|p|/Λ)^((2j+5)/γ)/(2j+5)
≤ f^(2j+5)|p|²/[(2j+5)Λ²],
because (2j+5)/γ≤2 (endpoint j=4 equality). Since ||∇H||²≤2Z,
||∇^j F_far||₂² ≤ 2E0 f^(2j+5) Z / [π²(2j+5)Λ²].
Finite at γ=13/2 including j=4, with no logarithmic loss. At temporal rescaling h f^5/Λ² is exactly constant (−4/7+5·36/175−2·8/35=0), Lf uniformly bounded (R exponent −2/25). Consequently
h² L^(2j)||∇^j F_far||₂² ≤ C h Z(σ) ≤ C' L² Z(σ), j≤4.
For j=5 in the scaled E5 energy pair transfer ONE derivative to diffusion by Fourier Cauchy:
2h L^10 |<∇^5v,∇^5F_far>|≤2√E6 hL^4||∇^4F_far||₂
≤ε E6+C_ε h²L^8||∇^4F_far||₂².
Residual term again ≤C hZ. No requirement of uniformly finite order-5 forcing or unknown higher current norm. This is why the endpoint 13/2 rather than 15/2 is sufficient.

Add F_far to the affine reference v equation. The all-mode scaled inequalities now acquire C hZ on their RHS, with ∫_θ hZ≤C_E on any window. The same θ-weighted induction gives uniform endpoint E0…E5, including early H^5 initial control. Homogeneous E1/E2 inequalities acquire C L²Z and remain as before; in particular
D_v(t)≤C/(νh)[Z(s)+h^−1∫_s^t Z]
late, early D0 plus the analogous terms. This gives exactly the earlier paid all-window weighted D_v clock—no additional stock/angle debit. Exact F_far definition is within H^4 via this bound; ordinary linear energy/Galerkin approximation (proof method only, not finite-grid certification) constructs the solution with the stated smoothing. Time-dependent masks measurable by continuous endpoint parameters, radial boundaries of measure zero, dominated Fourier convergence on compact strong intervals.

## G. Asymmetric HH direct source at critical relative exponent 2/3

Independently choose fixed λ>0 small by data and ν (also λ≤Λ0). From complementary HH pairs after excluding symmetric F_far mask, orient a set A by
|q|≥λ, |p|,|q|>Λ,
|p|≤min(|q|/2, λ^(1/3)|q|^(2/3)).
Reverse orientation disjoint (nonzero separation). Define the exact linear operator on divergence-free test v:
L_A,u(v)=−P div of (2π)^−3 convolution over A of
û(p)⊗v̂(q)+v̂(q)⊗û(p).
At v=u these two terms reproduce both ordered original stress contributions, because swapping p,q reverses orientation. All other masks can be dropped for norm upper bounds but not in the ledger. Reality preserved by sign reversal.

For dyadic q shell Q≤|q|<2Q, Q=2^nλ, n≥0, output k lies in [Q/2,3Q] (dyadic finite overlap) and p≤2^(2/3)λ^(1/3)Q^(2/3). Fourier L¹ of the actual u on that ball is ≤C√(E0 λ) Q by Cauchy/Parseval. Pointwise masked convolution is dominated by the positive unrestricted convolution of these amplitudes. L¹–L² Young gives for j=0,…,5 (j=0 includes negative output exponent −1)
||L_A,u(v_Q)||_{Ḣ^(j−1)} ≤ C_j√(E0 λ) Q^(j+1)||v_Q||₂.
The output derivative div contributes one Q; the output annulus makes negative exponent harmless. Sum using finite overlap and shell orthogonality:
||L_A,u(v)||_{Ḣ^(j−1)} ≤ C_j√(E0 λ)||v||_{Ḣ^(j+1)}.
Hence the energy form
|<∇^j v,∇^j L_A,u v>| ≤ C_j√(E0 λ)||∇^(j+1)v||².
Choose λ≤ν²/[64 E0 max_{j≤5} C_j²] (or smaller) so coefficient ≤ν/8 at every required order, including homogeneous j=1,2. Scales covariantly (√(E0λ) has units ν). In scaled E_j derivative this is an absorption into ordinary viscosity, not any K geometric reserve: hL^(2j)ν ||∇^(j+1)v||²=E_{j+1}. Constants independent of high input/output cutoff, lag, and endpoint.

## H. New exact reference and continuation of original K proof
Take v(s)=u(s), solve
v_σ−νΔv=−P(U·∇v+v·∇U−U·∇U)+F_far+L_A,u(v).
Then the exact difference w=u−v starts zero and obeys
w_σ−νΔw=−P(U·∇w+w·∇U)+L_A,u(w)+F_rem,
F_rem=F_HH−F_far−L_A,u(u).
Thus F_rem is precisely complementary recent HH direct forcing; its propagator includes both low and asymmetric linear interactions. This is a true decomposition of the full equations. Linear coercivity after absorption constructs v by proof-Galerkin limits with uniform energy and H^5/L²H6 estimates, and uniqueness from j=0 energy; actual u is the predetermined smooth coefficient. No finite-dimensional solution is substituted for the true budget. Fixed-window masks only source operations; no time derivatives of endpoints or projections.

Keep output Λ_grad=Λ0 R^(2/7) (larger than Λ_in and f), b=P_≤Λ_grad u+P_>Λ_grad v, c=P_>Λ_grad w. Prior g_b²≤C R², g2_b²≤C R^(18/7) and weighted D_v clock remain. Same exact full-ω IBP T_b,Q_b, same Young allocation 96D+32D_v; reserve W4/24 & half angle gradient retained. Fixed h0,Λ0,f variant also preserves separate ∫Z_v,∫D_v, so all b-containing pressure/turn paid using previous Hölder and original energy. Pressure output energy and far-Hess wedge notes apply with C_ref, Z_v. Do not separately add prior heat-reference or low-linear-reference debits.

**Genuinely removed:** undelayed input exceptions are now smaller: every direct low input, remote HH-input source even at arbitrarily high outputs, and critical asymmetric HH-input source have provably paid influence through the affine linear physical response. Remaining direct recent HH forcing is the exact complement, not claimed harmless. No cumulative sign claim for that complement, no assumption of future regularity. Existing weighted stock-loss resources untouched by these source refinements. 


## I. Safe-shell actual linear response, including arbitrarily low output; finite unsafe occupation

Independently reviewed refinement. First remove F_far and both orientations of A as above. On the remaining HH pairs, use dyadic input shells A_n={Q_n≤|k|<2Q_n}, Q_n=2^nλ, n≥0 (λ≤Λ0, all HH frequencies >Λ_in≥λ). Define a shell safe at each actual physical time σ iff Q_n^(1/2)||P_A_n u(σ)||₂≤ε ν, with data-independent small dimensionless ε>0 chosen below; otherwise unsafe. This is the actual critical shell amplitude, NOT an assumption that all shells are safe. H^s smooth u makes these norms continuous, threshold masks measurable; switches are allowed arbitrarily often.

An orientation (p,q) on remaining HH is eligible iff p belongs to a safe shell and |p|≤2|q|. Include the union if either orientation is eligible. Define m(p,q)=1_eligible(p,q)/(1_eligible(p,q)+1_eligible(q,p)) when denom positive, zero otherwise. Define L_S,u(v) to be −P div of masked stress convolution
m(p,q)[û(p)⊗v̂(q)+v̂(q)⊗û(p)].
At v=u the convolution after swapping p,q in the second term gives exactly the union, with m(p,q)+m(q,p)=1_union. This also handles two safe inputs without double counting. Sign-reversal symmetry preserves real solution. Previous far and asymmetric masks are symmetrically excluded first, and all masks may be dropped for norm upper bounds (never ledger).

### Exact dyadic homogeneous operator bound

Take q in shell Q, output in shell K (all K=2^mλ, m∈Z, hence output can approach zero).
* For K comparable to Q (say Q/8≤K≤6Q), eligible p<4Q. Fourier L¹ of each SAFE shell P bounded by C P^(3/2)||u_P||₂≤C ε ν P. Sum over P<4Q≤C ε ν Q. Masked convolution amplitude dominated by unrestricted positive convolution, hence L¹–L² Young gives
||P_K L_S,u(v_Q)||_{Ḣ^(j−1)}≤C_j ε ν Q^(j+1)||v_Q||₂.
* For K<Q/8, |k|≤2K<Q/4 implies |p|=|k−q|∈[3Q/4,9Q/4]. Only finitely many neighboring safe shells contribute. Direct Cauchy in Fourier gives pointwise stress amplitude ≤C ε ν Q^-1/2||v_Q||₂. The L² output shell volume factor K^(3/2) and divergence-plus-homogeneous weight |k|^j then give
||P_K L_S,u(v_Q)||_{Ḣ^(j−1)}≤C_j ε ν (K/Q)^(j+3/2) Q^(j+1)||v_Q||₂.
* For K>6Q the output is absent.

Extend q-shell sequences by zero n<0. In log-shell indices the upper-bound convolution kernel is finitely supported above the diagonal and geometric below it (exponent j+3/2>0 for all integer j=0,…,5). ℓ¹ kernel and ℓ² Young give the full uniform bound, including negative homogeneous exponent at j=0,
||L_S,u(v)||_{Ḣ^(j−1)}≤C_j ε ν ||v||_{Ḣ^(j+1)}.
No fixed low output or finite number of shells assumed. This argument uses the L² shell threshold (not an L¹ upper implying L² smallness).

Energy pairing as in G absorbs ≤ν/8||∇^(j+1)v||² upon choosing ε≤1/[8 max C_j]. With λ as in G both asymmetric and safe operator terms consume at most ν/4 of reference diffusion, leaving coercivity for standard forcing/commutator Young estimates. These are linear-reference energy estimates, not additional W4/angle usage.

Add L_S,u(v) to v in H, and L_S,u(w) to the exact difference. The new F_rem=F_HH−F_far−L_A,u(u)−L_S,u(u). All earlier gradient and pressure/turn proofs persist (same reference smoothing and window clocks with modified constants). Finite proof-Galerkin matrices with measurable coefficients cover threshold switches, coercive uniform estimates and weak/compact convergence give the linear reference solution; uniqueness follows energy. Parameter-dependent endpoint maps measurable by finite-dimensional parameter ODEs and unique limits. No derivative of threshold masks and no physical invariance asserted.

### Unconditional time-occupation cost and its limits
Unsafe shells necessarily obey Z_n=||∇P_A_n u||₂²/2≥Q_n²||u_n||₂²/2>ε²ν² Q_n/2. Shell orthogonality and energy clock give by Tonelli on arbitrary horizon
Σ_{n≥0} Q_n |{σ∈[0,T]: n unsafe}| ≤ [2/(ε²ν²)]∫_0^T Z dσ ≤ E0/(ε² ν³).
This controls TOTAL weighted time in supercritical shells independent of shell count, number of recharges/records or resolution, not just finite observations. No bound on Q²-weighted time follows. An abstract possible sequence of occupation lengths Q_n^-2 (not a PDE solution) demonstrates why Q-time alone does not pay Q²-time. Thus exact residual direct forcings now MUST involve an unsafe smaller-frequency input (because the smaller input always satisfies |p|≤2|q|), and for comparable input ratio ≤2 BOTH unsafe. More disparate interactions may have a safe larger input with unsafe lower coefficient; only the separate asym mask may already pay those. This is a genuine physical threshold/response reduction and actual occupation bound, NOT regularity, safe-shell permanence, or proof of cumulative cancellation in the remaining unsafe sector.

The final reference therefore absorbs old history, every direct low input, remote HH direct source through all outputs, critical asymmetric HH source, and safe-shell HH sources with at least one eligible safe smaller/comparable coefficient, **including arbitrarily low outputs**. These are disjoint EXACT original source splits. No extra dissipation ledger beyond the re-proved bounded reference; only the recent remaining unsafe/restricted HH direct forcing drives w (then high output projection gives c). Remaining K pressure/gradient/turn residual still needs a universal signed time cap; do not infer it from unsafe occupation alone or numerical plateau.

