# Actual regenerated middle donor: adjoint temporal overlap, no assumed backward L∞ bound

DOKAZANO exact signed adjoint identity and a conditional paid sector. Same fixed smooth finite-energy NS history, ν>0, no restart of physical state, no positive U lower, no future A or higher norm assumed. Original PS-middle pressure ledger (63d8372...), no extra J_E/A,¾D3,D_m allocation. The whole high nonlinear source remains open.

## 1. Exact signed functional of actual past stretching

Fix an actual t=a≥0, not a reset. ω_o solves passive advection-diffusion with the full same u(t), ω_o(a)=ω(a). Then ω_r=ω−ω_o solves
(∂t+u·∇−νΔ)ω_r=Sω, ω_r(a)=0.
Let P(t,s) be the actual scalar transport-diffusion propagator (applied componentwise); ω_r(t)=∫_a^t P(t,s)q(s)ds, q=Sω. The vorticity component ω_r need not be divergence-free, but curl L^-1 ω_r is solenoidal. The passive inherited piece is retained separately in the actual u recovery identity.

Let B_t(D) be the actual real even smooth donor multiplier defining the middle regenerated donor v=B_t curl L^-1 ω_r, supported |k|≤C D(t), with uniform 0≤B_t≤1 (e.g. products of original, intermediate, extreme cutoff selectors in 0c89...); D(t)>0 can be arbitrary AC and time dependent. Let R=u⊗u, H_m be the actual smooth middle pressure Hessian output, and M_m its selfadjoint tensor multiplier of order 2. C_m(v)=−〈H_m,v·∇R〉, equivalently (1/2)〈R,[v·∇,M_m]R〉. Define the actual vector g_j=−H_m:∂_jR and g_t^*=curl L^-1 B_t g. Curl L^-1 is selfadjoint on real L² test pairs; low zero frequency is harmless here by compact band support and the bound below.

For w=1/(1+L_B) (or w=1), and activation ξ of original PS, actual physical-time coefficient β=wξ U/(2ν² Z²), from ξ/(4ν³c²Z) ds and ds=2νc dt. On any a<b<T*, exact signed Fubini gives
J_[a,b]=∫_a^b β(t) C_m(v(t)) dt
=∫_a^b〈q(s), Φ_b(s)〉ds,
Φ_b(s)=∫_s^b P(t,s)^* [β(t)g_t^*]dt.
Equivalently Φ_b solves −∂_sΦ_b−u(s)·∇Φ_b−νΔΦ_b=β(s)g_s^*, terminal Φ_b(b)=0. Thus the exact signed pressure transport contribution is a future observation of actual earlier stretching, not an instantaneous source assigned to an independent donor. The cutoff, activation, normalization, record clock and terminal b are all retained at their actual times. There is no cutoff derivative in this Fubini move: no time derivative of B_t has been taken; original pressure-stock motion remains separate and unchanged. For varying b the endpoint Φ_b(b)=0 pertains only to the adjoint, not to the underlying physical history. If a>0, inherited state term retained; use a fixed for a chosen late-history estimate.

All pairings are finite on compact smooth prefixes; arbitrary smooth data can be handled first with spatial cutoffs and then L² convergence. The formula is exact even when the final sign of J is negative or cancellations between different source times dominate.

## 2. Actual reverse-kernel bound using full signed commutator first

For each t, the middle M_m(k) is real symmetric, homogeneous degree 2 pressure symbol multiplied by a difference of two smooth radial cutoffs. Uniformly in both moving radii,
||M_m(k)−M_m(k−p)||≤C|p|(|k|+|k−p|),
including zero (extend symbol by zero). This follows by ∇_k M_m=O(|k|), with uniform cutoff derivative terms on their own shells.

In the symmetrized commutator Fourier pairing, the solenoidal donor contributes v̂(p)·(k−p)=v̂(p)·k and therefore magnitude bounded by |v̂(p)| min(|k|,|k−p|). For nonnegative x,y, min(x,y)(x+y)≤2xy. Taking v̂(p)=B_t(p) i p×ω̂_r(p)/|p|², its |p|^-1 cancels the symbol difference factor |p|. By Cauchy in k and Plancherel this proves the explicit reverse-force Fourier bound
|ĝ_t^*(p)|≤C |B_t(p)| ||∇R(t)||₂².
Derivation tested first against arbitrary Fourier donor; since the force already equals curl L^-1 B_t g, no unidentified extension or implied spatial support. At p=0 the value itself is irrelevant. This avoids separate absolute estimates of g and its order−1 multiplier, and does not assume that velocity of the regenerated donor is bounded by the total velocity.

Since ||∇R||₂≤C||u||₆||∇u||₃≤C Z^{3/4} A^{1/4}, Fourier support volume gives
||g_t^*||∞≤C D³ Z^{3/2} A^{1/2},
||g_t^*||₂≤C D^{3/2} Z^{3/2} A^{1/2}.
Constants do not depend on original/source cutoffs or output radii. The reverse force is not assumed to be spatially passive: it is the full signed current Reynolds-pressure commutator paired with the propagated past source.

## 3. Heat smoothing of the actual adjoint, independently of drift size

For incompressible actual drift, forward P(t,s) contracts L¹ and L² by Kato/energy. The Nash inequality on R³, ||f||₂^{10/3}≤C||f||₁^{4/3}||∇f||₂² and d||f||₂²/dt=−2ν||∇f||₂² yield
||P(t,s)||_{L¹→L²}≤C[ν(t−s)]^-3/4.
(The estimate applies componentwise; smooth truncation establishes on L¹∩L² then density.) Duality then gives the same backward L²→L∞ estimate for P(t,s)^*. Backward L∞ contraction follows from positivity/maximum principle or forward L¹ duality. No assumed uniform integrated strain, flow metric or L∞ adjoint bound.

Consequently, for the actual observation at t,
||P(t,s)^*g_t^*||∞
≤C Z(t)^{3/2} A(t)^{1/2}
 min{D(t)^3,D(t)^{3/2}[ν(t−s)]^-3/4}.
The integrable time power is genuine diffusion/advection smoothing on the *same* history, not a choice of time window between separately simulated fields.

Use ||Sω||₁≤||S||₂||ω||₂=Z/√2. Define
T_D(t)=∫_a^t Z(s) min{D(t)^3,D(t)^{3/2}[ν(t−s)]^-3/4}ds.
No supremum of future Z enters its definition, and no monotonicity of D or of Z is assumed. The actual signed middle-donor contribution is pointwise
|C_m(v(t))|≤C Z(t)^{3/2} A(t)^{1/2} T_D(t).
After the exact normalization in §1,
|J_[a,b]|≤C∫_a^b wξ U T_D √(A/Z²) √Z dt.
On a hypothetical finite T*, prior proven clocks ∫Z,∫A/Z² finite (candidate floor), so the genuine selector
U T_D≤C
pays this exact middle regenerated donor contribution with no pressure square allocation. More generally on any measurable actual sector E, sufficient ∫_E Z (wξ U T_D)^2 dt≤C, by one Cauchy-Schwarz in time; off E no gate asserted.

This improves the previous direct late-anchor donor condition U D³∫_a^t Z≤C, because T_D≤D³∫_a^t Z exactly, and the difference can be substantial when regeneration occurred earlier than ν^-1 D^-2. For any τ∈(a,t), split
T_D(t)≤D^{3/2}[ν(t−τ)]^-3/4∫_a^τ Z + D³∫_τ^t Z.
It is enough to control the two terms together; no fixed time separation or finite number of cycles assumed. Taking ν(t−τ)=D^-2 recovers crossover, but optimal τ may differ. If no separation is favorable, the old gate remains the only bound. No assumption that signed pressure feed has the same sign as the actual past source.

## 4. Precisely what is not closed

This is a distinct larger temporal-overlap sector for the same single donor commutator, not an added estimate of a separately paid piece. Apply it only to the remaining actual middle regenerated donor after previous owner partitions. The unclosed donor part can persist where U T_D is large; finite ∫Z alone does not bound that normalized convolution for unbounded actual D (recent mass at h≤ν^-1 D^-2 retains D³ amplification). The adjoint identity allows cancellation but neither diffusion nor L¹ source alone prescribes its net sign; no uniform bound of signed J on the whole adverse sector follows. Other middle PS geometry, scalar and activation terms retain exactly their prior allocations. Global proof chain remains OPEN. This result narrows the source using actual temporal compatibility rather than assuming weak or absent renewal; it does not identify a fixed-data divergent NS trajectory or prove all such trajectories impossible.