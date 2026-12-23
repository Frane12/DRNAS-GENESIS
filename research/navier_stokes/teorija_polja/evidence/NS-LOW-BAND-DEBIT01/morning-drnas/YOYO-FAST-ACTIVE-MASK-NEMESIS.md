# NEMESIS: fast advancing records whose actual stretching is missed by compensated active mask

Fix ν>0, a finite positive kinetic energy E0 and a fixed physical high-output pressure cutoff Λ>0. For every ε>0 and F_target<∞ there are smooth compact solenoidal R³ initial fields with this energy, genuine forward enstrophy growth, F=(P−νD)/Z²>F_target, and

    ∫ r² α_+³ 1_{b>0} / ∫ r² α_+³ < ε,

where r=|ω|, ξ=ω/r, α=ξ·Sξ, b=α+ξ·T_hξ/ν and
T_h=P_{>Λ} ∇²(-Δ)^-1 p (or a smooth fixed high-pass). This is
a pointwise-in-time statement about the *mask on actual positive stretching*,
not a bound on total artificial stock (which can be large in the packets),
and not a repeated-record statement about one fixed trajectory.

## Positive stretching core
Take a fixed smooth compact divergence-free U with P(U)>0.
A concrete existence proof is curl-localization of the periodic
(cos y,0,cos x+c sin(x+y)), c>0: its averaged P=∫Δu·(u·∇u)=c/4,
so slow cutoff through a periodic vector potential yields compact positive
P (boundary-gradient error smaller than leading volume term).
Rescale the compact U to size ℓ and amplitude A>0,
u_core(x)=A U(x/ℓ). Its potential T_core from the actual Poisson pressure
is a degree-zero Fourier multiplier of u⊗u. Thus its sup norm ≤C_U A²
independent of ℓ (Fourier L¹ of the fixed smooth stress). Its
W3=∫r²α_+³ is positive, scales as A⁵ ℓ^-2, and P scales as A³.

## Disjoint zero-production pressure packets and cubic symmetry
Let n be a unit direction with nonzero and pairwise distinct absolute
coordinate components. Its 24 images under the proper octahedral rotation
group G are distinct; their minimal mutual separation is a fixed
positive number. Choose an orthonormal basis (n,t,s). A compact solenoidal
packet in that plane is

    v= g(s-coordinate)(∂_t ψ,−∂_n ψ,0)

in the (n,t,s) basis, with ψ smooth compactly supported planar and g
smooth compactly supported. Choose ψ narrow in t relative to n, so that
the integrated velocity-stress matrix Σ of the unit packet satisfies
nᵀΣn>trΣ/3. (A product ψ=f(n)h(t) with h sufficiently narrow suffices.)
The integrated P of this packet is exactly zero: factor the normal
profile in Δv·(v·∇v); the two horizontal integrals
∫Δ_plane v_plane·(v_plane·∇v_plane) and
∫v_plane·(v_plane·∇v_plane) vanish by 2D enstrophy and energy.

Place a size-L amplitude-A_p copy centered at RL n, and all its rotated
copies under G centered at RL R_g n. Choose R large fixed so these
24 supports are disjoint, and L≫ℓ, so all are disjoint from the core.
Their quadratic stresses add without cross terms, and each integrated
P remains zero under rotations, translations, and scaling.

Actual pressure from the packet stress uses the kernel
∂i∂j(1/(4π|x|)). At the origin, for a single packet,
p_packet(0)=A_p²[ (3 nᵀΣn−trΣ)/(4πR³) + O(R^-4) ]>0
for large R. Here Σ is the unscaled unit packet stress; the L³
stress scaling cancels the distance³. All rotated copies have the same
positive pressure at the origin.

The full potential T_packet of the packet collection obeys
T_packet(0)=R_g T_packet(0)R_gᵀ for every g by exact rotational
symmetry and isotropy of the actual stress operator. A real symmetric
matrix invariant under the proper cubic rotations is scalar (the
180-degree rotations force diagonal form and the 90-degree rotations
equal diagonal entries). Since tr T_packet=-p_packet_total,
T_packet(0)=−p_packet_total(0) I/3, a strictly negative scalar.
This uses the actual pressure Hessian potential, not an independently
chosen trace-free tensor. The trace identity is from
Δ(-Δ)^-1p=−p.

The stress kernel of T is a fourth derivative of the biharmonic
fundamental solution −|x|/(8π); away from support its norm is O(d^-3)
and its derivative O(d^-4). Therefore throughout the core
||∇T_packet|| ≤ C_R A_p²/L.
Fix A_p=C_R' A sufficiently large so the negative scalar at the origin
dominates the C_U A² core potential bound, with strict margin
say −c A² I. Then take L/ℓ sufficiently large that the packet potential
variation across the core is smaller than half that margin.
The total full T is strictly negative definite throughout core support.

For the original geometric mass, each packet contributes
W3_packet=A_p⁵ L^-2 W3(v), while core W3=A⁵ ℓ^-2 W3(U)>0.
Since A_p/A is already fixed independently of L, make L/ℓ sufficiently
large also for the aggregate packet W3 / total W3 < ε.
Integrated total P is strictly positive because the core P>0 and every
packet P=0. Normalize all amplitudes together to exactly E0; this
preserves the sign margins, geometric mass ratio and positive production.

## Fixed-energy concentration and advancing-record mask
Let u be this now fixed compact superposition; set
u_λ(x)=λ^(3/2)u(λx). For each finite λ this is admissible smooth
compact solenoidal data. Energy is unchanged; Z=λ² Z_base,
D=λ⁴ D_base, P=λ^(9/2) P_base. Consequently
F=λ^(1/2)P_base/Z_base²−ν D_base/Z_base²→∞,
and H>0 for λ sufficiently large. Smooth local forward NS existence
and continuity of H give genuine initial advancing records.

Under this scaling full T=λ³ T_base(λx), S=λ^(5/2)S_base(λx).
The omitted fixed low-output pressure potential has sup norm
≤CΛ³ E0: the stress-to-T Fourier multiplier is bounded, the
stress Fourier sup norm ≤||u||₂² and integration is over volume
O(Λ³). Thus on the scaled core the negative definite T_h/ν
dominates the strain term for large λ. Wherever ω≠0 there,
b=α+ξ·T_hξ/ν<0, so no true positive stretching in the core is
counted by the compensated mask. The full actual W3 and every
individual core/packet W3 scale with the common factor λ^(19/2);
the total masked true mass is therefore at most the packet mass
fraction already made < ε. This proves the claimed arbitrarily
fast initial growth with an arbitrarily incomplete compensated
active mask at fixed kinetic energy.

## Limits
The construction concerns only a fixed physical cutoff and initial
advancing records of a family of different data. Initial Z and other
full-data norms may grow; a constant depending on those data is not
contradicted. The high-output corrected stock can contain substantial
spurious positive mass on the remote packets; this proof does not claim
global K* is small, or that its compensation along a single forward
trajectory cannot occur. No negative time, independent tensor assignment,
DNS, or finite SAT extrapolation is used.
