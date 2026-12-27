# NEMESIS: local scalar cancellation cannot retain original active stretching coercivity

Let r=|ω|, ξ=ω/r, α=ξ·Sξ, T_h=high-output ∇²(-Δ)^-1p,
β=−ξ·T_hξ/ν, b=α−β. Consider a finite C¹ local scalar f(α,β,r)
that cancels the shared high-Hessian direction by f_α+f_β=0.
The following physically reachable diagonal states show that such a function
cannot also satisfy a universal pointwise f≥c r²α_+³, c>0. This precise
statement concerns this restricted instantaneous scalar class, not general
nonlocal/geometric/time-dependent corrections.

## Reachable diagonal with unbounded stretching and fixed r

Fix a large a>0, ε=a^-1. On a ball of radius proportional to ε take
u=(-a x/2−y/2,−a y/2+x/2,a z). Its curl is e3 and S33=a,
so r=1, α=a at the origin. Compactify solenoidally by smoothly cutting
off a polynomial vector potential. After scaling x=εX its velocity
profile is a fixed smooth affine-strain truncation plus O(ε) rotational
profile; hence the core stress potential T_h,33(origin) is O(1) uniformly
by Fourier L¹, and its energy is O(ε³).

Use a disjoint smooth compact planar separable packet
v=g(z)(∂y ψ,−∂x ψ,0) in scaled coordinates, centered at R e3
for fixed large R. Its actual pressure potential has
T33(0)=−(∫|v|²)/(4πR³)+O(R^-4)<0: the stress kernel is
∂33∂ij(-|x|/8π), and on the e3 axis with i,j≤2,
∂33∂ij|x|=2δij/R³. Rescale spatially by ε without changing velocity
amplitude. The degree-zero potential keeps the same strictly negative
value; its low-output correction is O(Λ³ε³) for fixed physical cutoff
Λ by the bounded stress multiplier and L¹ stress. Thus the unit-amplitude
packet T_h,33(0) stays strictly negative for all sufficiently large a.

The packet's integrated stretching production is exactly zero:
∫Δv·(v·∇v)=0 by factoring g(z), and the two horizontal integrals
∫Δ_h v_h·(v_h·∇_h v_h) and ∫v_h·(v_h·∇_h v_h) vanish by 2D
enstrophy and energy identities.

Now add a disjoint compact smooth positive-P seed. Such seed is
obtained by curl-localizing the periodic field
(cos y,0,cos x+c sin(x+y)), c>0, whose cell production is c/4.
Its fixed-energy concentration λ^(3/2)u(λx) has P~λ^(9/2)
and D~λ⁴, so its H=P−νD can dominate arbitrary finite costs.
Translate it sufficiently far from the core so its contribution to
T_h,33(0) is uniformly tiny (for fixed λ the potential is smooth and
decays with distance, by Fourier L¹). All stresses of disjoint velocity
supports add exactly; choose the planar packet amplitude B by

B²=(νa+T_h,33(core)+T_h,33(seed))/(-T_h,33(unit packet)).

This is positive and O(a) for a large. It gives T_h,33(0)=−νa exactly,
hence β=a=α, r=1. The packet D=O(B²/ε)=O(a²), core and packet
costs are finite and bounded by powers of a, while the seed H can be
chosen larger. In particular choose its λ large enough BEFORE translation
and packet amplitude selection, using the uniform bound on its distant
pressure contribution. Total energy remains bounded; no uniform bound
on initial Z is asserted. H>0 and smooth local forward existence give
actual advancing enstrophy records.

Every sufficiently large a is thus physically reachable with these
diagonal values. Along that diagonal,
d f(a,a,1)/da = f_α+f_β=0, so f(a,a,1)=constant, contrary to any
universal positive lower bound c a³. A common external normalization
does not change the pointwise density comparison. This is not a
contradiction for coefficients allowed to depend on the *entire*
changing initial field, nor for a different correction involving other
state variables or history. In fact fixed E and Z with H>0 would control
D by the usual stretching estimate and preclude arbitrarily large
pressure potential via Sobolev; no such fixed-(E,Z) claim is made.

## Strong compensated active-mask obstruction

On the standard 2π-periodic x,y cell with z independence take
u=(sin x cos y,−cos x sin y,w(x,y)), with w=ψ(x,y)sin(Ny),
ψ even in y supported in |x|,|y|<δ<π/4, N large. Then
p=(cos2x+cos2y)/4 and T_h=diag(−cos2x/4,−cos2y/4,0)
for fixed cutoff below nonzero pressure harmonics.
ω=(w_y,−w_x,2sin x sin y), and the exact stretching density is
ω·Sω=cos x cos y(w_y²−w_x²), so total P>0 for large N.
With |ω_h|²=w_y²+w_x²,

α ≤ |ω_h|²/r²,
−ξ·T_hξ ≥ cos(2δ)|ω_h|²/(4r²)

on the support, with both α and ξ·T_hξ zero outside it. Thus the
actual amplitude-scaled state A u, for A>4ν/cos(2δ), satisfies
b=Aα+A²ξ·T_hξ/ν≤0 everywhere, and b<0 wherever α>0.
Increase A also so H=A³P−νA²D>0. The compensated positive part is
identically zero in the periodic state even though original true
positive stretching has positive mass.

For R³ compact smooth data, curl-localize the zero-mean periodic velocity
potential with slow envelope η(x/R). Actual high-output pressure potential
converges uniformly to A²η_R² times the periodic pressure potential:
the Fourier L¹ stress multiplier is bounded, nonzero harmonics localize
by dominated convergence against the rescaled smooth envelope, and
the low mean mode is removed by fixed high-pass. The velocity and
gradient analogously converge uniformly to the leading envelopes.
At fixed local amplitude Aη>4ν/cos(2δ), all α>0 bulk points are
strictly inactive for the compensated mask. Under periodic averaging,
then A→∞, the fraction of true cubic stretching mass visible to
1_{b>0} tends to zero by dominated convergence. Explicitly at almost
every bulk configuration with weighted mass r²α_+³>0 and η>0,
the mask tends to zero, while its weighted mass is dominated by
the unmasked cubic mass. Choose A sufficiently large first and then
R sufficiently large for arbitrarily small fraction. The enstrophy
growth persists because P~A³R³ p0∫η³, D~A²R³ d0∫η², p0>0.
Near α=0 the cubic mass is small; zero vorticity has zero density.
Thus the obstruction is an actual advancing-record full-space family.
No assertion of exact K*=0 for finite R, no negative time, and
no extrapolation to multiple records of a fixed trajectory.

No simulations, independently prescribed pressure tensors, or repository writes.
