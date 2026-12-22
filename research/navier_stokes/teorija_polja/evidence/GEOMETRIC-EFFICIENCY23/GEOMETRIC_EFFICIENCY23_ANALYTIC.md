# GEOMETRIC-EFFICIENCY23 — a conditional route to the 7/4 barrier

Use E=||u||²/2, Z=||ω||²/2, D=||∇ω||²,
P=∫ω·Sω and H=P−νD=Z' for full smooth unforced 3D NS
on R³. No new DNS or SAT search.

## Local geometry and exact barrier

On the open set r=|ω|>0 write ξ=ω/r, α=ξ·Sξ,
C_j=∂jξ and v=(I−ξ⊗ξ)Sξ. Then

    D_t r=αr+ν(Δr−rΣ|C_j|²),
    D_t ξ=v+νW,
    W=Δξ+Σ|C_j|² ξ+2Σ(∂j log r) C_j,
    D_t α=|v|²−α²−ξ·H_pξ+ν[ξ·(ΔS)ξ+2(Sξ)·W].

The pressure Hessian enters the α equation through full strain
evolution. It is not a direct second force in the curl equation.
The exact signed integrals are P=∫r²α and
D=∫(|∇r|²+r²Σ|C_j|²). On {r=0}, use the vector equation
and local a.e. Sobolev chain rule rather than assigning a
smooth ξ. All components of ∇ω vanish a.e. on {ω=0};
this suffices for the decomposition of D as an integral.
Turning and angular-gradient dissipation are distinct; earlier
compact affine controls allow instantaneous turning or
stretching with ∇ω=0 locally.

Incompressibility gives ∥∇u∥²=2Z and ∥Δu∥²=D. Thus
(2Z)²≤∥u∥²∥Δu∥²=2ED and D≥2Z²/E0. For the zero
solution the assertion is trivial. If one proves
P_+≤ηνD+C Z^(7/4), 0<η<1, with constants uniform on
a fixed-data smooth prefix, then

    Z'≤CZ^(7/4)−[2(1−η)ν/E0] Z²;
    Z≤max{Z0,[C E0/(2(1−η)ν)]^4}.

This continues the solution via the H¹ criterion. Alternatively,
the sharp efficiency estimate applied to
G=P_+⁴/(Z²D³) gives d(log Z)/dt≤27 G Z/(256ν³).
Thus finite ∫G Z dt is sufficient even without the pointwise
barrier. Neither hypothesis follows from finite E by itself.

## Sufficient directional control only on intense interacting pairs

Fix finite R>0 and the high-vorticity threshold M>0. Suppose
only when both |ω(x)|,|ω(x+z)|>M and |z|≤R one has
|ξ(x)×ξ(x+z)|≤K |z|^α. Uniform K is an independent
geometric hypothesis, not a consequence of the present equations.
The near Biot–Savart contraction has the angular factor
|ξ(x)×ξ(x+z)| |ω(x+z)|/|z|³, with a dimensional constant.
Restrict that absolute bound to high–high interactions (where
the factor removes the kernel singularity). The fractional
integration estimate I_α:L²→L^{6/(3−2α)} and Sobolev
interpolation for ω give

    |P_near,high–high| ≤ C_α K Z^{(3+2α)/4} D^{(3−2α)/4}.

In detail, pair I_α|ω| in L^{6/(3−2α)} against |ω|²
in L^{6/(3+2α)}, and interpolate the two copies of ω
between the gradient L² and L² norms. At α=5/6 this
becomes K Z^(7/6)D^(1/3), and Young (reserving a fixed
fraction of ηνD) yields O((ην)^(-1/2)K^(3/2) Z^(7/4)).
This exponent is tied to this particular subcritical barrier;
it is not claimed to be a sharp regularity threshold in
existing geometric theory.

Low x contributes at most C M Z by L² pairing against
|ω_low|². High x with low source y is controlled without
taking absolute values inside the singular kernel: CZ L³
boundedness and the bounded ball average give
∥S_near[ω_low]∥₃≤C M^(1/3) Z^(1/3); pairing with
∥ω∥₃²≤C Z^(1/2)D^(1/2) and Young costs another reserved
fraction of ηνD plus C(ην)^(-1)M^(2/3)Z^(5/3).
The fixed-radius far term is O_R(Z^(3/2)). For Z≥1 in
fixed units these exponents are below 7/4. For small Z,
the ordinary global Young bound P_+≤ηνD+C_ν Z³
suffices without invoking the cutoff. Thus the desired
barrier follows under the stated intense-pair **uniform
geometric hypothesis**. This uses angular coherence
as a depletion of the singular kernel, not an assumption
that direction disorder must occur. The framework is
related to established direction-coherence regularity
theory (e.g. Constantin–Fefferman, Indiana Univ. Math. J.
42 (1993), 775–789), not presented as a new general theorem.

The record-first variant only needs this hypothesis at
advancing first-hit levels r_rec, with a measurable
K_*(r_rec)≤C Z_*^(1/6)(1+r_rec)^(2/3): the estimate above
gives F_*=H/Z²≤C'(1+r_rec) there (other low/far terms
bounded once Z≥1). Finite energy clock and the exact
first-hit area formula then forbid unbounded records.
A lower angular bound, pointwise signed turning, or a
directional viscosity fraction does not establish this
upper bound on a coherence seminorm. The required full
geometry/pressure evolution estimate remains open.

## Scaling limit and verification

For any compact smooth active datum with P>νD, which is
available from the verified 2.5D curl-localized seed,
fixed-ν R³ scaling sends P,D→λ³, Z→λ and E→E/λ.
Hence P−ηνD>0 grows as λ³ while Z^(7/4) only grows
as λ^(7/4). A bound with C depending solely on an energy
ceiling (and fixed η,ν) fails; the same disjoint-background
construction of SELF18 fixes the total initial energy if
needed, with P,D,Z additive at the initial instant.
This compares different data and does not disprove a
time-uniform coefficient depending on all of one datum.
The finite rational test checks exponent arithmetic,
the precise factor 2 and a known active initial margin;
no inference is made from finite testing to regularity.
