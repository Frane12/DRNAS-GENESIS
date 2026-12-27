# Pressure dominance over arbitrary finite accumulated-strain intervals

This is a full-space physical family, not an all-time singularity or
same-fixed-datum recurrence. For each chosen finite T, fixed E0>0 and
ν>0, one can construct smooth compact initial data admitting an actual
forward smooth NS interval on which the pressure contribution to
W_B=∫|B|³, B=Sω, stays strictly positive and dominates in absolute
value the complete viscous mixed and vector heat terms. The accumulated
strain and logarithmic enstrophy amplification on such intervals can
be made arbitrarily large. This excludes a universal crossover bound
in strain-time or record-level units based only on E0 and ν.
Physical seconds can shrink under concentration; no lower bound for
pressure-dominant physical duration or failure of a per-data cumulative
bound is claimed.

## Exact periodic Euler geometry for arbitrary finite T

Use horizontal steady Taylor–Green v=(sin x cos y,−cos x sin y).
Its exact pressure p=(cos2x+cos2y)/4 and horizontal gradient
A=∇v=[[cos x cos y,−sin x sin y],[sin x sin y,−cos x cos y]].
The 2.5D Euler vertical velocity is an exactly advected scalar
w(x,y,t)=w0(X), X=Φ_t^-1(x,y) for the actual horizontal area-
preserving flow Φ_t. Choose w0=Bamp ψ(X) sin(N X_y), with smooth
nonnegative nonzero ψ even in y, supported in a ball small enough
that its transported support stays in |x|,|y|<δ=0.1 for all
0≤t≤T (initial radius δ e^(-CT) suffices by Lipschitz flow).
The velocity has zero mean (vertical mean preserved), or subtract
the vertical constant, which changes no calculation.

The horizontal vorticity ζ=(w_y,−w_x) is transported as a vector
by D_t ζ=Aζ, since the planar flow is incompressible. It equals
Bamp N ψ(X) cos(NX_y) DΦ_t(X)e1 + O_T(Bamp), the lower
term from transported ∇ψ. The leading tangent vector ξ*=DΦ_t e1
obeys the cone |ξ*_2/ξ*_1|≤0.1: on the ball A11≥.99,
A22=−A11, |A12|,|A21|≤.01, and the ratio solves
r′=A21−2A11 r−A12 r², strictly inward at the cone boundaries.
The first component grows at least exp(.989t), so use exp(.98t).
For any real nonzero ζ in this cone, actual Hp_h is diagonal
(−cos2x,−cos2y) with −Hp_h≥.98 I, and direct component estimates
give the conservative margins

    ζ·Aζ≥.9|ζ|²,
    −(Aζ)·Hp_h ζ≥.9|ζ|²,
    |Aζ|≥.9|ζ|.

The full vorticity is (ζ,ω_z), but B=(Aζ,0):
the last stretching component is ζ·∇w=0. The pressure Hessian
has no index 3, so ω_z makes no hidden contribution to the
production P or to the pressure part S_p=−3∫|B|B·Hpω.
It is retained below in the full viscosity.

For N large, uniform cosine averaging in material coordinates
gives P/(Bamp²N²)≥.4∫ψ² exp(1.96t) and
S_p/(Bamp³N³)≥.8∫ψ³ exp(2.94t) throughout 0≤t≤T
(up to the common cell-volume convention).
Indeed divide each exact integrand by its leading carrier
power, the cutoff derivative error is uniformly O_T(1/N),
and the weights multiplying cos² or |cos|³ depend continuously
on t in smooth functions on the compact material support.
A finite t-net proves uniform Riemann-Lebesgue averaging;
their means are 1/2 and 4/(3π). The conservative lower
constants follow from .9 and 3*.9². These bounds are positive
on the entire finite T, not just at initial time.
Take Bamp sufficiently large to make initial vertical
gradient enstrophy dominate the base horizontal enstrophy;
then Z(T)/Z(0)≥c exp(1.96T) (fixed positive c independent T
after choosing N for that T and amplitude as needed).
The accumulated strain ∫||S||∞dt is at least cT, since
the horizontal strain at origin is 1.

## Compact full-space Euler localization on the finite interval

The periodic velocity has smooth periodic zero-mean vector
potential V_per, obtained by curl(-Δ)^-1. Let η_R=η(x/R)
be a nonnegative smooth compact plateau envelope, equal
one on an inner cube. Set
v_R=curl[η_R V_per(x,η_R t)], Π_R=η_R² p_per(x,η_R t).
These are actual solenoidal compact approximate velocities.
Leading velocity η_R u_per(x,η_R t) and pressure Π_R
satisfy the local-time-scaled equation up to envelope
derivatives O_T(R^-1), uniformly in every fixed C^m.
In detail ∂t/advection leading terms scale η_R², pressure
gradient leading η_R²∇p_per, and all extra spatial chain
terms differentiate η_R or η_R t. Hence
r_R=∂t v_R+v_R·∇v_R+∇Π_R has C^m bound O_T(R^-1),
compact support of volume O(R³), and H^m norm O_T(R^.5).
Leray residual P r_R has C^m_ul bound O_T(log(2+R)/R):
order-zero kernel local cancellation with the O(R^-1)
Lipschitz bound, absolute |z|^-3 integration out to O(R),
and far compact support bound. These estimates apply
to each derivative and the local identity multiplier.

Let U_R be the actual Euler solution from v_R(0), and e=U_R-v_R.
The difference equation uses pressure π from stress
q=U_R⊗U_R−v_R⊗v_R and forcing −P r_R.
For completeness, the uniformly-local H^m stability is
the pressure-mod-local-constant argument of
YOYO-TRANSITION-MANY-RECORD-PRICE-NEMESIS:
split q around each ball into nearby compact cutoff stress and
far stress separated by distance≥1. Near pressure H^m local
is bounded by L² CZ on the cutoff. Far pressure differences
modulo value at ball center and all positive derivatives
are controlled by the integrable differentiated kernel
O(|z|^-4), giving local pressure H^m modulo constant ≤
C(||U_R||Hm_ul+||v_R||Hm_ul)||e||Hm_ul.
Localized H^m energy (m≥4) with smooth unit-ball cutoff
uses div U_R for transport cancellation, local Sobolev
commutators, bounded v_R C^{m+1}, and div D^j e=0 to
move pressure derivative onto cutoff. The constant in
j=0 pressure pairing vanishes since div e=0. Cover the
larger balls by finitely many unit balls. Supremum local
energy Q satisfies
Q(t)≤C_T∫[(1+√Q)Q+(log(2+R)/R)²]dt, Q(0)=0.
Bootstrap Q≤1 yields ||e||Hm_ul=O_T(logR/R).
This bounds ∇U_R∞ throughout T and therefore continues
actual global-H^m local Euler solution through this prescribed
finite T via the usual H^m transport energy. No global
Euler regularity is assumed.

For spatial integrals beyond the compact approximate support,
global Sobolev energy yields ||U_R||Hm=O_T(R^1.5),
and difference energy yields ||e||Hm=O_T(R^.5 logR):
the terms with high actual derivatives are multiplied by
||∇e||∞=O(logR/R), and those with high approximate
derivatives by ||e||∞=O(logR/R); other terms bounded
times ||e||Hm, residual O(R^.5). Pressure cancels in
global divergence-free energy. Gronwall gives stated error.
Use m sufficiently high throughout.

The actual Hp_{v_R} satisfies
Hp_{v_R}−HΠ_R=−∇(I−P)r_R, because P^⊥∂t v_R=0.
Its L² error is O_T(R^.5) by bounded Fourier projector on
∇r_R, and uniform Hessian error O_T(logR/R) by the same
residual derivative kernel estimate. HΠ_R=η_R²
Hp_per(x,η_R t)+O_T(R^-1) on its support.
Furthermore Hp_{U_R}−Hp_{v_R} is a degree-two
stress multiplier, so its L² norm controlled by
||D²(U_R⊗U_R−v_R⊗v_R)||₂=O_T(R^.5 logR);
uniform derivative bounds follow also from local pressure
estimate. No hidden mean pressure mode matters: the
periodic pressure is zero-mean, and localization uses its
actual gradient up to the exact residual above.

It follows by L²×L² product estimates with uniform sup
bounds that errors in the global P, Z and S_p integrals
are O_T(R² logR)=o(R³), including outside approximate
support. Their leading periodic-volume averages are
respectively ∫η³ f_P(ηt), ∫η² f_Z(ηt), ∫η⁷ f_Sp(ηt)
over the slow variable. For each η>0 local time ηt≤T.
The positive pressure/production lower bounds persist
uniformly on [0,T], in particular from plateau η=1,
and no negative contributions occur at the leading level.
The final enstrophy lower bound from that plateau and
initial global upper bound preserve arbitrarily large
finite amplification by choosing T large then R large.
Strain exposure ≥cT persists as well by uniform
interior convergence at origin. This is actual finite-
energy R³ Euler with strict positive pressure/production
throughout the finite interval.

## Actual NS with complete signed viscosity over entire interval

Normalize the compact Euler initial datum to prescribed
E0 by common amplitude-time Euler scaling, still a finite
smooth interval. For physical ν fixed, use usual concentration
u_λ(x,t)=λ^(3/2)U_κ(λx,λ^(5/2)t), κ=ν λ^-1/2.
Smooth finite-interval inviscid limit from the established
Euler solution gives actual NS existence and strong H^m
convergence uniformly on that finite rescaled interval
(for m sufficiently high): difference energy with κΔU_E
forcing and bootstrap, then continuation by bounded ∇U_κ∞.
No all-time continuation is used.

The exact B equation gives cubic derivative with pressure
S_p=−3∫|B|B·Hpω, mixed S_m=−6ν∫|B|B·C,
C=Σ(∂jω·∇)∂ju, and complete vector heat
S_heat=−3ν∫Σ[|B||∂jB|²+(B·∂jB)²/|B|].
Writing ρ=|B|, direction η_B=B/ρ,
this last equals −6ν∫ρ|∇ρ|²−3ν∫ρ³|∇η_B|²,
with zero-point combined form by continuity. All
ω_z, ∇v and remaining actual velocity components are
included in these viscous expressions; no independent
sign approximation is required. The actual pressure
source has uniform positive lower coefficient on the
compact smooth rescaled interval. Under physical scaling,
B~λ⁵, ω~λ^(5/2), Hp~λ⁵, volume λ^-3, so S_p≥c_T λ^(29/2).
Every mixed and magnitude/direction heat term is bounded
in absolute value by C_T ν λ¹⁴ from uniform rescaled
smooth norms (C uses two velocity derivatives in each
factor, ∇B scales λ⁶). Choose λ once sufficiently large:
S_p≥2(|S_m|+|S_heat,magnitude|+|S_heat,direction|)
throughout the interval. Likewise P~λ^(9/2) positive,
D~νλ⁴ bounded coefficient, so H>0 throughout.
Thus actual pressure dominance, not only inviscid positivity,
persists over the entire verified finite interval.

Accumulated strain ∫||S||∞dt is invariant under the
physical concentration and the prior common amplitude-time
Euler normalization (strain scales as inverse time);
the verified interval therefore retains ≥cT for T as
large as chosen, and many actual advancing record levels.
The physical duration T_phys is reduced by λ^-5/2
(and by the common amplitude time factor). This is not
a bound on arbitrarily long positive physical seconds
at fixed E,ν. Different T use different initial data;
no per-full-data lifetime or cumulative impossibility,
infinite sequence, negative-time evolution or singularity
is asserted. No DNS or independent tensor assignments.
