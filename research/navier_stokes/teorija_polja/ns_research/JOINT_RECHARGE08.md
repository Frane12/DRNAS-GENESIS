# DRNAS JOINT-RECHARGE08

Archive-only; no new memory state, fitted coefficients, SAT search or DNS.
Define Z=||ω||²/2, dτ=Zdt, B=⟨ω,Sω⟩, D=νM1, Q=(B−D)/Z², L=D/Z²,
U=B'/Z³, X=ν²M2/Z³, S_1=νN1/Z³. The quotient R=B/D=1+Q/L satisfies

    R_τ = [U − R(S_1−2X)]/L.

This depends on both pressure/stretch evolution and actual gradient
response. Neither M2' sign nor attenuation of L fixes Q' or J'.

## Exact geometric load

From D_tω=Sω+νΔω and D_t∇u=−(∇u)²−H_p+νΔ∇u,

    B' = ||Sω||² − ∫ ω·H_pω + V_B,
    V_B=2ν∫Δω·Sω + ν∫ω·ΔSω
       =−2νΣ∫∂kω·S∂kω−4νΣ∫∂kω·(∂kS)ω.

Transport cancels after integration in the smooth untruncated
incompressible equation on T³ or decaying R³. Retained Galerkin
transport and deform/projection terms must still be carried in
the sampled reconstruction; do not identify their defect with pressure.

For a=B/(2Z) and ξ=ω/|ω| off the zero set,

    D_g = ||Sω−aω||²
        = ∫ |ω|²[(ξ·Sξ−a)²+|(I−ξξᵀ)Sξ|²].

Both scalar amplitude variance and turning are nonnegative geometry,
not mechanisms presumed to be dissipative. From ||Sω||²=B²/(2Z)+D_g
and F0=(Q_++L)/2, the joint rate is

    (J_++F0)_τ = (Q−L)²/4+[D_g −∫ω·H_pω+V_B]/(2Z³), Q>0;
              = L_τ/2, Q≤0 a.e.

Use the right positive-part derivative at Q=0 in exact initial tests.
Do not add D' again to this active formula.

The pressure trace gives
−ω·H_pω=−ω·H_p^0ω+|ω|²(|S|²−|ω|²/2)/3. In particular
trace pressure plus ||Sω||² density is nonpositive on the sufficient
rotation-dominant region |ω|²≥6|Sξ|²+2|S|². The stronger
|ω|²≥6|S|² suffices because the zero-trace symmetric S has
||S||_op²≤2|S|²/3. This statement does not fix the sign of the
deviatoric pressure or V_B, nor show that active flows spend enough
time in this region. Field-free scalar archives cannot measure
local coverage; we report the archived trace/stretch pairing
and its separate projection correction. A genuinely sufficient
route is to control the complementary non-rotation-dominant source,
deviatoric pressure and viscous mixed term by time-integrable margins
from the full PDE, together with a bound on persistent recharge.
No such bound follows here.

## Cumulative active-plus-recharge condition

For all active excursions prior to T, integrate the signed joint rate
and add (L_exit−L_entry)/2 over each inactive gap, including an
unfinished endpoint gap. This equals Δ(J_++F0) exactly.
An independent uniform upper bound for these sums controls J_+,
since F0≥0; assuming the full sum bounded as a lemma is just a
restatement and does not close regularity. An independent sufficient
split would prove an integrable upper envelope for the active
geometric surplus and bound the series of *positive* gap endpoint
charges, without assuming bounded terminal vorticity or relying
on any finite set of observed extrema. The gap charge is not a
second copy of D'; record full same-flow history without resets.

## Exact controls and archival scope

Recompute untruncated rational Fourier derivatives from the pinned
13 adverse STORAGE02 configurations, including pressure Hessian
from the longitudinal RHS. For u→−u at fixed ν, B and V_B reverse;
D_g, Z, D, pressure and ||Sω||² do not. This is not time reversal.
All original 13 right rates are positive. All reversed Q start
strictly negative; 11 still have positive L_τ/2, showing that
inactive enstrophy production does not imply a non-recharging
normalized gradient stock. This is an exhaustive check on the finite
catalog, not a fresh SAT solver result or a singular flow.

Under R³ scaling Z→λZ, B,D→λ³(B,D), L,Q→λ(L,Q),
F0,J_+→λ(F0,J_+), B' and the three geometric numerator terms scale
λ⁵; R is invariant, R_τ scales λ and the joint rate λ².
Periodic normalizations and finite records are no substitute for
this whole-space proof obligation.

Replays use matched MOMENT04 and COUPLED05 artifacts for MIX48,
its half-step repeat and MIX64. Split Q at sampled linear crossing
times. Integrate the active geometry and inactive endpoint changes
through observed cycles; report algebra and sampled quadrature
defects separately. Preserve prior resolution and tail warnings.
The full geometric cumulative surplus need not be nonpositive even
over a finite trajectory; no proof of global regularity is claimed.
