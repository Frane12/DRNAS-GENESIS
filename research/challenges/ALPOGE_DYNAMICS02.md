# ALPOGE-DYNAMICS02 — exact identities, conditional on a DSS profile

Follow-up to #471, not another scalar scaling audit. The [authors' paper,
§1 and §7](https://github.com/tristanbuckmaster/navier-stokes/blob/main/paper/finite-time-blow-up-navier-stokes.pdf)
reports a computed approximate period of about 0.36. The [authors' repository](https://github.com/tristanbuckmaster/navier-stokes#what-is-and-is-not-here)
does not contain the profile certificate or its interval-arithmetic
verification. No profile is reconstructed or inferred from illustrations.
All integrals below are symbolic over a full actual period L. There is no
pointwise or numerical conclusion about the authors' profile.

## Full 3DNS and change of coordinates

Let δ=T−t, s=−log δ, y=(x−x*)/sqrt(δ), u=δ^(-1/2)U,
p=δ^(-1)π. Write W=curl_y U, S=sym ∇U, Ω=skew ∇U,
v=U+y/2, M=∂s+v·∇. Thus ω=δ^(-1)W and physical strain
is δ^(-1)S. ν is unchanged (the source paper uses ν=1).
If f=δ^(-q)F, then its physical material derivative is
δ^(-q−1)(MF+qF). In similarity variables:

    div U=0,  div v=3/2,
    MU = −U/2 − ∇π + νΔU,
    MW = SW − W + νΔW,
    MS = −S − S² − Ω² − Hess π + νΔS,
    Δπ = |W|²/2 − |S|².

In physical coordinates the material derivatives are the same tensor
equations without the similarity damping terms. In particular with
ω, S_phys and b_phys=ωᵀS_physω, D_t b_phys is
|S_physω|² − ωᵀ Hess p ω +
ν(2Δω·S_physω + ωᵀΔS_physω). The coordinate transform assigns all
those terms the same δ^(-4) weight, and b_phys=δ^(-3)b.
The physical integral of b over a similarity ball scales as δ^(-3/2)
times its similarity integral; the following budget keeps the boundary.

## Local stretching, viscosity and concentration

Put a=|W|, ξ=W/a where a>0, α=ξᵀSξ, Π=I−ξξᵀ.
The directional equation and normalized stretching evolution are

    Mξ = Π(Sξ + νΔW/a),
    Mα = −α + |Sξ|² − 2α² − ξᵀ(Hess π)ξ
         + ν[ξᵀ(ΔS)ξ + 2(Sξ)·ΠΔW/a].

In physical variables drop −α (using the physical α and physical
derivatives); no division by a is used in the budgets below.
The νΠ term includes both directional diffusion and
2ν(∇log a·∇)ξ; do not model angular decorrelation as an independent sink.

Write e=|U|²/2, z=|W|²/2, b=WᵀSW, g=|∇W|², q4=|W|⁴.
For f=e,z,b,g,q4 define J_f=v f−ν∇f, with πU added **only** for e.
Then ∂s f+div J_f is respectively

    e:  e/2 − ν|∇U|²
    z: −z/2 + b − νg
    b: −3b/2 + Q_B
    g: −3g/2 + 2 Σ_j ∂jW·[∂j(SW) − (∂jU·∇)W] − 2ν|∇²W|²
    q4: −5q4/2 + 4|W|² b − ν(12a²|∇a|² + 4a⁴|∇ξ|²)

with Q_B in the predeclared CAPTURE pressure/B split (the remaining
viscous derivatives after moving νΔb to the flux):

    Q_B = |SW|² + |W|²|S|²/3 − |W|⁴/6 − Wᵀ A_p W
          − 2ν Σ_j [(∂jW)ᵀ S(∂jW) + 2(∂jW)ᵀ(∂jS)W],
    A_p = Hess π − (Δπ)I/3.

The trace-free pressure and mixed viscous terms are signed. The quartic
term in Q_B and the separate quartic budget must not be added as
independent bounds on the same transfer. Across nested radii the same
internal interface flux cancels for equal weights; it must not be charged
again as a new supply on the outer shell. Geometric terms in direction
variables extend through W=0 using the equivalent undivided polynomial
4|W|²|∇W|² + 8 Σ_j(W·∂jW)².

## One complete period: tested algebra, unmeasured profile

On a fixed similarity ball centered at y=0, let I_f=∫ds∫_ball f and Φ_f be
the **outward** integral of J_f·n through the sphere over s0…s0+L. These
are similarity quantities. For a strict or rotated return of the field
the spatially integrated scalar storage agrees at the endpoints; a
rotation preserves the ball and normal flux pairing, but does **not**
set Φ_f to zero. A fixed physical sphere is not this moving core.
Adding the b balance and 3/2 times the z balance after cancellation
gives the exact necessary equality

    I_QB − Φ_b − (3/2)Φ_z = (3/2)ν I_g + (3/4)I_z.       (★)

If I_z>0, proving I_QB−Φ_b−(3/2)Φ_z−(3/2)νI_g ≤ 0
on even one such ball **would exclude** that nontrivial recurrent profile.
This strict deficit is the analytic target, not a result of the audit.
The quartic balance independently requires

    4 I_(α q4) = (5/2) I_q4 + ν I_(12a²|∇a|²+4a⁴|∇ξ|²) + Φ_q4.

For example, α≤5/8 everywhere in the ball would contradict recurrence
if the sum of the quartic outward flux and geometric diffusion is
strictly positive. Neither sign premise is assumed for an actual profile.
No infinite-radius step is used; any such step needs separately justified
integrability and flux limits, not the mere Type-I scaling.

## Reproduction and scope

The SymPy test performs exact differential-polynomial checks, a quotient
identity, conservative flux and rotated-period algebra. The existing
CAPTURE B-jet exact independent replay, GENESIS signed ledger elimination
and NEMESIS/NHC polynomial certificate run as separate controls; their
jet is not used as a model for the unpublished profile. The workflow
uploads the machine-readable checks. These establish identities and
conditional obstructions, not violation by the Alpöge–Buckmaster profile,
a proof of global regularity, or any verification of Appendix B.
