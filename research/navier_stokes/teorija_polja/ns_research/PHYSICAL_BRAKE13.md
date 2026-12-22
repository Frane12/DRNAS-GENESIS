# DRNAS PHYSICAL-BRAKE13 — material coupling and pressure freedom

No new DNS, SAT invocation, empirical constants or memory state. The
question is whether instantaneous geometry determines the direction of
the subsequent physical feedback.

## An exact material two-equation system

Use M=∇u, S=sym M, Ω=skew M, D_t=∂t+u·∇,
\(\mathcal L=D_t-\nu\Delta\). On an open region where
q=|ω|²>0 let ξ=ω/√q, α=ξ·Sξ, w_j=∂jω,
p_g=|∇ω|², k=p_g/q, and C_j=∂jξ. Write

    N = Σ_j w_j·[(∂j S)ω+S w_j−(∂j u)·∇ω].
    ℒq=2αq−2νp_g;
    ℒp_g=2N−2ν|∇²ω|²;
    ℒk=2N/q−2αk−2ν|∇²ω|²/q+2νk²+2ν∇log q·∇k.

The drift and +2νk² terms are **normalization terms**, not
a physical creation of gradients by viscosity. In particular
k=|∇log|ω||²+|∇ξ|². The identities for q and p_g themselves
hold across zeros; do not extend the ratio at zeros or use its
unregularized local integrals there.

Let A_R be the ball averaging operator, K_R=I−A_R, S_n=K_R S,
α_n=ξ·S_nξ, v=(I−ξ⊗ξ)Sξ, s=Σ_j |C_j|², r=√q and
W=Δξ+sξ+2Σ_j (∂j log r) C_j. Then at fixed physical R

    D_t α_n =
        2 ξ·S_n v − ξ·K_R(S²+Ω²+H_p)ξ + ξ·[u·∇,K_R]S ξ
        + ν[ξ·(ΔS_n)ξ+2 ξ·S_n W].

Equivalently, if moving diffusion to the left,

    ℒα_n =
        2 ξ·S_n v − ξ·K_R(S²+Ω²+H_p)ξ + ξ·[u·∇,K_R]S ξ
        + ν[2s α_n +4Σ_j(∂j log r) ξ·S_n C_j
                      −4Σ_j C_j·(∂j S_n)ξ−2Σ_j C_j·S_n C_j].

Both the filter commutator and the full-strain orientation
term are necessary. Their signs are unspecified. These two equations
give the finite-time local feedback for the gap α_n−νk; indeed

    B_near−D = ∫ q(α_n−νk).

Pointwise positivity and positive **signed global** excess are
different. Local active cores have moving thresholds and viscous
diffusion flux (see LOCAL-DISSIPATION11); none of these material
identities independently bounds the cumulative positive global
excess. They also do not establish a universal sign, delay or
monotone response.

## Exact support of the filtered pressure and a remote sign control

Let G(x)=1/(4π|x|). For smooth compact solenoidal real data
−Δp=tr(M²)=∂ij(u_i u_j), so

    K_R H_p=∇²(G−A_R G)*tr(M²).
    (G−A_R G)(z) = (R−|z|)²(2R+|z|)/(8π R³ |z|),   0<|z|<R,
                   0,                                |z|≥R.

This follows from the Newton potential of a uniform ball.
At |z|=R the radial difference and its derivative vanish,
so taking a Hessian does not introduce a surface delta there.
At z=0 its Hessian is interpreted distributionally (the
usual singular and contact terms); omitting the contact
term would give a different operator. In particular,
if a remote pressure source is supported outside B_R(x),
its pressure and its Hessian are harmonic in a neighborhood
of the ball. The mean-value property gives K_R H_p,remote=0.

Nevertheless **full** local stretch evolution is nonlocal.
Start with a smooth compact solenoidal extension of a local
affine stretch core around the origin, with ξ=e_z at the
center (construction in VISCOUS-RESPONSE12). Add a remote
compact solenoidal packet w centered at L e_z, of support
radius δ≪L, disjoint from the core support and B_R.
The pressure quadratic has no cross term since the two
velocity supports are disjoint. The perturbation is exactly

    δH_zz(0)= ∫ (∂zzij G)(−y) w_i(y) w_j(y) dy.

The leading tensor at y=L e_z, in units 1/(4πL⁵), is
diag(−12,−12,24). Its off-diagonal entries vanish.
Use a nontrivial radial smooth compact bump ψ supported
in the δ-ball and w=(∂y ψ,−∂x ψ,0) in local coordinates.
Then T_ij=∫w_i w_j is diag(t,t,0), t>0, giving leading
coefficient −24t. Rotate the packet (about its own center)
to move either nonzero principal direction into z:
T becomes diag(t,0,t) or diag(0,t,t), giving +12t.
The fourth-derivative expression
105 x_i x_j x_k x_l/r⁹−15Σ₆ δ_ij x_k x_l/r⁷
+3Σ₃ δ_ij δ_kl/r⁵ bounds each required tensor component's
gradient by 4440/(L−δ)^6 without 1/(4π). Since
Σ_ij∫|w_i w_j|≤3 tr(T)=6t, the remainder is at most
26640 tδ/[4π(L−δ)^6]. The explicit δ/L≤10⁻⁵ makes the
remainder smaller than both leading magnitudes. Scaling the
added packet amplitude multiplies its entire pressure
contribution by its square, so the change can dominate
the fixed original full Hessian term with either sign.

The controlled comparison preserves the complete initial
velocity field in the ball, along with local S, ω, their
spatial derivatives, α, k, and S_near and S_far at the center.
It changes D_tα through −ξ·δH_pξ. It **does not** change the
initial D_tα_near of this particular pair: filtered remote
pressure vanishes by harmonic averaging and every other term
in that near equation is initially the same. Do not infer the
sign or a delay of subsequent near feedback; evolved local
pressure sources and orientation still couple. These are
different smooth initial data, not infinitely many episodes of
one flow and not a counterexample to global regularity.

## Verification scope

The standard-library rational tests check the quotient chain
rule, Newton-ball support formula and first-derivative matching,
and opposite pressure tensor signs with an explicit remainder
margin. The exact identities above use the continuum equations;
these finite controls are not a fresh SAT run or a convergence
certificate for the periodic simulations.

## Timing, strength and cumulative recurrence on the same trajectory

The companion VISCOUS-RESPONSE12 trajectory experiment is the single
new DNS campaign because existing archives retained only four full
fields. It supplies active/inactive fixed-R response curves, and
`physical_brake13_report.py` measures peak-to-closure times in units
of the enstrophy-weighted peak near stretching rate, signed gradient
production and dilation/transport terms, and the post-closure peak.
These diagnostics do not assert that intensity causes shorter response;
both truncated and untruncated frozen tangents are kept, along with
censoring, moving-mask and projection residuals. The separate analytic
first-hit record inequality in VISCOUS_RESPONSE12_PHYSICS proves the
necessary divergent critical cost if infinitely many doublings occur;
an independent finite upper bound for the cost on one datum is open.
