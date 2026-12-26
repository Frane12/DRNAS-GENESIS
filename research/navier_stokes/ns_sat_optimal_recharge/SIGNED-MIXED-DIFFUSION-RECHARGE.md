# YOYO — signed mixed-diffusion localization and actual recharge accounting
24 December 2026. Companion to SIGNED-TRANSVERSE-PARALLEL-EXCHANGE.md. Scope: full smooth unforced 3D NS, current full-Z convention, E>0, ν>0. The Euler limit of the field identities is valid with ν=0 and ell=0, but ν^-3 action storage is then undefined. This is a new exact signed decomposition and closed local sign sector, not a proof of the remaining cumulative bound.

Use theta=1 in the continuous companion: eta=(|u|²−ell)|omega|², C={eta>0}, S_C=N^-2 integral eta_+, S_B=N^-2 integral chi_+, S_parallel=S_C-S_B. Here N=M_p/E, ell=2ν²N/E, M_p=max EZ, rho=log(M_p/M_p(0)), gamma=νZ/E. All terms belong to one ledger.

## 1. Mixed diffusion: directions are genuinely negative; identify the required amplitude anti-alignment
On C set q=|u|, r=|omega|, s=q²−ell>0, Uhat=u/q, xi=omega/r. On C both r,q>0. The exact full diffusion product source of eta is
    D_eta = -2ν[r²|grad u|²+s|grad omega|²+grad(q²)·grad(r²)].
Decompose grad u = Uhat grad q + q grad Uhat and grad omega = xi grad r + r grad xi. Orthogonality to unit directions gives
    D_eta = -2ν [r²q²|grad Uhat|²+s r²|grad xi|²
                  + r²|grad q|²+s|grad r|²+4qr grad q·grad r].
Thus all velocity-direction and vorticity-direction gradient contributions in this stock are NONPOSITIVE. The only possible positive mixed diffusion source here is opposed amplitude gradients. Equivalently the last three amplitude terms are
    |r grad q+2q grad r|² −(3q²+ell)|grad r|².
This is one exact signed square (alternative representation), not an extra dissipation reserve. The positive residual is not claimed bounded.

For a concrete closed sign sector, put A=r|grad q|, B=sqrt(s)|grad r|, c=−grad q·grad r/(|grad q||grad r|), setting c=0 when either gradient vanishes. The amplitude quadratic is exactly A²+B²−4(q/sqrt(s))c A B. For c <=sqrt(s)/(2q), it is >=(A−B)²>=0. For the stricter sector c<=sqrt(s)/(4q), it is >=(A²+B²)/2. Hence directional terms and at least half the amplitude-diagonal damping are retained on the latter region. Conversely a positive D_eta requires sufficiently strong anti-alignment AND a suitable magnitude balance. This is a genuine pointwise sign consequence of existing diffusion, not a new unsigned inequality assumed for all fields. The complementary high anti-alignment region remains in the same signed equation.

## 2. Rejoin pressure transport and actual geometric growth sequentially
Let alpha=xi·S_u xi. The exact summed stock law can be rearranged, WITHOUT splitting pressure into arbitrary variables:
    S_C' + ν/N² B_eta + ell'/N² integral_C r²
     + (2ν/N²) integral_C [r²q²|grad Uhat|²+s r²|grad xi|²
                         + r²|grad q|²+s|grad r|²+4qr grad q·grad r]
      = (2/N²) integral_C [ (alpha-rho'-gamma) eta − r² u·grad p ].
The left amplitude quadratic is signed, not assumed a nonnegative sector everywhere. This is the full theta=1 equation; normalization and product-record motion were kept exactly, aligned strain retained with its matching normalization coefficient. The pure transverse/parallel exchange no longer appears. In particular neither pressure nor vorticity amplitude is an independently chosen tensor. Pressure satisfies the true Poisson equation from u. On C one may write the pressure term as divergence plus pressure-gradient-weighted transfer:
    -r² u·grad p = -div(p r² u)+p u·grad(r²).
If integrating the divergence on C, its boundary flux is signed and cannot be omitted. This is why a local energy transfer may be conservative globally yet can still supply the vorticity-weighted stock.

For geometric intuition, the kinetic energy alone obeys
    ∂t e + div[(e+p)u - ν grad e] = -ν|grad u|².
On a smooth material volume V(t) moving with u:
    d/dt integral_V e = -integral_boundary (p u -ν grad e)·n -ν integral_V |grad u|².
The global budget is finite, but signed pressure/advective transfer among changing regions is not by itself a positive dissipative charge. Do not equate gross energy circulation with loss.

## 3. What exactly pays an increase of the transverse component?
At any times s<t, exactly
    ΔS_B = -ΔS_parallel + ΔS_C,
and a.e.
    (S_B')_+ <= (-S_parallel')_+ + (S_C')_+.
If transverse stock increases while total S_C fails to increase, the parallel stock necessarily supplies at least that much decrease. If both increase or if parallel decrease is insufficient, the net increase belongs to S_C and MUST be paid by the signed pressure/strain/diffusion ledger in section 2. This is a necessary exact accounting statement for one actual fluid. It does NOT prove that S_C cannot recharge: physical energy transported from other regions/scales or locally produced vorticity can contribute to it. Also the total negative-variation of S_parallel can be arbitrarily large under repeated refills; it must not be added as a new independent reserve.

In the special case where the signed joint source minus the signed amplitude quadratic is nonpositive over an interval, S_C decreases after accounting for the explicit nonnegative cutoff and diffusion boundary terms. Every critical-product record action in that interval is paid by decrease of the same F_C=E S_C²/(16ν³), since
    F_C' + j_p <= E S_C S_C'/(8ν³).
This gives exact conditional interval accounting without number-of-episodes assumptions. For general unrestricted flow, the cumulative signed source in section 2 is still unbounded by this derivation; proving it finite enough remains the mathematical task. No assumption of monotonicity and no independent dissipative budget.

## 4. Numerical gates
For accepted N256 and rank3 snapshots evaluate the paired rotations, S_B/S_parallel/S_C and full signed pressure, strain, directional and amplitude-diffusion contributions, including C\B. Report actual shared time intervals and signs; do not infer a trajectory integral solely from sparse endpoints. Euler controls isolate the pure pressure and deformation exchange (D_eta=0) and show what is conservative redistribution. When ν=0, Q and F_C with ν denominators are not valid diagnostics, and Euler is not a counterexample to the viscous NS problem.
