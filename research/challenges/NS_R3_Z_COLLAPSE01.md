# NS R3 Z-COLLAPSE01 — axial circulation depletion and falsification gates

Research-only challenge, not a registered continuum certificate. Domain: unforced classical incompressible NS on R3, positive viscosity, smooth finite-energy prefix. No Planck cutoff, axial symmetry assumption for the universal problem, or claim of global proof. Keep main, registry, persistent proof memory and existing workers unchanged. PRESSURE-BAND-LOCAL01 #269 / LOCK24 #259 are relevant conditional upstream routes, not assumed verified or merged.

## GENESIS: exact axial circulation energy lemma

For any unit axis e, use orthonormal coordinates (x,y,z). On each slice let chi_R=(1-r^2/R^2)_+ with r^2=x^2+y^2, R>0, same R and center for both slices at a fixed time. Gamma_R(z)=int_R2 chi_R omega_z dxdy. The squared L2 norm of grad_perp chi_R is 2*pi. Integration by parts in x,y, then FTC in z and Cauchy-Schwarz, give
    |Gamma_R(z+h)-Gamma_R(z)|^2 <= 2*pi*h * int_(z,z+h) int_R2 |partial_z u_perp|^2 dxdy dz.
For any measurable choices of R, h>0, center and orthonormal axes per time, integrate the pointwise estimate and energy inequality:
    int_0^T |Delta Gamma|^2/h dt <= 2*pi*E0/nu.
This uses no time derivative of moving test functions. If h~(T-t)^alpha and |Delta Gamma|~(T-t)^beta with positive two-sided constants, energy excludes 2*beta-alpha<=-1. In particular persistent nonzero difference and alpha>=1 are incompatible. It only proves loss of a lower bound, not extinction of vorticity. Critical alpha=1/2, beta=0 remains admissible by this inequality. Different radial centers or radii within a slice pair require a different estimate.

## NEMESIS: adversarial finite-energy smooth data

Let U=a*(-y,x,0)*exp(-b*(x^2+y^2)-c*z^2) and V=curl[(s/2)*(-yz,xz,0)*exp(-|x|^2)] with a,b,c,s>0. Both Schwartz and divergence-free. At x=0, u=0, omega=(0,0,2a), and for the actual local smooth NS solution initialized by U+V, the vorticity equation gives
    partial_t |omega|(0,0) = 2*a*(s-nu*(8*b+2*c)).
At any positive axial scale c^(-1/2), choose s>nu*(8*b+2*c). Hence geometry alone does not force local monotone decay. This is a true initial derivative, not a finite-time blowup solution and not necessarily a spatial global maximum. No fixed scale uniform over initial data is justified by this formula.

## MATH: exact critical-scale energy countermodel and full residual

Let W=(-y,x,0)*exp(-|x|^2), J=(pi/2)^(3/2). Exact Gaussian moments give A=||W||_2^2=J/2, B=||grad W||_2^2=5J/2. For u_h(x)=W(x/h)/h, E=A*h/2, dissipation B/h, omega_z(0)=2/h^2. Choose h(t)^2=20*nu*(T-t), so E'=-nu*B/h exactly. The weighted circulation difference between scaled slices can be nonzero constant. The family obeys global energy equality but is not an NS trajectory. At origin stretching and advection vanish, Delta omega_z=-20/h^4, partial_t omega_z=40*nu/h^4, so curl of momentum residual has z component 60*nu/h^4. No pressure can cancel this residual. This falsifies inference from energy balance and geometry alone, not regularity or the dynamic collapse thesis.

Known backward self-similar nonexistence results (NRS; Tsai 1998, https://personal.math.ubc.ca/~ttsai/publications/leray.pdf) exclude exact self-similar finite-energy solutions under their hypotheses, not all non-self-similar concentration. Geometric vorticity coherence results (Constantin–Fefferman and successors) motivate another route, but do not grant unconditional coherence.

## CORE / NHC: finite SAT controls

The script derives Gaussian identities with SymPy, audits exact rational signs and power exponents, and produces two table-encoded finite CNFs: k=4..16, s=1..260, b=nu=1, c=k^2. A model selects one k and one s. Query growth (s>8+2*k^2) has 1032 admissible pairs. Query capped (also s<=8+2*k^2) has none. These are finite sign-search controls, not proofs of any PDE. Native CORE via drnas.py must return accepted SAT/UNSAT claims on the actual inputs; UNKNOWN or missing certificates are not PASS. Preserve inputs, output and hashes. Arithmetic and native tests are not independent continuum audits.

## Orchestration and admission

Stage 1 GENESIS: exact symbolic identities, scale covariance, axial lemma audit. Stage 2 NEMESIS: anisotropic initial data, critical energy-only countermodel, exact residual. Stage 3 CORE: finite SAT/UNSAT controls and independent NHC verification on original CNFs. Stage 4 (open analytic research): use actual momentum/curl, nonlocal Biot-Savart stretching, directional depletion, and signed near-high pressure recharge from #269; attempt an integrable global net-growth bound or a critical scale recharge depletion proof for the SAME actual R3 solution. Address multiple cores, direction changes, flattened maxima, non-self-similar and anisotropic scenarios. Require independent analytic audit, no finite grid-to-continuum inference. Existing supported native NS routes are periodic finite-mode, not a universal R3 theorem route.

Local pre-PR run of identical arithmetic script with SymPy 1.14.0: 2560 sign fixtures, 1024 positive rates, 1056 exponent fixtures, 1032 finite positive pairs, 0 capped pairs; all symbolic checks passed. Native CORE and CI were not executed by that local script. Universal regularity UNKNOWN. Novelty and independent analytic review PENDING.
