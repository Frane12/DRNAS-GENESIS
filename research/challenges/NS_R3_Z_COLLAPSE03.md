# NS R3 Z-COLLAPSE03 — transverse alignment budget and flat-core obstruction

Research-only sequel to #272 and #273. Scope: unforced classical incompressible NS on R3, nu>0, smooth finite-energy H^s prefix with sufficient regularity/decay (e.g. H^s, s>9/2, on compact subintervals). No material-axis or self-similar assumption. No claim of novelty or global regularity. Existing main, active registry, proof memory and scheduler unchanged.

## 1. Exact two-region stretching estimate

At x with nonzero omega define e=omega(x)/|omega(x)|, M=||omega||_infinity and sigma=e^T grad(u)(x)e. The contracted Biot-Savart strain kernel, up to the overall sign convention, is (3/(4*pi))*[(e·rhat)e·(omega(x-r) cross rhat)]/|r|^3. The contact term vanishes. Define
  J_R(x)=int_(|r|<R) |omega(x-r) cross e|^2 / |r|^4 dr.
The integral is finite on a smooth slice since the transverse component vanishes at r=0 and is O(|r|). For theta the angle of rhat with e, the absolute contracted numerator is bounded by |omega(x-r) cross e|*|cos(theta) sin(theta)|. Angular integral of cos^2(theta) sin^2(theta) is 8*pi/15. Cauchy-Schwarz, with factors |omega cross e|/r^2 and |cos(theta)sin(theta)|/r on the near ball, gives squared near constant 3R/(10*pi). Cauchy-Schwarz with ||omega||_2 on the exterior gives squared far constant 1/(10*pi*R^3), using int_R^infty r^-4 dr=1/(3R^3). Hence
  |sigma(x)| <= sqrt(3 R J_R(x)/(10*pi)) + ||omega||_2/sqrt(10*pi R^3).
No angular coherence hypothesis is used in this estimate. It is not a bound on J_R from energy. The near integral is absolutely convergent at a smooth point; the outer bound justifies convergence at infinity.

At a global maximum of w=|omega|, e·omega(y)<=M and |omega(y)|<=M imply |omega(y) cross e|^2 <= 2M(M-e·omega(y)). Thus J_R <= 2M int_(|r|<R) (M-e·omega(x-r))/r^4 dr. This optional longitudinal-deficit bound is weaker when magnitude changes without directional changes.

## 2. Temporal gate on all spatial maxima and necessary octave budget

For any nonzero solution, let X_t={x: |omega(x,t)|=M(t)}, and at its points set
 D(x,t)=nu[-Delta w/w+|grad(omega/w)|^2]>=0,
 A_R(t)=sup_(x in X_t) [sqrt(3R J_R(x,t)/(10*pi))-D(x,t)]_+.
Decay at spatial infinity and smoothness imply attained maxima, local Lipschitz continuity of M on compact smooth intervals and the maximum derivative inequality for log M when M>0. At an attained maximum advection of w vanishes. Then
 d^+ log M/dt <= A_R(t) + ||omega||_2/sqrt(10*pi R^3).
For any FIXED positive R, ordinary unforced energy gives int_0^T ||omega||_2^2 dt<=E0/nu, so the far term is integrable. If A_R is integrable on a terminal interval, log M stays bounded and the standard vorticity continuation criterion excludes a finite maximal smooth time T. In particular eventual pointwise absorption 3 R J_R/(10*pi)<=D^2 at all maxima suffices. For D=0 no division is permitted; absorption then requires J_R=0. A radius R(t) tending to zero requires its own far-term estimate.

If T is a hypothetical finite maximal smooth time, M is unbounded on approach to T by continuation. Let t_n be first hits of consecutive doubling levels 2^n M0, for sufficiently high n. Then t_n increases to T. For each fixed R,
 int_(t_n)^(t_(n+1)) A_R dt >= log 2 - sqrt((t_(n+1)-t_n)*int_(t_n)^(t_(n+1)) ||omega||_2^2 dt/(10*pi R^3)).
Consequently liminf of the octave integrals is at least log 2. A hypothetical singularity must retain unbounded cumulative nonabsorbed near-alignment budget, at every fixed R. This is a necessary condition on actual trajectories, not a proof of depletion or blowup. It does not assert that A_R is the actual signed strain (A_R is an upper envelope). The open target is a dynamical bound of A_R, using full evolution and direction diffusion, not a postulated inequality at all initial states.

Related classical direction-of-vorticity criteria: Constantin–Fefferman, Indiana Univ. Math. J. 42 (1993), 775–789, https://iumj.org/article/3627/ . No novelty claim.

## 3. NEMESIS: exactly flat vorticity core with initial growth

Fix h>0, a>0. Choose a smooth radial cutoff f(r)=eta(log(r/h)/L) for r>0, f=1 on r<=h, f=0 on r>=e^L h, 0<=f<=1 and -1<=r f'(r)<=0 (choose L>=sup|eta'| for a smooth monotone transition eta). Choose eta strictly below one on the transition. Extend f=1 at zero. Put U=a*(-y,x,0)*f(|x|). U is smooth, compactly supported, divergence-free. Write d=r f'(r), v=(x^2+y^2)/r^2 in [0,1]. Direct differentiation gives
  |curl U|^2/a^2=4 f^2(1-v)+(2f+d)^2 v <=4.
Outside the plateau the inequality is strict where f<1, since |2f+d|<2 for f<1 and d in [-1,0]. In the core omega=2a e_z identically.

For s>0 set V=(-s*x/2,-s*y/2,s*z), A=V cross x/3 so curl A=V. Choose smooth radial chi=1 on a ball of radius R0>e^L h and zero outside 2R0. Add curl(chi A) to U. The added vorticity is supported on the outer shell and bounded by C_chi s for a fixed cutoff shape, independently of R0. The vorticity supports of U and the added velocity do not overlap. Choose C_chi s<2a; then M(0)=2a, attained in the flat inner core. The full compactly supported initial velocity is divergence-free and has finite energy. In the core its exact local expression is (-a*y-s*x/2, a*x-s*y/2,s*z); all positive-order spatial derivatives of omega vanish there, D=0, sigma=s. The full vorticity equation at t=0 yields partial_t omega=2a s e_z. Local classical NS existence for smooth compact data yields an actual initial growth derivative; at least at origin, the vorticity grows immediately, so the global maximum increases above M(0). Changing s to -s (keeping the same small absolute value) leaves the local initial vorticity and all its spatial derivatives identical while reversing the local growth derivative. No persistent location of maximum after t=0 is claimed.

This refutes an unconditional pointwise assertion that strain is absorbed by local vorticity dissipation, even at a flat maximum. It does not refute eventual dynamic collapse, nor supply a singular solution. It also distinguishes a small physical core from a curvature-based width, which is infinite on the plateau. With h-scaled cutoff radii and a,s proportional to nu/h^2, energy is O(nu^2 h), so arbitrarily small core size and energy do not remove this obstruction.

## 4. Replay and admission

The local exact script ran: angular/radial constants, radial swirl identity, local curl equation, potential identity, 4913 radial-cutoff finite rational fixtures, and 4624 scalar absorption comparisons (3189 unabsorbed finite parameter pairs). The last comparisons only test the algebraic sign threshold, not a PDE bound. Symbolic and finite checks do not certify the continuum derivation independently. CI requested for reproducibility. Native CORE NOT_RUN for this adapter; independent continuum review PENDING; global regularity UNKNOWN. Next: derive time-integrated control of the transverse near-alignment budget from full direction evolution, retaining multiple maxima, flat-core, anisotropic and non-self-similar negative controls.
