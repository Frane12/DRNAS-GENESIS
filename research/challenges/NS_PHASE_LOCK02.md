# NS PHASE-LOCK02 — refeeding and cumulative deficit

Stacked on PHASE-LOCK01 exact commit fed481eac688355c5fb7397af5abeed895ed61d5, completed run 47324767839. PHASE-LOCK01 did not persist the Fourier state. This campaign replays the original initial data and identical base/box output schedule through t=.01, then continues the same computed state without resetting through t=.5 (50 times the original physical horizon). The parent reference phase integrals are checked on all eight corresponding original base/box configurations. This is not a new independent holdout.

## Mathematical obligation

Viscosity 1, no forcing. Set tau=1-t, s=-log(tau), B=p+|u|²/2, W=erf(y/2)/y+1/(2+y²). The similarity horizon T=1 is a coordinate choice, NOT a known singular time. For the uncut whole-space smooth solution the previous exact balance is H_s+J+D=F, with D=-(1/2)int (L W2)|U|² >= H2/4. The phase budget gamma chi² A=F_+²/(2H2) where defined. More generally, if sup_{S} int_{s0}^S (F-D) ds is finite, then the balance and H>=0 imply int_{s0}^infinity J ds finite. For appropriate suitable solutions the previous scaled dissipation argument then supplies local regularity. Neither sufficient condition has been proved for arbitrary data.

For the periodic finite-box diagnostic, use a physical radial cutoff zeta=1 on r<=1, zero for r>=1.5, quintic 1-10a³+15a⁴-6a⁵ on a=2(r-1) in between. Let phi=zeta tau^(-1/2) W(r/sqrt(tau)). The continuous physical local energy identity gives

H_s+J+D=F_raw+C_cut,
C_cut=int [sqrt(tau) W zeta' B u_r + |u|²/2 (2 W' zeta' + sqrt(tau) W Delta zeta)] dx.

Here H=1/(2 sqrt(tau)) int zeta W |u|², J=sqrt(tau) int zeta W |grad u|², D=1/(2 sqrt(tau)) int zeta (-L W2)|u|², F_raw=int zeta W' B u_r. The cutoff is supported strictly inside each box. The numerical spherical centering is approximate; report F_raw-F_centered and use the raw flux in the balance. Explicitly record the cutoff contribution and the finite-quadrature residual H(b)-H(a)+int(J+D-F_raw-C_cut) ds. Do not equate transport out of the selected ball with viscous loss. No rigorous enclosure of these numerical quadratures or residual is claimed.

The separate algebra job verifies the weight and cutoff differentiation, the phase/Young identities and scalar delayed-tail controls. A constant continuation and an integrable continuation can share a finite prefix of the scalar balance. Neither is asserted to be a PDE solution; finite data cannot certify an infinite tail. This is an algebraic review, not independent human theorem validation.

## Numerical matrix

Six initial conditions: the four PHASE-LOCK01 signs/amplitudes -300,-100,+100,+300 and two composites of the -300 central profile with a translated, rotated compact companion of amplitude -200 or +200 (center (0.85,0,0), support radius .8, axis (1,1,1)/sqrt(3)). These are interacting solenoidal profiles, not an asserted decomposition into isolated coherent vortices. Same fixed diagnostic center at origin, not a tracked Lagrangian center.

Four settings per scenario: base 48³ on [-2,2]³; space 64³ on [-2,2]³; box 72³ on [-3,3]³ at the base dx; time 48³ on [-2,2]³ at half the base dt cap and CFL factor. All dealiased, pressure determined by the projected rotational NS form, no imposed pressure, no forcing. Base dt cap .0005 through the common prefix, .0025 afterwards; adaptive advective CFL .15. The refined setting halves both. Dense scheduled outputs through .5; no interpolation of an entire infinite tail. Report paired differences rather than treating resolution variants as independent samples. Full trajectories at scheduled times are retained in artifacts.

Measure phase budget, signed raw/centered feeding, J,D, cutoff exchange, cumulative deficit, energy, enstrophy, maximum sampled vorticity, divergence and spectral Bernoulli Poisson residual. Positive re-entry after a prior positive episode and intervening nonpositive sampled values is a diagnostic only, with explicit relative flux threshold. Missing sign changes between samples and moving centers are limitations. Integrate in s over windows [0,.01], [.01,.05], [.05,.1], [.1,.25], [.25,.5]. Report final-window quantities separately. Positive sampled deficit or a quiet final window does not imply future regularity. Pressure residual tests the discrete Poisson relation only, not the full continuum equation.

## Gates

- R3 global regularity UNKNOWN, regardless of workflow color.
- Results labeled T3_FINITE_BOX_EMPIRICAL_ONLY. Larger periodic boxes do not prove whole-space convergence.
- Prefix replays compare parent observations but no separate statistical confidence interval.
- Next: use any observed refeeding to design adversarial tests; if apparent decay survives paired refinement, attempt non-resetting R3 continuum residual certificates and an analytic infinite-tail criterion.
- No changes to main, CORE registry, existing workflows or automatic merges. Independent review before integration.
