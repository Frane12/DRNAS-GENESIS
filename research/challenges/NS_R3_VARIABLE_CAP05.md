# R3 VARIABLE-CAP05 — nonlinear scalar integrating factor with full residual reserve

Research proof adapter for open obligations #118 and #153, stacked on #231 at exact head 22e0659a90eff077f99ba66143e84f2903f5a0af (dedicated and common CI successful). Not a new native experiment, route activation or universal theorem. Parent analytic review remains pending. Domain: unforced incompressible R3, nu>0, smooth finite-energy solenoidal data and reference, with the same Fourier normalization and continuation premises as #118. No T3 inference. No claimed literature-wide novelty.

## Full residual inequality and variable cap
For a prescribed smooth reference v defined on the desired horizon, let w=u-v, X=X_-1(w), Y=X_1(w), V=X_0(v), r=X_-1(v_t-nu Delta v+P div(v tensor v)). Assume a priori J>=integral V^2 and F>=integral r on that horizon, and integral X_1(v) finite on finite intervals. These bounds refer only to the independently prescribed reference. X(0)<=epsilon.
The symmetric Leray symbol in #231 is bounded by |xi| |a| |b|/2 by parallel/perpendicular splitting and two-term Cauchy-Schwarz, with complex absolute values. Using the full symmetric convolution, Cauchy-Schwarz X_0(w)^2<=XY gives
  X' + nu Y <= XY/2 + V sqrt(XY) + r.
No discarded output frequencies or linearized replacement for the PDE. This inequality is on existing smooth prefixes, with the standard norm-derivative/regularization justification from #118.

When X<2nu, exact completion of the square yields
  X' <= V^2 X/[4(nu-X/2)] + r.
Define B(t)=F-integral_0^t r(s)ds >=0 and W=X+B. This is a residual reserve, not cancellation of the unknown nonlinear solution. W(0)<=epsilon+F. While W<2nu, monotonicity of X/(nu-X/2) gives
  W' <= V^2 W/[4(nu-W/2)].
Define h(W)=W exp(-W/(2nu)). On [0,2nu) its derivative is nonnegative, so
  (h(W))' <= V^2 h(W)/(4nu).
Consequently h(W(t))<=h(epsilon+F) exp(J/(4nu)). This transformation remains valid at W=0, without dividing by W. The sufficient condition is
  z=(epsilon+F)/(2nu) in [0,1), j=J/(4nu),
  z exp(1-z+j)<1.
Indeed h(2nu)=2nu/e, and a strict bound below it prevents a first crossing and gives a uniform W<=b<2nu from the increasing branch of h. No Lambert W implementation is required. With d=nu-b/2>0 the original inequality now gives
  X'+(d/2)Y <= V^2 X/(2d)+r.
Integration provides integral Y finite, hence integral ||grad u||inf finite on finite horizons by the reference premise. Standard smooth Sobolev continuation applies. For J,F bounded over [0,infinity) this is an all-time sufficient neighborhood result. For a finite reference horizon it is a finite-prefix result only. All accumulated initial/terminal error must be carried at any handoff; one may not reset B or X and reuse spent residual budget. This is not a bound for an arbitrary v with unknown global regularity, or a proof that such references cover all data.

## Exact comparison
With the same polarized differential inequality, any fixed cap b=2nu c, 0<c<1, and positive dissipation reserve gives the unweighted sufficient condition z<c exp(-j/(1-c)) (this is the limiting best Young allocation at that cap, so it bounds all strict allocations). For j>0 the maximum over c is attained at the unique c in (0,1) with (1-c)^2=jc. For z>0 meeting the fixed-cap test, integrate (1-x)/x from z to c: the result is at least (1-c)log(c/z)>j. Hence log z-z+j<log c-c<=-1 and the new test holds. At the maximum fixed-cap radius the same conclusion is strict for j>0 because z<c and the integrand inequality is strict on (z,c). This improves every unweighted fixed-cap choice at the same J,F; no claim of dominance over differently constructed references, exact time-weighted residual methods or all literature criteria. Report gains for the total admissible budget epsilon+F, not as measured perturbation errors or an arbitrary-data radius.

## Concrete non-small R3 neighborhood
Use #118's heat packet construction with nu=1, M=8, gamma=2^-24, delta=gamma^2, marginal and polarization assumptions unchanged. Its complete residual envelope and heat norm bound are
  J<=32(1+delta)^2<33,
  F<=32(1+delta)[4gamma(1+delta)+3delta/gamma]<1/50000.
The arithmetic test certifies epsilon=1/10000, z=3/50000, j=33/4. The resulting neighborhood has X_-1(u0)>=8/3-1/10000>2, outside even the polarized small-data sufficient ball. At this same upper J=33 the optimum unweighted fixed-cap normalized total radius is <=2805/268435456; even F=0 cannot admit epsilon=1/10000 using that bound. The new normalized total threshold is >25802/268435456, a certified ratio >9.1985 against that optimized fixed-cap bound. The packet bandwidth is very narrow and these are sufficient radii, not measured basins of attraction. No broad-spectrum coverage assertion.

## Explicit all-center CKN consequence for the packet
For the same packet z=3/50000, j=33/4, the stronger strict check z exp(c-z+j)<c with c=1/3 holds by the exact exponential upper bound (left side <0.321). Therefore W<2/3 and d=nu-b/2=2/3 for nu=1. Integrate X'+(d/2)Y<=V^2 X/(2d)+r without discarding the initial error: integral Y<= (2/d)(epsilon+F+bJ/(2d)) <=1237509/25000=49.50036. For the heat reference integral X_1(v)=X_-1(v(0))/nu<=8(1+delta)<9. Thus integral ||grad u||inf<59 over all time. The exact vorticity energy inequality yields ||omega(t)||_2^2<=||omega(0)||_2^2 exp(118). Incompressibility on R3 gives ||grad u||_2^2=||omega||_2^2. Consequently for every center and every backward cylinder contained in t>=0, D_z(r)<=exp(118)||omega(0)||_2^2 r (nu=1). This very conservative explicit all-time bound is for this sufficient neighborhood only; it is not a measured local maximum, a simulated trajectory, or an arbitrary-data estimate.

## Exact finite arithmetic and review boundary
The JS adapter uses outward integer bounds for the exponential series through term 96 and a geometric upper tail (argument <=16 in this panel), and strict rational root brackets. Actual local execution: seven clock rows, 256 exact Young-square and 256 monotonicity fixtures, eight boundary/adverse controls. Independent Python Fraction replay of the seven emitted rows, the original packet envelope and strict-boundary controls also passed locally. It recomputes the optimum cap bracket with a finer denominator and exact rational exponent bounds, not the JS rounded recurrence. CI is PR-only arithmetic regression, not a new research campaign. Equality, over-cap entries and an understated residual reserve are not accepted as a PDE proof. The candidate 0.1 at j=1 passes, whereas 0.3 fails; an omitted residual can therefore flip admission. The analytic implication and admissible reference hypotheses still require independent mathematical review. No native admission decision, actual trajectory, NHC registration, changes to prior certificates, main, registry, scheduler or ledger. Existing CORE gate required before any activation. Universal regularity UNKNOWN.

External check 2026-12-05: Alpoge–Buckmaster repo revision ad53419de079eb8f95f60313473374624a348546 unchanged from Nov 20; lean/NOTICE explicitly supplies neither numerical certificate nor cell data. CLAIMED/PENDING, no Lean/profile replay. This restricted-data criterion is compatible with a putative unforced R3 blowup outside these neighborhoods; it neither excludes nor establishes their proposed orbit. No inference from forced or fractional systems.
