# NS RAMP-FLUX32 — continuous spectral weight and long vortex evolution

Research only, unforced smooth incompressible R3, nu>0. Source: merged CLOSURE29
#172 (ae76402027eede6afcf24f2faedaf8788935c83d), independent analytical follow-ups
RECORD-CUTOFF30 #173 (330b43d5690ddfcfc6f307c5297bc4a75d6f2809) and
SIGNED-TRIAD31 #174 (6ea851785fdd6d37f56da7d983315d3fa45a396e).
No import of unmerged code. No new cadence, memory, or production registration.

## Ramp instead of a discontinuous high-band weight

Let E=||u||_2^2/2, Z=||curl u||_2^2/2, L(t)=max_{s<=t} Z(s).
Use the same unitary R3 Fourier convention and strain tail lemma as
CLOSURE29. Choose R(t) the largest dyadic positive radius satisfying
(2R)^3<=kappa^2(Z_*+L(t)), with Z_*, kappa positive. On each compact
smooth prefix this is a locally finitely switching nondecreasing radius.
Only on record-growth times, where Z=L and L'=Z', does the original
instantaneous cutoff constraint hold.

For squared frequency x set w_R(x)=(x-R^2)_+ and define
H=1/2 integral w_R(|k|^2)|uhat(k)|^2 dk.
Then H_{2R}<=4H/3, since w_R(x)>=3x/4 for x>=4R^2.
Use the CLOSURE29 lemma with cutoff 2R and the threshold
M=kappa(Z_*+Z)+342 H^2/nu^3: 342>=192*(4/3)^2.
On record-growth times the strain-tail hypothesis is satisfied, and
Z'<=2 M Z-nu D/2. Off the record set L'=0 almost everywhere.
Therefore on each existing smooth prefix,

    log((Z_*+L(T))/(Z_*+Z(0))) <= kappa E(0)/nu + (684/nu^3) int_0^T H^2 dt.

For fixed R, let G=1/2 integral |k|^2 w_R(|k|^2)|uhat(k)|^2 dk.
Let N_R denote the real pairing of the same weight with the projected
nonlinear velocity RHS. Then H'=N_R-2nu G, G>=R^2 H. Pressure pairing
vanishes by solenoidality, without ignoring its role in the local
strain evolution. F=H^2/(2R^2) is nonincreasing at a radius increase
at the same velocity, so the exact CLOSURE29 storage argument yields

    2nu int_0^T H^2 dt <= F(0) + W(T),
    W(T)=int_0^T H N_R/R^2 dt.

A uniform upper bound for W along prefixes approaching a finite maximal
endpoint suffices for standard H1 continuation. No such bound is
established in this module.

The improvement over sharp weights is the global pointwise difference
bound, INCLUDING crossings of R:
    |w_R(|k|^2)-w_R(|q|^2)| <= ||k|^2-|q|^2|
                            <= |p| (|k|+|q|),  k=p+q.
The first inequality is the 1-Lipschitz property of positive part.
Using SIGNED-TRIAD31's antisymmetric advection pairing,
N_R=1/2 integral (w_R(|k|^2)-w_R(|q|^2)) T(p,q,k), with common Fourier
normalization. This removes the discontinuous cross-cutoff weight
obstruction but does not bound the high-high nonlinear interactions.
The weight is continuous (not differentiable at threshold), and the
argument does not differentiate it in frequency. The ramp may enlarge
the monitored tail relative to the hard cutoff and the continuation
constant is worse; no universal quantitative superiority is claimed.
All manipulations hold on smooth sufficiently decaying prefixes for
which the pairings are justified, or by appropriate norm approximation.
The analytic continuation argument still requires independent review.

## Exact finite scope

Three rational radii and seven squared-frequency ratios per endpoint:
147 paired weights. Check Lipschitz bound, monotonicity on increasing
radius, domination of the hard tail at 2R and an explicit sharp crossing
failure. Separate arithmetic replay, native CORE finite SAT/UNSAT,
tamper tests. The continuous positive-part inequality follows from
its elementary case split, not from finite UNSAT.

## Independent longer periodic proxy

Reconstruct the EXACT SAME concentration initial profile as CLOSURE29:
2.5 TG + .7 ABC + .5 cyclic frequency-3 velocity, nu=.01, volume-normalized
periodic [0,2pi]^3. E0=1.70375, Z0=4.76625. Independent rotational
form P(u cross omega), fully 2/3 dealiased RK4, CFL/viscous step cap,
fixed sample times through t=4. Compare with CLOSURE29 t=.5 values,
N=32 time refinement and N=48,64 space refinement.
Use sampled peak enstrophy for a monotone dyadic radius, switching only
at step endpoints; exact same-state storage jumps, signed ramp transfer,
dissipation and high-tail integral with RK4-stage quadrature. Archive
sampled net enstrophy production, peak, sign crossing brackets,
tail near dealias boundary, energy/storage defects. At sample points
independently compare physical vortex stretching with spectral production.
No threshold for continuous trajectory or whole-space theorem is
inferred from floating numbers. Collector reports convergence and a
qualified sampled crossing only if both finest grids agree within
declared thresholds. A failure to find a crossing is UNKNOWN, not a
proof of growth forever. No new schedule, no production registry,
no NHC theorem promotion or CDCL fallback.
