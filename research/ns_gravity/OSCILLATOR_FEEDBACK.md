# NS-GRAV-15 — stretching oscillator and signed pressure work

Continuation of NS-GRAV-14. Smooth unforced incompressible periodic 3D Navier–Stokes, viscosity nu>0. Use density-normalized pressure p, A=grad u, S=sym A, Omega=skew A, w=curl u, H=Hess p, L=D_t-nu Delta, b=S w and C=sum_j (partial_j S)(partial_j w). No new constitutive law.

## Exact reduction

L w=b. Because L S=-S^2-Omega^2-H and Omega w=0, the product rule gives L b=-H w-2 nu C. Hence L^2 w=-H w-2 nu C. This is an oscillator analogy, not a closed linear oscillator: H and C depend on u and the evolving field. The inviscid material counterpart D_t^2 w=-H w is known. For pressureless Newtonian gravity, along two neighboring material paths the deformation gradient satisfies D_t^2 F=-(Hess Phi)F; the analogy is the Hessian feedback, not equivalent PDEs.

Define volume-normalized Z=<|w|^2>/2, B=<|b|^2>/2, P=<w·b>, Qp=-<b·H w>, Qv=-2nu<b·C>. For a fixed time scale tau>0, F_tau=Z+tau^2 B. The exact periodic balance is

F_tau'=P+tau^2(Qp+Qv)-nu(<|grad w|^2>+tau^2<|grad b|^2>).

Young: P<=F_tau/tau. If integral_0^T [tau^2(Qp+Qv)]_+/F_tau dt is finite (ratio zero at the trivial zero-vorticity state), Gronwall bounds F_tau and therefore Z. Standard periodic H1 continuation extends a smooth solution beyond finite T. Also sufficient is integrability of the unnormalized positive source. These are conditional criteria only: the required integrability does not follow from the energy identity alone. No global theorem or novelty claim. The signs are taken AFTER spatial integration, retaining cancellation. tau=1 is a nondimensional diagnostic choice in the example.

## Exact NEMESIS counterexample

Initial four Fourier modes (k, amplitude, wave):
- (0,1,1), (-1,-2,2), cos
- (1,0,0), (0,0,2), sin
- (1,1,0), (-2,2,-1), sin
- (1,1,1), (2,-2,0), cos

At nu=1/100 and tau=1, exact Gaussian-rational Fourier convolution gives E=15/2, Z=16, B=225/4, P=-3, Qp=-19/2, Qv=0, dissipation=136/25 and F'= -897/50. The full untruncated initial-time equations for w and b and integrated F balance have exactly zero residual. Under u->-u, w and P,Qp change sign, while b,H,C,Qv and dissipation are invariant. Thus F'=353/50 for the reversed field. Both fields are admissible smooth periodic initial data and share the initial spectrum; there is no universal negative pressure-work sign. No claim about future blow-up or regularity of these particular data.

## Reanalysis of NS-GRAV-14 (not new DNS)

Existing material pair label 30, N64, t in [2.8,5]: integrated contributions to D_t alpha are -0.04677635 (self-quadratic), +0.06492701 (turning), -0.25113418 (pressure), -0.01737205 (viscous), sum -0.25035557; observed delta alpha=-0.26473142, discrepancy -0.01437585. On N32 and N48 the pressure integrals are -0.25453340 and -0.24600323 respectively, but total alpha budget residuals are +0.10945258 and +0.05094264. Pressure is the largest negative integrated term in this post-selected episode, not a sufficient causal explanation. On the shared time window [0,5], with a sampled interior peak, rise>=15%, final amplitude<=90% of peak, 4 targets (labels 19,30,33,34) meet the criteria on all 3 grids; pressure term at peak is negative for all 4 on all grids. N32 and N48 each also select label 16; N64 does not. Correlated exploratory samples, same TG initial condition, no population inference or continuum convergence proof. Next test pressure work and signed viscous cross term together over varied initial fields and resolutions.

## Unified CORE
python3 drnas.py --file research/ns_gravity/oscillator_portfolio.json --seconds 180

The independent exact Fourier audit was executed locally. The new CORE portfolio is prepared, not yet executed or NHC-certified. The conditional PDE proof is analytical and not a registered CORE claim. Preserve UNKNOWN results and avoid extrapolating a single growth-decay episode into a universal periodic cycle.
