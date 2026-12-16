# CORE — lifetime of a high-vorticity excursion: stopped diffusion and renewal
16 Dec 2026. A local-vorticity route requested by the researcher, not another kinetic-energy or cubic P0 bound. Actual prewrite main 00265b3edc4e62224f8d96d14b6287122db3f1c9; prior VORTEX-DECAY02 (356062e10), vector bending (0cc5d6e), and EVENT-LEDGER26 inspected. Preserve their findings and the concurrent retained-state replay. The probabilistic representation below is standard scalar stopped Feynman–Kac reasoning applied to the full NS amplitude; no claim of bibliographic novelty, unconditional regularity or new simulation.

## 1. Exact local equation, all geometry retained
For a smooth unforced solenoidal NS solution on R3 (or T3), let omega=curl u, w=|omega|, xi=omega/w on w>0, S=sym grad u. Then
    (partial_t+u.grad-nu Delta)w = q w,
    q=xi.S xi - nu |grad xi|².
The direction-gradient term is nonpositive, whereas scalar diffusion can have either sign at a material particle. At a spatial maximum of w the complete local viscous loss is d=nu(|grad xi|²-Delta w/w)>=0. Pressure is not separately present in curl NS; it is retained through the full velocity/strain dynamics. These identities are not a claim that q is negative, that every coherent vortex has a uniquely defined lifetime, or that it vanishes in finite time.

## 2. Exact excursion lifetime identity with arbitrary peak handoff
Assume smooth bounded derivatives on each finite smooth prefix, decaying sufficiently for a finite attained maximum M(t)=sup_x w(x,t) on R3 (or use the compact torus). Fix m>0 and s with M(s)<=m. Suppose w(x,t)>m, t>s. In the high-vorticity spacetime set w>m, start a backward diffusion X_r at x with
    dX_r=-u(X_r,t-r) dr+sqrt(2nu) dW_r.
Stop at tau=min(t-s, first r with w(X_r,t-r)<=m). By continuity, w(X_tau,t-tau)=m: if the path has not exited earlier, the initial slice satisfies M(s)<=m. On the compact time prefix q is bounded inside w>=m by smoothness and m>0. Ito's formula gives drift -q w for w(X_r,t-r). Multiplication by exp(int_0^r q(X_h,t-h)dh) cancels the drift. Optional stopping is justified by bounded coefficients, bounded w and finite stopping time on this prefix. Therefore exactly
    w(x,t)/m = E_x,t exp(int_0^tau q(X_r,t-r) dr).
No angular division at zero, no assumption of a persistent maximum branch, no assumption of monotone w. Diffusion here is a mathematical representation of viscous NS, not a literal Brownian trajectory of a deterministic material vortex. It can cross between structures before exiting the high-vorticity set. The spatial scalar diffusion is represented by the stopping process and must NOT be subtracted a second time inside q.

At an actual first hit M(t_n)=m_n=2^n M(0), M(t_(n+1))=2m_n, take s=t_n, t=t_(n+1) and x at a maximum. Then
    E exp(int_0^tau q dr)=2.
This is a necessary identity for every completed maximum-vorticity doubling, irrespective of switching of the maximizing point. It is not the previous enstrophy record and is not inferred from kinetic energy. Bounded maximum vorticity on a finite prefix permits standard H1 continuation: Y=||omega||², Y'<=2 M ||S||2 ||omega||2<=2 M Y (discard viscosity), then the usual local H1 lifespan estimate. Thus excluding all sufficiently late completed maximum records would exclude finite-time breakdown for the smooth initial class in question.

## 3. Concrete conditional local lifetime criterion
For every sufficiently late hypothetical completed record, assume uniformly over its relevant backward starting maxima (or more strongly all points in the excursion):
    q_+ <= A m_n on the traversed high-vorticity set, with fixed A>=0,
    P(m_n tau>r) <= C exp(-lambda r), for r>=0,
where C>=1, lambda>A are uniform dimensionless constants. This is a tail of the *backward diffusion exit time*, not a deterministic particle lifetime. Since int q<=A m_n tau, the tail integral identity for nonnegative random variables gives
    E exp(int q) <= 1+A int_0^infty exp(A r) P(m_n tau>r) dr
                 <=1+AC/(lambda-A).
If A=0 the bound is 1. If A>0 and lambda>A(1+C), the bound is strictly less than 2, contradicting a completed doubling. This is a sufficient criterion without a kinetic-energy constraint beyond the usual smooth-data setting. The two uniform premises are NOT proved. A short physical lifetime alone is insufficient without comparing it to the rate of amplification, and separate cores can hand off. One may instead work directly on the signed exposure expectation without the stronger separate tail and pointwise assumptions. Units: w,q,m t^-1, tau t, A,C,lambda dimensionless, exponent dimensionless, nu L²/t. The stopped representation also holds on fixed finite smooth prefixes if eventual regularity is unknown.

## 4. Existing numerical evidence and a targeted nonduplicate next step
VORTEX-DECAY02, same stationary material center, nu=.01, cutoff equivalent to 256³ and dt=.005: t=.50,.60,.68,.80; stretching alpha=3.351,3.364,3.315,3.114 and complete local viscous loss d=2.057,2.774,3.321,3.976. Peak handoff near .490-.495; slope zero near .67918. From .50 to .68 the same center grows 12.56%; pressure at .68 contributes positively to relative second acceleration while net viscous contribution is negative and larger. This is existing T3 evidence, not a new experiment, not evidence that q itself became negative, and not a measurement of the stopped-diffusion lifetime distribution. The older exact adverse concavity example is retained; no universal sign inferred from this case. No new Actions run, log/artifact replay or numerical R3 simulation claimed in this note.

Next priority: using existing full-state archives with adequate temporal coverage, define first-hit max-vorticity levels and reconstruct w,q including direction gradients and separately Galerkin defects. Evaluate stopped-excursion survival and weighted amplification, via backward diffusion or the equivalent killed parabolic problem. Match N and dt, distinguish truncated observation windows, and track multiple components/handoffs. Compare different initial geometries and scale-normalized lifetimes rather than repeating an energy ledger. Finite samples cannot certify uniform tails or rare amplification events. If existing accepted-step fields are insufficient, instrument only these missing observables in the existing worker. Global R3 OPEN.
