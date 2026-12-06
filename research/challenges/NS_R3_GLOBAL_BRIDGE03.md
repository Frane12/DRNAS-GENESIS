# NS R3 GLOBAL-BRIDGE03 — incompressible adjoint concentration budget

Manual continuation of #291 and #292 (head d79d03a2e5989fb02106eb8a437a3d816eab81b2, run 47655223974 exact arithmetic PASS). No changes to main, active registry, proof memory, scheduler, prior certificates or running workers. No novelty or universal regularity claim. Same unforced smooth finite-energy incompressible NS solution on R3, nu>0, smooth H^s prefixes with adequate higher regularity and decay, fixed truncation Lambda>0. T is a hypothetical finite first maximal time. All continuum derivations await independent review.

## 1. Exact local signed production, all geometry retained
Write q=|omega|, xi=omega/q when q>0, S=(grad u+grad u^T)/2 and f=f_Lambda from the K-POTENTIAL campaign (q^2/(2 sqrt Lambda) below Lambda, (2/3)q^(3/2)-Lambda^(3/2)/6 above). Then
  (partial_t+u dot grad-nu Delta)f = G,
  G=q f'(q) xi^T S xi - nu f''(q)|grad q|^2 - nu q f'(q)|grad xi|^2.
The two dissipative terms are nonnegative. At zeros use the smooth quadratic composition in omega, so the combined dissipation there is nu |grad omega|^2/sqrt Lambda; do not evaluate xi at zeros. f is C1 and piecewise C2 with locally Lipschitz first derivative. Chain rule in the a.e./distributional sense or smooth approximation: the jump of the second derivative at Lambda introduces no delta since f' is continuous. On the level set q=Lambda, the weak gradient of q vanishes a.e. Retain the full signed pointwise production minus both dissipations before taking positive parts; G is not the integrated geometric source of K-POTENTIAL.

Define the nonnegative high-region net source
  A(t,x)=1_{q>Lambda} [q^(3/2) xi^T S xi - (nu/2) q^(-1/2)|grad q|^2 - nu q^(3/2)|grad xi|^2]_+.
Then G_+ <= A + Lambda^(3/2)|S|, since q f'=q^2/sqrt Lambda <=Lambda^(3/2) in the low region and the discarded dissipation is nonnegative.

## 2. Adjoint argument eliminates boundary transport without fixed centers
For nonnegative measurable h define C_v(h)=sup_{|E|<=v} int_E h for v>0 (Lebesgue volume). Equivalently sup over 0<=psi<=1, int psi<=v, by layer cake or decreasing rearrangement. Fix any t0<t<T and terminal finite-volume set E. Solve backward
  partial_s psi+u(s) dot grad psi+nu Delta psi=0, psi(t)=1_E.
On each compact regular prefix, in reverse time this is a forward parabolic equation with divergence-free drift, bounded coefficients; positivity, maximum principle, integrable data and conservative kernel (or approximation by smooth compact tests and spatial cutoffs) yield 0<=psi<=1, int psi=|E|. Pair the exact local f equation against this adjoint. Smooth approximations to 1_E and spatial exhaustion justify the pairing because f<=q^2/(2 sqrt Lambda) is integrable on each prefix, G integrable there, and drift bounded there. No bound on ||u||inf uniform as t->T is needed. Thus
  int_E f(t) = int psi(t0) f(t0)+int_(t0)^t int psi(s) G(s) ds
            <= C_v(f(t0))+int_(t0)^t C_v(G_+(s)) ds.
Taking supremum over all E with volume <=v and using the low-region bound,
  C_v(f(t)) <= C_v(f(t0)) + int_(t0)^t C_v(A(s)) ds
      + Lambda^(3/2) sqrt(v) sqrt((T-t0) int_(t0)^T ||S||_2^2 ds).
The last factor is finite by ordinary energy equality and ||S||_2^2<=||grad u||_2^2. In particular it vanishes as v->0. The positive high source retains the cancellation of stretch and BOTH viscous terms at the same point. No fixed axis, moving-ball transport approximation, or sign assumption. All spatial motion is in the actual adjoint, not discarded.

## 3. Sufficient criterion and contraposition (K/Z/B -> P/G)
If for some fixed volume v0>0
   int_(t0)^T C_v0(A(s)) ds < infinity,
then for each regular s<T, A(s) is integrable on R3 (e.g. H^s smooth finite-energy prefix), hence C_v(A(s))->0 as v->0. Dominated convergence with the v0 integral, the integrability of f(t0), and section 2 imply
   lim_(v->0) sup_(t0<=t<T) C_v(f(t)) = 0.
This controls local Q_Lambda of #292 at EVERY center, including time-varying centers, since Q<=int_B f. The reviewed #292/#289 first-speed-doubling implication (or a separately justified continuation theorem from this tightness) would therefore exclude T as a first finite breakdown. Conversely, if those upstream implications hold, every first finite singularity forces int C_v0(A) ds=infinity for every v0>0. This is a new conditional concentration-budget gate, not a proof of its premise. It is not necessary to bound the total global positive production if it is diffuse in space. Also, the criterion with concentration over all measurable sets is stronger than merely controlling a single ball. Never infer the integral from a finite number of windows or compare A to the K potential without a proof.

A stronger but convenient sufficient input is A <= a(t) f + b(t,x), a>=0 time-integrable and b>=0 with int C_v0(b) finite. Use section 2 with C_v(a f)=a C_v(f), Gronwall uniformly over each finite prefix, then dominated convergence. This gives another precise handoff for K-POTENTIAL/Z-COLLAPSE: split the ACTUAL high signed source into integrable proportional production and a spatially nonconcentrating remainder. No such split has been proved universally. B must relate its signed pressure work to A or this decomposition, not identify them.

## 4. NEMESIS exact scalar control (not an NS trajectory)
With nu=1, zero drift and tau=T-t=a^2, consider h=a^(-3) exp(-|x|^2/a^2). Its mass is constant and local mass concentrates as tau->0. Direct differentiation yields
  (partial_t-Delta)h=a^(-5)(15/2-5|x/a|^2) exp(-|x/a|^2).
For every v0>0 the support of the positive source eventually fits into a ball of volume v0. Its spatial integral is a fixed positive multiple of a^(-2), so int C_v0(source_+) dt diverges logarithmically. Yet int h^(4/3) dx is a constant times a^(-1), time-integrable, analogous to the ordinary enstrophy budget for critical q^(3/2). This is an exact forced scalar solution, NOT an unforced incompressible NS solution and not an example of its actual vortex stretching. It rules out claiming that mass control or this ordinary dissipation-style bound by itself makes the concentration budget finite. It demonstrates why the full production/dissipation dynamics are essential.

## 5. Scope and handoff
Local script executed: 2048 concentration fixtures with exact rational doubly stochastic matrices, 256 deliberately nonconservative negative controls, 257 low-region coefficient fixtures, 1 Gaussian symbolic and 2 exact power identities. Source SHA256 557d0e639a92e0f51ce567d2fe5bb911cd6149dbcfc1e32914b329823889deec. Finite tests only, not a PDE solver or proof verifier; native CORE NOT_RUN. The analytic adjoint argument supplies the continuum candidate. Independently audit all chain rule/pairing assumptions, #292/#289 dependencies, and global continuation. Next attack: derive a bound on int C_v0(A) or the signed decomposition from the same actual NS trajectory, with critical scaling, recurrent flow and multiple centers as adversaries. No admission or merge. Global regularity UNKNOWN.
