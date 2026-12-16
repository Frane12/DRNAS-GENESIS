# CORE — R3 near/far first-order maximum record gate
16 Dec 2026. Prewrite HEAD be076cced7ba28b5a75d520858411f3f5f906d6d. Additive alternative to e637d035 and be076cce; not another second derivative or energy-price budget. No bibliographic novelty claim; Biot–Savart geometric depletion is a classical mechanism.

Assume a smooth decaying unforced divergence-free R3 NS prefix, positive attained maximum M=||omega||_infty, sufficient spatial/time derivatives on compact time prefixes and finite initial kinetic energy K0=||u0||_2²/2. Set w=|omega|, e=omega/w, S=sym grad u. On w>0,
    D_t w=w e^T S e+nu Delta w-nu w |grad e|².
At a.e. time where M is differentiable, choose a maximizing x(t); the derivative of w at any such maximizing point equals M' (two-sided comparison with fixed x). Grad w=0 and Delta w<=0 there. Thus
    (log M)'=e^T S e-D, D=nu(-Delta w/M+|grad e|²)>=0.
Measurable maximizing choices on compact prefixes suffice. No moving Hessian inverse or switch acceleration is needed. Pressure cancels under curl, not from the full velocity dynamics; the strain still contains nonlocal interactions.

With r=x-y the signed stretching kernel acting on omega(y) is
    k_e(r)= -3/(4pi) (e.r)(r cross e)/|r|^5.
This follows by differentiating u=(1/4pi) int omega(y) cross r/|r|³ dy in direction e and projecting onto e. The distributional local derivative term is antisymmetric and vanishes in this contraction. Write e^T S e=N_rho+H_rho, the signed principal-value integral inside |r|<rho and the ordinary integral outside, respectively. For any positive rho, rotation invariance and spherical integration give
    ||1_{|r|>=rho} k_e||_2² = (9/(16pi²))*(8pi/15)*(1/(3rho³))=1/(10pi rho³).
The angular factor is int cos²(theta)sin²(theta) dOmega=8pi/15. Exact BigInt rational reduction 72/720=1/10 actually checked. Hence |H_rho|<=||omega||_2/(sqrt(10pi) rho^(3/2)).
By full energy identity nu int_0^T ||omega||_2² dt<=K0. Consequently for measurable positive rho(t)
    int_0^T |H_rho| dt <= sqrt(K0/(10pi nu) * int_0^T rho(t)^(-3) dt).
For fixed rho and finite T this is finite uniformly to a possible breakdown; for variable rho this requires integrable rho^-3. Dimensions: K0 L^5/T², nu L²/T, integral rho^-3 dt T/L³, product dimensionless. N,H,D all 1/T.

Let s=int_0^t M dt, R=1+s. Exact first-order identity:
    log(M(t)/(M(0)R(t))) = G(t)+int_0^t H_rho dt,
    G(t)=int_0^t [N_rho-D-M/R] dt.
At first records t_n with M(t_n)=2^n M(0), a uniform upper bound for G(t_n) on a putative finite breakdown prefix and the finite far bound imply M(t_n)<=C R(t_n), hence M(t)<=2 C R(t) between records. Then t=int ds/M diverges if s diverges. If s finite, standard vorticity continuation applies. Thus this is a sufficient conditional R3 record gate. At a hypothetical finite breakdown, with admissible rho, sup_n G(t_n)=infty. For each completed doubling block the exact signed near demand is
    int_(t_n)^(t_(n+1)) (N_rho-D) dt = log 2 - int_(t_n)^(t_(n+1)) H_rho dt.
Far absolute integrals over disjoint blocks are summable for finite T, so the near demand tends to log 2 on infinite records. This does NOT give a lower bound on physical block durations. In the previous signed log-clock identity, square-adjusted record expression equals 3(G+int H)+a(s)-a(0); controlling the original expression also requires an endpoint slope estimate, which this alternative avoids. Neither gate is shown universally.

An absolute near-field upper bound is
    |N_rho| <= (3/(8pi)) int_{|r|<rho} |omega(y) cross e|/|r|³ dy,
using |e.r| |r cross e|<=|r|²/2. The angular defect vanishes for aligned or anti-aligned neighboring vorticity. A uniform positive Holder modulus yields a finite spatial integral at each smooth time, but time-uniform/integrable bounds are not supplied by smoothness on compact prefixes. No inequality currently absorbs this integral by D, which depends on local derivatives. Nonlocal near-field stretching and the viscosity-direction balance are the precise remaining obstacle. Do not equate this with the independent B_hi/P0 spectral gate; no R3 inference from periodic DNS.

Operational: prior scoped priority runs 49648202110/49648784770/49649696068/49654108754/49660793690 have 14/10/17/12/1 completed successful jobs and the same artifact counts, all listed unexpired. New orchestrator run 49912588715 completed success (proof_chain 153829537890, orchestrate 153830489183, autonomous_research 153830489341; global_clock42_audit 153839314261 skipped), artifacts 17052919887,17052307428,17051893948,17050899484. Read autonomous_research log confirming uploads; archive contents not analyzed. No new DNS, no grid/dt convergence, no numerical pressure residual, no dispatch. Next priority: using available evolved full fields, independently evaluate signed N_rho, H_rho and D at actual record maxima across radii and evolved grids; quantify near-field debit on record blocks, not merely reconstruct N from M'. Global R3 OPEN.
