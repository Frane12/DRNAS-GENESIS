# CORE — maximum-vorticity intrinsic clock: motion correction and a critical weighted gate
16 Dec 2026. Start/prewrite HEAD 7fc43221fa478e0548a49719f6b99efca076508e. Additive continuation of local stall/restart and of the earlier stopped-diffusion lifetime criterion (8d3056dc); not another energy budget. Reviewed orchestrator REV3.16 c9b6f912 and index 48562b53; its distinct signed high-output harmonic energy-price gate is unchanged. No bibliographic novelty claim.

## 1. Exact peak-motion correction, from the full equations
For a smooth unforced solenoidal NS prefix let w=|curl u|, M(t)=sup_x w(x,t)>0, D=partial_t+u.grad. On a smooth branch of nondegenerate spatial maxima x(t), w>0, write B=Hess_x w(x(t),t)<0. Differentiating grad w(x(t),t)=0 gives x'=-B^{-1}grad w_t, and hence
    M'=D w,
    M''=D²w - (grad D w)^T B^{-1} (grad D w).
All quantities evaluated at the moving peak. Indeed grad D w=grad w_t+B u at the peak, while D²w=w_tt+2 u.grad w_t+u^T B u there. Thus the extra term C_move=-(grad D w)^T B^{-1}grad D w >=0. It is not a viscous loss or a pressure term: it is the acceleration due to following a spatial extremum instead of a material particle. Its units are t^-3, the same as M''. In the previous local identity, D²w=w[|D xi|²-xi.Hess(p)xi]+nu xi.V, so the exact normalized peak acceleration is
    F = M''/M³ = [|D xi|²-xi.Hess(p)xi]/M² + nu xi.V/M³ + C_move/M³.
V retains the full viscous and transport commutator terms of 7fc4322. All pressure signs are kept. This formula requires the nondegenerate smooth maximum branch; do not invert B at a degenerate or switching maximum. At a transverse switch of two peak branches, the maximum has an upward derivative jump, which must be included as positive acceleration measure. Thus even a pointwise restoring material acceleration estimate alone need not control the global maximum.

## 2. Exact NS control: movement matters even in a regular shear
On (2pi T)^3 take u=(U(y,t),0,0), pressure spatially constant, U_t=nu U_yy and -U_y(y,0)=f(y)=cos y+(1/4)cos 2y+(1/16)(sin 2y-2 sin y). This is an exact smooth 3D periodic NS solution with zero nonlinear transport. The zero-mean f defines a periodic U. Since f(y)<=5/4-(7/8)(1-cos y), and f(y)>=-3/4-1/4=-1, the absolute vorticity maximum at t=0 is 5/4, attained only at y=0 modulo 2pi (flat in x,z). The restricted y peak is nondegenerate and persists for small positive times. Derivatives there are f'=0, f''=-2, f'''=-3/8, f''''=5. The material trajectory stays at its y, but the peak moves in y:
    M'(0)=-2nu, y_peak'(0)=-3nu/16,
    D²w(0)=5nu²,
    M''(0)=(5+9/128)nu² = (649/128)nu².
The movement correction normalized by M³ is (9/250)nu² in the chosen dimensionless length and initial rate units. Verified all these rational derivative and correction coefficients with actual JS BigInt arithmetic (no numerical PDE step). The 1D peak formula suffices despite flat x,z; no inverse of a singular 3D Hessian was used. This is a regular, decaying periodic shear, not a singularity example or an R3 finite-energy control. It disproves identifying material and peak acceleration even when no pressure or vortex stretching is present.

## 3. Exact maximum clock including switching; sufficient R3 gate
On a smooth decaying R3 prefix (or smooth T3), assume positive M, bounded spatial and time derivatives on each compact time subinterval and attainment of positive maxima. For nontrivial R3 data with sufficient regularity/decay, these hold on the smooth prefix; zero solution separate. Use the actual maximum clock
    s(t)=int_(t0)^t M(r) dr, y(s)=M(t(s))².
On smooth maximum branches let g=M'/M². Then d(log M)/ds=g, dg/ds=F-2g², and y_ss=2 F y. The last identity extends distributionally even at switches: M is locally Lipschitz and semiconvex on compact prefixes, since M² is the supremum of smooth |omega|² with uniformly bounded below second time derivatives, and sqrt preserves local semiconvexity away from zero. The clock is locally C^{1,1} and invertible, y is locally semiconvex, y_s=2 M' almost everywhere, and y_ss is a locally signed Radon measure (twice the pushforward of dM' under s). Define the signed measure dF=y_ss/(2y); on smooth branches it has density M''/M³ with respect to ds. At a transverse switch its atom is Delta M'/M²>=0. This definition also retains unresolved singular parts at degenerate peaks rather than assuming finitely many switches. Do not equate it with the pointwise material F. All s, g, F densities dimensionless in physical units; y has units t^-2.

Here is a precise sufficient gate with a critical weight. Let R=1+s and dEps=dF-ds/R² (not the kinetic energy or the previous dissipative epsilon clock). If a hypothetical finite breakdown at T* has infinite s, assume
    int_[0,infty) (1+s) d(Eps)_+ < infinity.
Then no such breakdown is possible. Proof: set z=y/R²>0. Distributionally
    d(R^4 z')=2 R^4 z dEps.
Integrating twice from any regular starting point s=0 with finite right derivative gives
    z(s)=z(0)+z'_+(0)(1-R^-3)/3
          +(2/3) int_(0,s) (1+r)[1-((1+r)/R)^3] z(r) dEps(r).
The nonnegative kernel vanishes at the endpoint, so atoms are accounted for without artificial self-coupling. Dropping negative contributions gives
    z(s)<= C0+(2/3) int_(0,s) (1+r) z(r) d(Eps)_+(r),
    C0=z(0)+max(0,z'_+(0))/3.
The measure Gronwall inequality yields z(s)<=C0 exp((2/3)int (1+r)d(Eps)_+), finite under the gate. Consequently M(s)<=C(1+s), and actual physical time satisfies
    t(s)-t0=int_0^s dr/M(r)>=(1/C) log(1+s).
Thus infinite intrinsic time cannot occur at a finite physical time under the gate. If s stays finite at T*, the standard H1 estimate Y'<=2 M Y (use |int omega.S omega|<=M||S||2||omega||2<=M Y) already gives H1 continuation. Therefore the weighted gate is a sufficient conditional R3 continuation criterion. The gate is NOT derived as a universal bound from NS; its missing content is control of the signed pressure, turning, viscosity, and peak motion/switches along the actual maximum envelope. It is not the previous local stopped stochastic occupation gate; do not merge them into additive budgets.

## 4. Scalar sharpness / obstruction to just integrating the negative square
Take positive scalar profiles M(s)=M0(1+s)^p (not asserted to solve NS). Then g=p/(1+s), F=p(2p-1)/(1+s)^2. For p=1 the critical coefficient is 1 and physical time diverges logarithmically. For any p>1, F is integrable without a weight, g tends to zero, yet physical time converges to 1/[M0(p-1)]. The critical excess weighted integral diverges logarithmically. Thus neither integrability of F alone nor g->0 nor the presence of -2g² proves regularity. Verified the polynomial identity y_ss=2 F y for integer p=1..12 by exact JS integer arithmetic; analytic formula holds for all real p. This is a counterexample only to a scalar inference, not to an NS inequality or regularity. The exact coefficient 1 is sharp within this scalar class; no claim that NS attains it.

## Operational ledger
Fresh actual HEAD and recent commits reviewed; scoped run/job/artifact IDs unchanged: 49648202110/49648784770/49649696068/49654108754/49660793690 14/10/17/12/1 successes, 49777187164/49777255129 4/4 each, 49815176375 1/1, 49495633293 3/3, 49502512752 2/2 (68/68). All listed artifacts unexpired, no new ID within these first pages. HEAD push runs empty. Rechecked actual NEMESIS job 153482414775 log and existing artifact 17007852101; no new result (previous implications only). No exhaustive workflow discovery; no duplicate download or dispatch. Local container access failed, so no additional material tracer reconstruction or full-field replay, no mesh or dt convergence or interval certificate. Existing RECHARGE08 numerical T3 results remain censored; no extrapolation to R3. New work here is the analytic peak-motion identity, exact periodic control, measure-based clock gate and scalar obstruction; exact integer arithmetic actually executed.

Next single priority: on existing DECAY02 and RECHARGE08 fields, reconstruct the maximum envelope (rather than only the material tracer), estimate the signed pressure and viscous terms and peak motion/switch contribution with actual evolved-grid/dt comparisons where available. In particular inspect the first record handoff, where replacing the envelope by one tracer would miss positive acceleration. Keep REV3.16 separate. Global R3 OPEN.
