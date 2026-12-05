# NS R3 VORTEX-LOCK15 — explicit deformation tolerance and positive-work/negative-recharge witnesses

Research-only successor to LOCK14 #247, exact head da79205272f16568edae235de50b0a2bd92e7460. Its arithmetic audit 47502332657 succeeded. Unforced incompressible R3, fixed nu>0, normalized decaying Poisson pressure, sufficiently smooth decaying solenoidal states (Schwartz suffices for the initial-state examples), with local strong solutions and enough regularity for differentiation. No new schedule, no change to main, active registry or certificates, no novelty or global theorem claim.

## 1. General Lipschitz estimate for the actual pressure-work derivative

Use dimensionless length unit ell=1 initially, viscosity mu>0. Define p[u]=R_i R_j(u_i u_j), G(u)=mu Delta u-P_L((u.grad)u). Let j(u)=|u|u, B(u)=Dj(u)=|u|I+u tensor u/|u| (zero at u=0), q(u)=div j(u)=C(u):grad u where C(u)=u tensor u/|u| (zero at u=0). Set p_t[u]=R_i R_j(G_i u_j+u_i G_j). Then
 P(u)=-int j(u).grad p[u],
 mathcal R(u)=-int B(u)G(u).grad p[u]+int p_t[u] q(u).
Here mathcal R is the derivative along the full NS vector field, not the derivative along a prescribed perturbation or a fitted trajectory. The second term uses integration by parts; all pressure terms remain. The maps j and B extend continuously at zero. The first differential of j is B.

Let N(u)=max(||u||inf,||grad u||2,||Delta u||2), N=max(N(u),N(w)), delta=N(u-w). Orthogonal Leray/gradient projections have L2 operator norm 1. The double Riesz map from a tensor in L2 to scalar pressure in L2 has norm at most 1 by Plancherel, since its symbol is contraction against a rank-one tensor of Frobenius norm 1.
Thus ||G(u)||2<=N^2+mu N, ||G(u)-G(w)||2<=(2N+mu)delta,
 ||grad p[u]||2<=N^2, ||grad p[u]-grad p[w]||2<=2N delta,
 ||p_t[u]||2<=2N(N^2+mu N), ||p_t[u]-p_t[w]||2<=(6N^2+4mu N)delta.
The estimate |C(u)-C(w)|_F<=3|u-w| follows by splitting the tensor-product difference over the larger speed and then the reciprocal denominator; includes zeros by continuity. Hence ||B(u)-B(w)||op<=4|u-w|, ||B(u)||op<=2|u|, ||q(u)||2<=N^2 and ||q(u)-q(w)||2<=4N delta.
It follows that ||B(u)G(u)-B(w)G(w)||2<=(8N^2+6mu N)delta. Telescoping the first pressure pairing gives difference at most (12N^4+10mu N^3)delta, and the second pairing gives (14N^4+12mu N^3)delta. Therefore
 |mathcal R(u)-mathcal R(w)| <= (26N^4+22mu N^3)delta.
There is no derivative of w in this comparison. w is an admissible instantaneous comparison state, not assumed to be a solution at later times.

Restore arbitrary length ell>0 by spatial rescaling: N_ell(u)=max(||u||inf,ell^(-1/2)||grad u||2,ell^(1/2)||Delta u||2), N=max(N_ell(u),N_ell(w)), delta=N_ell(u-w). The bound becomes
 |mathcal R(u)-mathcal R(w)| <= ell N^5 (26+22/Re) delta/N, Re=ell N/nu.
For N=0 both fields vanish and the statement is trivial. All constants conservative. Both sides have units L^6/T^5 and NS scaling exponent 4 (velocity^5 times length). The normalized comparison is scale invariant. It is not a bound in the critical L3 norm alone; it uses strong derivative control, so no automatic admission of arbitrary singular profiles.

## 2. Analytic deformation gate and conditional continuation

For any translated/rotated radial swirl w=f(r)(-y,x,0) from LOCK14, its margin A=(5pi^2/26) int |f|^3 J dr, J(r)=int_0^r s^4 f(s)^2 ds, satisfies mathcal R(w)<=-A<0 for nonzero w. Thus if
 (26+22/Re) delta/N < A/(ell N^5),
 then mathcal R(u)<0. This is a sufficient open neighborhood in the stated strong norm, with a datum/shape-dependent margin; not a universal critical Reynolds number or a proof that a trajectory remains in the neighborhood. w=0 gives no strict margin.

Put W=||u||3^3 and D=int |u|(|grad u|^2+|grad |u||^2). The exact balance is W'/3=P-nu D. Hence if P_+ is bounded on a finite terminal interval, W is bounded there. Standard endpoint L3 continuation (Escauriaza, Seregin, Sverak, 2003, doi:10.1070/RM2003v058n02ABEH000609) then excludes a finite maximal smooth time under the usual hypotheses. In particular if the tube condition holds at every late time with P>0, then P_+ is nonincreasing there (a.e. chain rule), yielding continuation. More generally, if there is a measurable choice of comparison w and scale ell at each time with P>0 and
 int_{t0}^T (T-t) 1_{P>0} [ell N^5 (26+22/Re) delta/N - A]_+ dt <infinity,
 then integrate the a.e. derivative of P_+ and Tonelli to bound int P_+ dt and W. This is a conditional reduction, not a new unconditional estimate; the strong norm may diverge near a singularity. A hypothetical singular solution must evade the tube on times with P>0 and P'>0; one cannot infer every possible singularity is approximately a radial swirl. Need an independent a priori estimate controlling positive excursions, not assume the tube.

## 3. Nontrivial analytic sign witness: positive pressure work, but negative recharge

Take dimensionless w=e^(-r^2)(-y,x,0), d=curl[z e^(-r^2)(-y,x,0)]=e^(-r^2)(x(2z^2-1),y(2z^2-1),2z(1-x^2-y^2)).
Both fields are Schwartz solenoidal. d has nonzero radial velocity, w.d=0 pointwise. Cross pressure source vanishes identically since the cross advection of these axisymmetric azimuthal and poloidal fields has only azimuthal component and zero divergence (also verified symbolically). Hence for u_eps=w+eps*d, p[u_eps]=p[w]+eps^2 p[d], and the azimuthal w is orthogonal to both pressure gradients. In particular
 P(u_eps)=-eps int |u_eps| d.grad(p[w]+eps^2 p[d]).
The exact first variation at eps=0 is -int |w|d.grad p[w].
Use f=e^(-r^2), c=z/r, A0=r f^2, B0=J/r^4 from LOCK14. The radial and polar components of d are r f(3c^2-1) and r f c sqrt(1-c^2)(2r^2-3). The pressure gradient has radial component A0(1-c^2)+B0(3c^2-1) and polar component 2B0 c sqrt(1-c^2). Angular integration yields
 -int |w|d.grad p[w]=(pi^2/8) int_0^infty [3r^5 f^4 -(4r^2-1) f^2 J] dr.
Since (r f^2)'=(1-4r^2)f^2, integrating by parts and J'=r^4 f^2 gives pi^2/4 int r^5 f^4=pi^2/256>0. This is a derivative in the initial-state parameter eps, not the time derivative.

Squared L2, gradient L2 and Laplacian L2 norms, with B=sqrt(2)pi^(3/2), are w:(B/8,5B/8,35B/8), d:(7B/32,63B/32,693B/32). Direct pointwise estimates give ||w||inf<=1, ||d||inf<=4 (use |d|<=2r(1+r^2)e^(-r^2)). Thus N(w)<=6,N(d)<=14, ||d||2<=2, ||grad w||2<=3,||grad d||2<=4. With eps>0 small enough that 1+4eps<=2, the L2 pressure gradient bounds and || |u_eps|-|w| ||inf<=4eps give
 |P(u_eps)-eps*pi^2/256|<=24eps^2+64eps^3.
For the LOCK14 margin of w, changing two radial integration variables to polar coordinates gives int f^3 J dr=int_0^1 t^4/(3+2t^2)^3 dt>=1/625. Hence A>9/3250.
Take eps=10^-9/(1+mu), mu>0 dimensionless. Then N<=7, delta<=14eps. Exact rational bounds certify
 P(u_eps)>=eps*9/256-24eps^2-64eps^3>0,
 mathcal R(u_eps)<=-9/3250+14eps(26*7^4+22mu*7^3)<0.
The inequalities hold for all mu>0 by the displayed elementary bounds. Five representative viscosities are tested by rational arithmetic. The fields admit local strong solutions; P at time zero is positive but its actual NS time derivative is negative. This is NOT a computed time evolution, and the perturbations are deliberately tiny because the bound is conservative. It neither implies eventual P=0 nor excludes a subsequent sign reversal. It shows the negative recharge margin is not confined to states with P=0 or zero radial transport.

## 4. Actual execution and remaining gap

Local Python/SymPy/Fraction script executed successfully after fixing an omitted curl component in the first script attempt. Exact Gaussian moments, divergence, curl, cross-pressure cancellation, angular integral, rational bounds and five simultaneous initial sign pairs pass. Source SHA256 2944aab53979a948e79889ba72f301b1afb42f3280356b71130327e79bce0f4a, Git blob f872b283672e99379aab8d3f86bb66630b7bed90. Reproduce python research/challenges/ns_r3_vortex_lock15.py. Tests check explicit expressions and sufficient rational inequalities, not a theorem prover or a full pressure/momentum trajectory. Analytic review pending. Native CORE NOT_RUN. PR-only reproducibility audit. Global regularity UNKNOWN. No new scheduled campaign or change to main/active registry/certificates.
