# NS R3 VORTEX-LOCK19 — annular momentum response and anisotropic isolation obstruction

Research-only successor to LOCK18 #253, exact head 76098302449663684258ffddb8b10e042aa2f094; its arithmetic audit 47504984303 succeeded. Scope: arbitrary sufficiently smooth finite-energy unforced incompressible R3 velocity on a compact smooth time interval, constant nu>0, normalized pressure p=R_i R_j(u_i u_j). No hypothesis of axisymmetry, fixed profile, or stationary stress. New conditional obstruction from full momentum; NOT a proof of universal regularity or a claim of novelty. References #244, #245, #252, #253. Main, active registry, scheduled orchestration, existing certificates and proof memory unchanged.

## 1. Exact annular pressure probe

Let S be any real symmetric trace-free 3x3 matrix, with Frobenius norm <=1. For y!=0 write r=|y|, n=y/r, Y=n^T S n. Y is a degree-two spherical harmonic. Use the fixed radial function psi(r)=525 r^2 (r-1)^4 (2-r)^4 on 1<=r<=2 and zero elsewhere. Define vector probe phi_S(y)=psi(r)nY. It is compactly supported in the annulus, is C3, and div phi_S=q(r)Y with q=psi'+2psi/r. Let H_S=(-Delta)^(-1)div phi_S be its decaying Newton potential. By the degree-two radial Green formula,
 H_S=h(r)Y,
 h(r)=[r^(-3) int_0^r s^4 q(s)ds + r^2 int_r^infinity q(s)/s ds]/5.
Integration by parts gives on the shell
 h(r)=-(2/5)r^(-3) int_1^r s^3 psi(s)ds +(3/5)r^2 int_r^2 psi(s)/s^2 ds.
Since int_1^2 psi(s)/s^2 ds=5/6, inside r<1 one has h(r)=r^2/2, i.e. H_S=y^T S y/2 and Hess H_S=S EXACTLY. For r>2, h(r)=-(399/143)r^(-3), so Hess H_S=O(r^-5) uniformly for ||S||<=1. The pressure ODE, value and first two derivative matches at both endpoints, direct Green reconstruction, divergence and inner Hessian are independently checked in the local script. This is a pressure test, not a compact-pressure hypothesis.

At center a and physical radius R>0 define phi_R,S(x)=phi_S((x-a)/R) and H_R,S(x)=R H_S((x-a)/R). Then (-Delta)H_R,S=div phi_R,S, and Hess H_R,S=S/R exactly on B_R(a). Uniform finite constants (depending only on the explicit probe) give ||phi_R,S||_2<=C R^(3/2), ||Delta phi_R,S||_2<=C R^(-1/2), ||grad phi_R,S||_infinity<=C/R. All these probe norms only use the annulus. On |x-a|>R, |Hess H_R,S|<=C/R * min(1,(2R/|x-a|)^5). These are scaling and compactness bounds, not optimized numerical constants. The C3 test is admissible by approximation, or directly in the integrated smooth momentum equation.

## 2. Exact full-momentum identity, with changing orientation

Fix a center a, radius R and interval [t0,t1], htime=t1-t0>0. They may differ in different windows but remain fixed within each window. Let S(t) be a C1 trace-free symmetric matrix of Frobenius norm <=1. Define C_R(t)=int_{B_R(a)} u tensor u dx and
 B_R(t)=int_{|x-a|>R} min(1,(2R/|x-a|)^5)|u|^2 dx.
B_R measures surrounding velocity energy with a decaying weight; it bounds the annulus energy. With U=u tensor u, pressure duality gives int p div phi_R,S=int U:Hess H_R,S. Test the full momentum equation by phi_R,S(t). The exact result is
 (1/R) int_{t0}^{t1} S(t):C_R(t) dt
 = [int u.phi_R,S(t)]_{t0}^{t1}
   -int int u.partial_t phi_R,S
   -int int U:grad phi_R,S
   -int int_{|x-a|>R} U:Hess H_R,S
   -nu int int u.Delta phi_R,S.
No boundary contribution at the core is dropped; pressure from every source is included by the Newton potential. This identity uses momentum, not just pressure Poisson or global energy. The resulting bound is
 |int S:C_R dt| <= C {R^(5/2)[sqrt(B_R(t0))+sqrt(B_R(t1))+int sqrt(B_R)||S'||_F dt]
                         +int B_R dt +nu R^(1/2)int sqrt(B_R)dt}.
All constants independent of R,a,htime and the fluid. Proof: Cauchy on the shell for endpoints, time derivative and viscosity; pointwise gradient/Hessian bounds for nonlinear and exterior stress terms. All integrals are finite on compact smooth intervals. The same proof extends to absolutely continuous S with finite variation.

## 3. Dimensionless obstruction to dynamically isolated anisotropic concentration

Set E_*=(1/htime)int tr C_R(t)dt>0 (twice the mean kinetic energy per unit density in the core). Let eps=sup_{[t0,t1]} B_R/E_*, kappa=htime sqrt(E_*)/R^(5/2), Re_*=sqrt(E_*)/(nu sqrt(R)), and V_S=int ||S'||_F dt. This is a window of kappa intrinsic inertial transit times for characteristic speed sqrt(E_*/R^3). Dividing the momentum bound by htime E_* gives
 |(1/(htime E_*))int S:C_R dt| <= C [sqrt(eps)(2+V_S)/kappa +eps+sqrt(eps)/Re_*].
All quantities on both sides are dimensionless and NS-scale invariant. This estimate is unconditional for the specified smooth windows, not a statement that all possible singular trajectories have any given values of these factors.
Let C_dev=C_R-tr(C_R)I/3. If C_dev never vanishes in a window, one can take S=C_dev/||C_dev||_F (or a smooth regularized direction if needed). The left side is then beta=(1/(htime E_*))int ||C_dev||_F dt, the relative time-averaged anisotropy. Hence, along any sequence of windows with eps->0, kappa bounded below, and Re_* bounded below, beta->0 if V_S remains bounded. Conversely if beta>=beta0>0, there is a positive lower bound on eps when V_S is bounded. Or, if eps->0 at fixed positive beta0, the orientation must have divergent total variation (quantitatively V_S >= kappa(beta0/C-eps-sqrt(eps)/Re_*)/sqrt(eps)-2). The bound is used only for eps>0; at eps=0 the inequality directly forces the tested stress moment to be zero. For general S(t) the left is signed, so changes in direction may cancel. Do not equate time-averaged anisotropy with a lower bound on pointwise vorticity or claim that fast rotations are automatically dissipated.

For the LOCK18 family with q=1/k, ell~q^2, T-t~q^5 and E->positive E_T, windows of length comparable to T-t and R comparable to ell have kappa comparable to one and Re_*->infinity. Its isolated compact core with persistent anisotropic stress violates the above bound: choose R containing its support on the full window, B_R=0, S constant along its nonzero fixed anisotropy. This strengthens the earlier exterior pressure contradiction by providing a quantitative necessary surrounding response for variable shapes and orientations, including nonzero exterior backgrounds. It is not a classification of all singularities.

## 4. Explicit limitation: cancellation of anisotropy is possible

Three disjoint compact axisymmetric solenoidal profiles with equal amplitudes and cyclically permuted axes have total stress C+R C R^T+R^2 C (R^2)^T=(2A+B)I for C=diag(A,A,B) and cyclic rotation R. Thus even a nonzero core may have isotropic integrated stress. This is an actual admissible spatial-field construction, not a trajectory. Moreover one can use a smooth compact approximation of the positive-pressure-work axisymmetric seed from LOCK15 (cut off the axisymmetric vector potentials and take curls), then cyclically rotate and separate three copies. Their supports are disjoint, their stresses isotropize exactly, and total pressure work approaches three times the seed value as the separation grows because the remote pressure gradients tend to zero uniformly on each compact support. Subject to review of the seed argument, there exist isotropic-stress compact seeds with positive pressure work. No finite-separation numerical certificate is claimed. The annular degree-two test cannot exclude such seeds, so it cannot establish global regularity. Rapid changes of orientation are another unresolved escape.

## 5. Next universal target and executed checks

The necessary response is an actual momentum compatibility constraint in addition to the LOCK18 balances. Need derive a bound on energy transfer/shape rotation or additional annular moments that excludes both isotropization and fast-changing stress as mechanisms for nonintegrable positive phase recharge; alternatively find adverse realizable states. No link proving finiteness of the LOCK18 critical gate is established. Do not assume singular cores carry a positive energy atom or are isolated; concentration of energy measures has separate literature, e.g. Leslie and Shvydkoy, Arch. Rational Mech. Anal. 230 (2018), doi:10.1007/s00205-018-1250-4. Our elementary probe derivation does not rely on that theorem.

Executed locally in this turn: exact Python/SymPy/Fraction script, radial pressure ODE and matching through order two at both endpoints, independent Green reconstruction, general symmetric trace-free inner Hessian, divergence, exterior Hessian scaling, cyclic isotropy, 512 exact rational normalized momentum ledgers (and rearrangements). Local SHA256 c9ee94c48c76146cb1eb3bf41792f5cd2451ef9b68e1a72086898f342a4cab41. Reproduce python research/challenges/ns_r3_vortex_lock19.py. Tests check probe algebra and normalization only; no NS time integration, numerical stress threshold, independent proof checker or native CORE SAT decision. Independent analytic review pending; universal regularity UNKNOWN. PR-only reproducibility audit.
