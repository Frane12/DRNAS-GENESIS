# NS R3 Z-COLLAPSE02 — axial slab depletion and strict-maximum counterexample

Research-only analytic adapter, independently of admission of #272 Z-COLLAPSE01 and #262 AXIAL-HEIGHT01. Classical unforced incompressible NS, R3, nu>0, smooth finite-energy H^s prefix with sufficient derivatives and decay for the following identities. No Planck cutoff, symmetry assumption for the universal problem, or claim of novelty/global regularity. Existing main, active registry, proof memory and scheduler unchanged.

## 1. Exact signed stretching decomposition

At a point x with w=|omega(x)|>0, fix e=omega(x)/w, M=||omega||_infinity, sigma=e^T grad(u)(x)e. Differentiating Biot-Savart gives
 sigma = -(3/(4*pi)) PV int [(e·rhat) e·(omega(x-r) cross rhat)] / |r|^3 dr.
The first derivative/contact term vanishes in this contraction. The overall sign depends only on the stated cross-product convention; all estimates below bound absolute values. The kernel is even in r. At x, omega cross e vanishes; local smoothness makes the contracted integral absolutely integrable. Two bounds: |(e·rhat)e·(omega cross rhat)| <= |omega cross e|/2, and <= M |e·rhat|.

For 0<h<=R, split into the ball |r|<R, the outer axial slab |r|>=R, |e·r|<=h, and the remaining outer domain O. The slab contribution satisfies
 |sigma_slab| <= (3/4) M (h/R)^2.
Indeed the angular integral of |cos theta| on |cos theta|<=h/r is 2*pi*(h/r)^2, and int_R^infty r^-3 dr=1/(2R^2). This is suppression of a particular contribution, not control of full strain.

For H_R=sup_{|y-x|<=R} ||D^2(omega(y) cross e)||_{op}, where the norm is the bilinear operator norm, evenness cancels the linear Taylor term, and the symmetric average is bounded by H_R |r|^2/2. Hence
 |sigma_ball| <= (3/8) H_R R^2.
Cauchy-Schwarz on O gives
 |sigma_O| <= (sqrt(3)/(4 sqrt(pi))) R^(-3/2) ||omega 1_(x-O)||_2.
Use ||omega||_2^2=||grad u||_2^2 and the ordinary energy inequality to see that this last term is integrable on finite time intervals for FIXED R, uniformly in x, e and h. There is no such automatic assertion when R shrinks with time.

## 2. Conditional continuation gate

At a maximum of w, D=nu[-Delta w/w+|grad(omega/w)|^2]>=0, and D_t log w=sigma-D. If axial curvature is strictly negative, define h_z^2=-2w/(partial_ee w)>0, and choose h=h_z whenever h<=R. Then D>=2nu/h_z^2. The preceding exact decomposition yields
 D_t log w <= 3 H_R R^2/8 + 3 M(h_z/R)^2/4 - D + sqrt(3)/(4 sqrt(pi) R^(3/2))*||omega||_2.
For fixed R, integrability of the positive part of the first three terms, taking the supremum over ALL spatial maximizers at each time on a terminal interval where each h_z<=R, suffices to bound log M and continue the solution. Use the maximum derivative inequality and standard vorticity continuation; assume nonzero M, attained maxima and the smooth prefix as above. Degenerate/flat maxima require another route. No such integrability is presently established. The curvature width need not equal a material segment length or support width. If R varies with time, the explicit outer term must be controlled as well.

## 3. NEMESIS: shrinking width and increasing GLOBAL maximum on actual local NS solution

For h>0 set U=a*(-y,x,0)*exp(-|x|^2/h^2), a>0, and let r_perp^2=x^2+y^2. Define the harmonic polynomial
 phi=11 nu/(2h^2)*(z^2-r_perp^2/2) - 3 nu/h^4*(z^4-3z^2 r_perp^2+3 r_perp^4/8).
Its gradient V=V1+V3 is homogeneous by degrees 1 and 3, with each part solenoidal and curl-free. A=sum_m (V_m cross x)/(m+2) has curl A=grad phi. Choose a smooth radial cutoff chi(|x|/h), identically one for |x|<=h and zero for |x|>=2h. Set u0=U+curl(chi A). Then u0 is Schwartz, real, divergence-free; the localized potential velocity is exactly grad phi in the ball, and its vorticity is supported in the outer shell h<=|x|<=2h.

Let q=|x|^2/h^2. Gaussian vorticity obeys |curl U|/(2a)<= (1+q)e^-q <1 for q>0: the vector after removing exp(-q) is e_z plus a vector of squared norm r_perp^2 |x|^2/h^4<=q^2. On the shell the ratio is <=2/e. Since cutoff shape is fixed, the shell vorticity of the potential velocity has sup <= C_chi nu/h^2, for finite C_chi independent of h,a. Choose a=A0 nu/h^2 with 2A0(1-2/e)>C_chi. Thus the unique global maximum of initial |omega| is 2a at the origin. Hessian of its log there is diag(-4,-4,-2)/h^2, negative definite. Symmetry (odd velocity under inversion, and axial rotations) and smooth H^s continuity with enough derivatives preserve the origin as the strict maximum for sufficiently short time. This also follows by strict local concavity, exterior uniform gap and vanishing gradient at origin.

Compute time derivative from the FULL curl equation at t=0 (no pressure assumption). Along the local z axis omega_z=2a exp(-z^2/h^2)>0 and omega_perp=0. Symbolic identity:
 partial_t log |omega|(0,0,z,0)=nu/h^2 - 10 nu z^2/h^4 - 24 nu z^4/h^6.
Consequently M'(0)/M(0)=nu/h^2>0; for h_z(t)^2=-2/(partial_zz log |omega|(0,t)), h_z(0)=h and h_z'(0)=-5nu/h<0. Both are actual initial time derivatives of a local classical NS solution by standard smooth local well-posedness; NOT an assigned arbitrary trajectory. The material strain at the center is +11nu/h^2, so the vorticity-aligned infinitesimal material segment is stretching, not contracting. The curvature width shrinks nonetheless. No contradiction with the instantaneous material-segment compression lemma. Do not equate that instantaneous alignment with persistent alignment of a material segment in a viscous flow.

With the stated a and cutoff choice, u0(x)=(nu/h)U_*(x/h) for a fixed Schwartz U_*, hence E0=C_* nu^2 h. Arbitrarily small positive width and arbitrarily small total energy are compatible with initial growth and shrinkage at the global maximum. This refutes a geometry-only instantaneous universal threshold, even with an upper bound on initial energy. It does NOT refute eventual collapse of an actual trajectory, nor produce any singular solution. The shell cutoff and maximum argument are analytic; the local symbolic script checks polynomial identities, not a time integration or independent audit.

## 4. Admission

The local symbolic check was executed in the assistant's Python environment: harmonicity, solenoidality, full initial curl equation, curvature derivative, Gaussian bound identity, polynomial vector potential identities, angular/radial slab constant and inner parity constant all passed. CI is a reproducibility check only. Native CORE not run for this symbolic adapter, independent continuum audit PENDING, universal regularity UNKNOWN. Literature context: Constantin & Fefferman (1993), direction of vorticity and global regularity; Ju (2006), geometric depletion of vortex stretch. No claim these bounds are new. Next attack: derive a uniform bound on the near-ball transverse Hessian or a sharper signed cancellation, including all outside-slab sources, from the same actual R3 dynamics and relate to the signed near-high pressure recharge in #269 (conditional upstream).
