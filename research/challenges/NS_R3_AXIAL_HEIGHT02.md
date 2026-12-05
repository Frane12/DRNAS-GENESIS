# NS R3 AXIAL-HEIGHT02 — anisotropic collapse and exact axial momentum compatibility

Independent research companion to AXIAL-HEIGHT01 (#262). Objective: test the proposed geometric obstruction from a shrinking radial core a and a larger axial extent H. No novelty or global regularity claim. Fixed viscosity nu>0, unforced incompressible 3D NS on R^3. The kinematic family in Section 1 is explicitly NOT a solution of the momentum equation.

## 1. Exact anisotropic energy-law countercontrol

Choose a nonzero smooth compactly supported axisymmetric pure-swirl reference field w(X,Y,Z)=(-Y,X,0) f(X^2+Y^2) g(Z), supported in transverse radius 1 and axial |Z|<=1, with f,g equal to 1 near zero. It is solenoidal. Define e=||w||_2^2/2>0, gp=||grad_(X,Y) w||_2^2>0, gz=||partial_Z w||_2^2>0. Choose length ell>0 and 0<beta<1. Set H=ell^(1-beta)*a^beta and v(t,x)=nu/a*w(x_1/a,x_2/a,x_3/H). For 0<a<=ell one has a<=H and a/H->0 as a->0. Each slice is smooth, compactly supported, and divergence-free. By changes of variables,

 E_v=nu^2 H e,
 ||grad v||_2^2=nu^2 (H gp/a^2+gz/H).

Impose the ODE a'= -nu/(beta e)*(gp/a+gz*a/H^2). Then E_v'=-nu||grad v||_2^2 exactly. This is only the global energy identity, not the NS evolution. The ODE is smooth for a>0, and a decreases to zero in finite time T. Indeed

 nu gp/(beta e) <= -a a' <= nu(gp+gz)/(beta e).

Integration gives a^2 comparable to nu(T-t). H->0 more slowly than a. For all sufficiently small r choose the time interval where eta*r<=a<=2*eta*r, with fixed eta>0 small enough that this interval lies in (T-r^2/nu,T). Its duration is bounded below by a positive constant times r^2/nu from the displayed two-sided ODE bounds. As r->0, H/r->infinity on this interval. In the box of transverse radius c*a and |x_3|<=r/4, with fixed c sufficiently small, f=g=1 for all small r. The box is contained in B_r(0), has volume comparable to a^2*r, and |grad v|^2>=c' nu^2/a^4. Consequently

 (1/(nu r)) integral_(T-r^2/nu)^T integral_Br |grad v|^2 >= c''>0.

All constants are independent of r. Thus shrinking height, a/H->0, incompressibility and even the exact global energy equality do not force vanishing scale-normalized dissipation. Velocity amplitude is of order nu/a, not vanishing; this example does not disprove a dynamical hypothesis that also establishes uniformly vanishing rotation or other critical norms. It is not a PDE trajectory, blowup example, or refutation of global regularity. It tests a logical inference from the listed geometric and energetic properties alone. No local energy inequality is asserted.

## 2. Exact obstruction from the full momentum equation

For a smooth axisymmetric solution on R^3 with u_r=u_z=0 on an open time interval, the radial and axial momentum equations on r>0 reduce to

 partial_r p=u_theta^2/r,
 partial_z p=0.

The viscous radial and axial terms are zero for axisymmetric pure swirl. Equality of mixed pressure derivatives requires partial_z(u_theta^2/r)=0. Thus u_theta^2 is independent of z at every fixed r>0. Finite energy on the whole z-axis implies u_theta=0, by integration and smoothness. Therefore a nonzero smooth finite-energy axisymmetric solution cannot remain pure swirl for a time interval. No pressure choice repairs a nontrivial pure-swirl collapsing family in Section 1.

More precisely, if u_r=u_z=0 at one smooth initial instant, the two meridional momentum equations imply at that instant

 partial_t omega_theta=partial_z(u_theta^2/r),

using omega_theta=partial_z u_r-partial_r u_z. If this right hand side is not identically zero, meridional vorticity is generated immediately. The identity follows also from the axisymmetric vorticity equation. For the compact profile above, partial_z(u_theta^2/r)=(nu^2/(a^3 H))*partial_Z(w_theta^2/rho), nonzero. This is a genuine instantaneous momentum compatibility constraint, not a proof of subsequent growth or decay. In particular it demonstrates that the axial coupling cannot simply be omitted once an axisymmetric finite-energy vortex has nonzero swirl. For general 3D nonaxisymmetric flows it is not a universal pure-swirl decomposition theorem.

## 3. Additional sufficient criterion in full 3D (no symmetry)

At a hypothetical finite smooth maximal time T set, for r small,

 DeltaE_r=nu integral_(T-r^2/nu)^T ||grad u||_2^2 dt,
 Z_r=nu integral_(T-r^2/nu)^T ||partial_z grad u||_2^2 dt.

The projected density is F_r(z)=nu integral_(T-r^2/nu)^T integral_R^2 |grad u(x_1,x_2,z,t)|^2 dx_1 dx_2 dt. If Z_r<infinity then F_r is in W^(1,1)(R) with ||F_r'||_1<=2 sqrt(DeltaE_r Z_r), by differentiating in distributions and Cauchy-Schwarz, with exhaustion of the terminal interval. Since a W^(1,1) integrable function vanishes at both spatial infinities in its absolutely continuous representative, ||F_r||_infinity<=||F_r'||_1/2. Every ball of radius r lies in an axial slab of width 2r, so for every spatial center X,

 D_r(X)=(1/(nu r)) integral_(T-r^2/nu)^T integral_Br(X) |grad u|^2 <= 2 sqrt(DeltaE_r Z_r)/nu^2.

In particular, if Z_r is finite on one terminal time interval, the normalized critical dissipation tends uniformly to zero as r->0. Under the hypotheses of the standard CKN epsilon-regularity criterion for a suitable weak continuation, this excludes a local singularity at any point at T. The derivative control is not obtained from the energy identity. It is a conditional full-3D anti-concentration criterion. No claim that this criterion alone provides global continuation in the absence of its additional hypothesis; no claim of novelty. Reference: Caffarelli, Kohn and Nirenberg, Comm. Pure Appl. Math. 35 (1982), 771–831.

## 4. Executed tests and limits

Actual exact rational JS audit executed before commit: 144 profile checks (independent radial gradient and integration-by-parts expressions), 2304 anisotropic energy-clock checks for beta=1/2 and nu=ell=1, and 144 nonzero axial pressure-curl fixtures. All passed. Polynomial test profiles (1-rho^2)_+^m and (1-Z^2)_+^n with m,n=4,...,15 have finite boundary differentiability; the analytic argument uses C-infinity profiles. Reproduce: node research/challenges/ns_r3_axial_height02.js. Finite fixtures test algebra, not continuum proof completeness, actual singular evolution, or native CORE SAT. Native CORE NOT_RUN. Global regularity UNKNOWN. Existing main, active registry, scheduled orchestration, certificates and proof memory untouched.

Next attack: bound the actual meridional/axial response and the critical positive stretching under the full dynamics, rather than assuming it vanishes when the radial and axial scales separate. The exact geometric height projection in AXIAL-HEIGHT01 does not establish such a bound.
