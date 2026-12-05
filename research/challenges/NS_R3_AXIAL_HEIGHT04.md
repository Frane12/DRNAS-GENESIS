# NS R3 AXIAL-HEIGHT04 — sharp circulation trace and critical axial duty budget

Independent research companion to AXIAL-HEIGHT01 (#262), 02 (#263), and 03 (#264, CI 47529054318 completed successfully). Objective: quantify the energy cost of maintaining circulation along a straight axis without requiring axisymmetry or a constant core radius. Whole-space unforced incompressible 3D NS, fixed nu>0, smooth finite-energy prefix with finite H1 norm at each time before a hypothetical finite maximal smooth time T. E(t)=||u(t)||_2^2/2. All estimates use physical viscosity; no assumed molecular cutoff or unique vortex count. No claim of novelty or global regularity.

## 1. Sharp radial trace

For any smooth scalar f(r) with f(0)=0 and finite integral I=integral_0^infty (f_r^2+f^2/r^2)r dr, and with an infinity sequence on which f tends to zero (this follows from finiteness of integral f^2/r dr), complete squares on both sides of any R>0:

 integral_0^R (f_r-f/r)^2 r dr = integral_0^R (f_r^2+f^2/r^2)r dr - f(R)^2,
 integral_R^infty (f_r+f/r)^2 r dr = integral_R^infty (f_r^2+f^2/r^2)r dr - f(R)^2.

The latter follows by taking the infinity sequence, or directly from absolute continuity of f^2 and the integrability of f*f_r. Therefore 2 sup_R |f(R)|^2 <= I. This is a one-dimensional weighted trace inequality, not a PDE regularity theorem.

## 2. Arbitrary 3D circulation, not just axisymmetry

Fix any oriented straight line and use cylindrical coordinates around it. Define f(r,z,t)=(1/(2*pi)) integral_0^(2*pi) u_theta(r,theta,z,t) dtheta, and define the reduced circle circulation Gamma(r,z,t)=(1/(2*pi)) oint_circle u.dot dl = r*f(r,z,t). This is an actual Eulerian circulation on a circle, not an assumed material or conserved circulation. Smooth Cartesian velocity implies f(0,z,t)=0. For r>0,

 partial_r u . e_theta = partial_r u_theta,
 partial_theta u . e_r = partial_theta u_r-u_theta.

The respective circle averages are f_r and -f (the theta derivative of u_r averages to zero). The Cartesian gradient includes the radial and angular directional derivative terms |partial_r u|^2+|partial_theta u|^2/r^2. Jensen's inequality, integrated over theta, shows

 ||grad u||_2^2 >= 2*pi integral_R integral_0^infty (f_r^2+f^2/r^2)r dr dz.

The radial trace applies for almost every z by Fubini, and the smoothness of the slices. Thus

 ** 4*pi integral_R sup_(r>0) |Gamma(r,z,t)/r|^2 dz <= ||grad u(t)||_2^2. **

This does not require the field to be axisymmetric; no evolution or maximum principle for Gamma is assumed in the nonsymmetric case. By rotations/translations the bound holds with the same constant for every straight line, including an independently chosen measurable time-dependent line, since no time derivatives of that choice are taken. Supremum over radii is measurable by continuity and a countable dense set. The result also bounds any measurable choice of radius R(z,t)>0 inside the integrand without differentiating that radius. The inequality is spatial and does not use incompressibility until the NS energy balance is applied.

Sharpness: let f_B(r)=r for r<=1, 1/r for 1<=r<=B, B/r^2 for r>=B, B>1. Its radial trace value at 1 is 1, and direct integration gives I=2+1/(4 B^2). These continuous piecewise-smooth profiles have finite weighted L2 and radial gradient energy. Smooth radial compact approximations preserve the value near r=1 in the limit and approximate those norms; near the origin f_B=r. Form a pure-swirl field u=f_B(r)g(z/L)e_theta with a nonzero smooth compact cutoff g (use smooth approximations of f_B when needed). This is divergence-free. As L grows at fixed B, the axial derivative contribution to the ratio of total gradient energy to integral_z sup_r |u_theta|^2 tends to zero (the first is O(1/L) and the radial terms O(L)). Then B grows to infinity. The constant 4*pi in the full spatial inequality is optimal over smooth compact solenoidal spatial fields. This is not a sharpness claim over dynamically realized terminal NS configurations.

## 3. Exact terminal critical-height budget

Time integration and E'=-nu||grad u||_2^2 give

 ** 4*pi*nu integral_s^t integral_R sup_(r>0) |Gamma/r|^2 dz dt <= E(s)-E(t). **

Let gamma_*>0 be an arbitrary dimensionless circulation threshold (NOT a numerical regularity threshold). For a positive radius cap a(t), define H_a(t) as the Lebesgue measure of axial positions z where some 0<r<=a(t) has |Gamma(r,z,t)|>=gamma_* nu. One may equivalently use the strict superlevel or a measurable selected set satisfying the inequality. On these positions sup_r |Gamma/r|^2 >= gamma_*^2 nu^2/a(t)^2. Hence

 ** 4*pi*gamma_*^2*nu^3 integral_s^t H_a(t)/a(t)^2 dt <= E(s)-E(t). **

The height here is total measure, not the length of an enclosing interval, nor an assumed single coherent tube. On a time window I=[t1,t2] of length a^2/nu with constant radius cap a, the mean height satisfies

 (1/|I|) integral_I H_a(t) dt <= [E(t1)-E(t2)]/(4*pi*gamma_*^2*nu^2).

As a terminal interval approaches T, its dissipated energy tends to zero, so the mean critical-circulation height vanishes. More generally, for disjoint time intervals I_n with radius cap a_n and length at least c*a_n^2/nu (c>0), the sum of their mean critical heights is <= E(0)/(4*pi*c*gamma_*^2*nu^2). A positive lower bound on mean active height on infinitely many such intervals is impossible. It is not enough that H/a diverges: shrinking heights can be summable even when a shrinks faster. E.g. normalized a_n=2^(-2n), H_n=2^(-n) and parabolic intervals have finite total height cost and diverging H_n/a_n. This is an abstract cost sequence, not a solution trajectory or proof of singularity.

## 4. Connection to an actual axisymmetric regularity criterion

In the axisymmetric special case f=u_theta. Suppose u(0) is axisymmetric solenoidal H2 data and u is its strong solution up to a finite hypothetical maximal time T. Put M(t)=||u_theta(t)||_infinity and define the effective axial height h(t)=integral_R sup_r |u_theta(r,z,t)|^2 dz / M(t)^2 when M>0, and h=0 when M=0. This definition measures the spread of high swirl; it is not the diameter of the vortex.

The bound of Section 3 gives integral_0^T h M^2 dt <= E(0)/(4*pi*nu). Chen, Fang and Zhang, Regularity of 3D axisymmetric Navier-Stokes equations, DCDS 37 (2017), 1923-1939, DOI 10.3934/dcds.2017081, Theorem 1.1(1) with d=0,p=2,q=infinity, explicitly establishes regularity under u_theta in L2_t L_infinity_x (checked the theorem statement at https://arxiv.org/abs/1505.00905). Fixed nonunit viscosity is handled by v=u/nu and time multiplied by nu. Consequently a uniform positive lower bound on h whenever M>0 near T excludes a finite maximal smooth time. Conversely, a hypothetical axisymmetric singularity requires integral_0^T M^2 dt=infinity and, for every h_*>0,

 integral_{h>=h_*} M^2 dt <= E(0)/(4*pi*nu*h_*) < infinity,
 integral_{h<h_*} M^2 dt = infinity.

The latter divergence occurs arbitrarily close to T since the strong prefix is smooth and bounded in H2 on compact subintervals. Thus singular swirl must concentrate its nonintegrable intensity in arbitrarily small effective axial height. This is a precise conditional obstruction to a persistent extended vortex, not an unconditional proof that vanishing height forces decay. It does NOT imply h tends to zero pointwise or that singularity requires a single axial object. The theorem invoked is axisymmetric only; replacing u_theta by its azimuthal average for general 3D flow is not justified.

## 5. Executed independent finite checks

Actually executed the JS audit function before committing: 384 exact rational two-sided radial trace identities for polynomial profiles, 64 exact sharpness-profile energy checks, 2048 finite Fourier projection/Jensen fixtures, and 2048 finite weighted critical-height budget fixtures; total 4544 passed. Polynomial test profiles r(1-r^2)_+^m with m=4,...,15 have finite boundary differentiability; smooth profiles are used in the theorem. Finite tests are not a PDE evolution, native CORE SAT execution, or a formal continuum theorem checker. Reproduce: node research/challenges/ns_r3_axial_height04.js. Native CORE NOT_RUN. Global regularity UNKNOWN. Independent continuum review pending. Existing main, active registry, scheduled orchestration, certificates and proof memory untouched.

Next attack: show an actual positive stretching or swirl concentration cannot maintain its critical intensity on the necessarily shrinking axial sets, including nonsymmetric angular modes. The sharp trace bound shows exactly why a purely geometric improvement of its constant is not the missing argument. Do not equate loss of effective height with absence of isolated singularities.
