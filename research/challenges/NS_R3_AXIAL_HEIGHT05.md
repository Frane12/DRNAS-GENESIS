# NS R3 AXIAL-HEIGHT05 — directional enstrophy clock and elongated-core obstruction

Research companion to #262–265. AXIAL-HEIGHT04 CI 47529514585 completed successfully. Unforced incompressible 3D Navier–Stokes on R^3, viscosity nu>0, smooth finite-energy H^m prefix for sufficiently large m. T is a hypothetical finite maximal strong time. No axisymmetry, fixed vortex axis, or decomposition into identifiable vortices is required. No claim of novelty or global regularity.

## 1. Orientation-independent directional enstrophy inequality

Write E=||u||_2^2/2, omega=curl u, Y=||omega||_2^2, D=||grad omega||_2^2, S=sym grad u. The energy and enstrophy identities are

 E'=-nu Y,
 (1/2)Y'+nu D=P=integral omega.S omega.

For any orthonormal frame e_i, put D_i=||partial_(e_i) omega||_2^2. The standard Sobolev inequality applied after independent coordinate dilations yields ||f||_6<=C product_i ||partial_(e_i) f||_2^(1/3). In detail apply isotropic Sobolev to g(y)=f(l_1 y_1,l_2 y_2,l_3 y_3), choosing l_i=||partial_i f||_2^(-1), and use the exact Jacobian. A zero directional derivative for an L2 field on R^3 implies that field is zero. Apply this inequality to the vorticity vector (or its magnitude). Interpolation with L2 and Riesz-transform L3 boundedness of S in terms of omega give

 |P|<=C||omega||_3^3
 <= C Y^(3/4)(D_1 D_2 D_3)^(1/4).

Since sqrt(D_1 D_2)<=(D_1+D_2)/2, Young's inequality absorbs the horizontal contribution into nu(D_1+D_2), yielding

 Y'<=C/nu Y^(3/2) sqrt(D_3).

All constants are universal and independent of the frame. Let M_ij=integral partial_i omega dot partial_j omega, a positive semidefinite real symmetric matrix; lambda=min eigenvalue M=min_|n|=1 ||partial_n omega||_2^2. Choose the minimizing direction at each time. This is a pointwise inequality, so no derivatives of the selected frame enter. For nonzero Y define ell=sqrt(Y/lambda), a global effective inverse directional frequency (units of length), NOT the visible height or radius of any vortex. If Y vanishes then the finite-energy flow is zero from that time. The directional inequality gives

 ** (log Y)' <= C/nu sqrt(Y lambda) = C/(nu^2 ell) (-E'). **

Consequently finite integral ell^(-1)(-dE)/nu^2 suffices for uniform H1 control and continuation. This is a direct sufficient condition, not an unconditional bound on the integral. The ordinary energy estimate only controls integral(-dE). Directional regularity criteria have an established literature; see e.g. An optimal regularity criterion for the Navier–Stokes equations proved by a blow-up argument, Nonlinear Anal. Real World Appl. 58 (2021), 103207, DOI 10.1016/j.nonrwa.2020.103207. Our argument uses a different, directly derived second-derivative quantity and makes no priority claim.

## 2. Necessary logarithmic axial recharge

Independently, isotropic Sobolev and Young give Y'<=C0 nu^(-3)Y^3. If finite T is maximal, a sequence with unbounded Y must approach T by the usual H1 continuation theorem. Integrate the inequality for Y^(-2) from t to that sequence: Y(t)>=c nu^(3/2)/sqrt(T-t) at all t<T. Combining with Section 1, for any fixed t0<T and tau=T-t, tau0=T-t0, obtains constants c1>0 universal and C_data finite such that

 ** (1/nu) integral_t0^t sqrt(Y lambda) ds >= c1 log(tau0/tau)-C_data. **

Equivalently the energy-weighted integral of 1/ell divided by nu^2 must grow at least logarithmically. A sufficient condition excluding finite maximal T is limsup_(t->T) [(T-t) sqrt(Y lambda)/nu]<c1; in particular a zero limit suffices. No numerical value of c1 is claimed. Define dimensionless A=Y sqrt(tau)/nu^(3/2), B=sqrt(nu tau)/ell. Their product equals tau sqrt(Y lambda)/nu. Hence a hypothetical singularity cannot simultaneously satisfy

 sup_(t near T) A(t)<infinity AND B(t)->0.

Thus if an enstrophy-type-I upper bound holds, and the actual least-direction variation length is much longer than the diffusive scale sqrt(nu tau), the singularity is excluded. This does not assume axial symmetry. Here enstrophy-type-I is precisely the bound on A, not the conventional velocity L-infinity type-I hypothesis, and ell is defined spectrally in L2, not by a geometric drawing. A visible elongated vortex need not imply this bound on ell for the full vorticity. Nor is the bound on A known for all putative singularities. The criterion remains conditional.

## 3. Exact anisotropic countercontrol: aspect ratio alone does not close the clock

Revisit AXIAL-HEIGHT02, with compact smooth pure-swirl reference w(X,Y,Z)=(-Y,X,0) f(X^2+Y^2)g(Z), nontrivial smooth compact cutoffs. Let e=||w||_2^2/2, gp=||grad_h w||_2^2, gz=||partial_Z w||_2^2, gpz=||partial_Z grad_h w||_2^2, gzz=||partial_Z^2 w||_2^2, all positive. Set H=ell0^(1-beta) a^beta, 0<beta<1, with a decreasing to zero, v=nu/a*w(x_h/a,z/H). Each slice is smooth, compact and solenoidal; it is an assigned kinematic family, NOT an NS momentum solution. Choose the energy-law clock

 a'=-nu/(beta e)*(gp/a+gz*a/H^2).

Then E_v=nu^2 H e satisfies E_v'=-nu||grad v||_2^2 exactly and a^2 is comparable to nu(T-t) at its finite collapse time. By solenoidality, ||curl v||_2^2=||grad v||_2^2 and the same identity applies to partial_z v. Therefore

 Y_v=nu^2(H gp/a^2+gz/H),
 D_z=nu^2(gpz/(a^2 H)+gzz/H^3),
 a^4 Y_v D_z/nu^4=(gp+gz*a^2/H^2)(gpz+gzz*a^2/H^2),
 ell_z^2/H^2=(gp+gz*a^2/H^2)/(gpz+gzz*a^2/H^2),

where ell_z=sqrt(Y_v/D_z). As a/H->0, ell_z is comparable to H and sqrt(Y_v D_z)/nu is comparable to nu/a^2. The reference profile is invariant under axial rotations as a vector field. The directional gradient covariance of its rescaled vorticity is consequently diagonal with equal transverse entries, and the vertical entry is D_z. The transverse entries have a strictly positive term of order nu^2 H/a^4, from the nontrivial transverse derivative of the curl of the horizontal pure swirl. Thus for sufficiently small a/H, D_z is the minimum eigenvalue and ell=ell_z. These estimates also follow directly by applying the div-curl identity to each differentiated v. The log recharge integral therefore diverges, while A is comparable to H/a and diverges as well. This demonstrates exactly how the energy equality and geometric aspect ratio may coexist with the necessary clock condition: the enstrophy is super-type-I in the defined sense. The family has divergent rotation amplitude and is not an actual NS solution; #263 already proved that a nonzero finite-energy pure swirl cannot persist as such. It is not a counterexample to global regularity.

## 4. Executed tests and limits

Actual exact rational JS audit executed before commit: 16 polynomial profile pairs, 128 anisotropic scale fixtures (beta=1/2, nu=ell0=1), independent radial integration-by-parts identity and positive profile moments, exact axial product and length scaling, energy-clock equality and two-sided bounds, and super-type-I lower bound. All passed. Polynomial test profiles have finite differentiability at the outer boundary; the argument uses C-infinity profiles. Reproduce node research/challenges/ns_r3_axial_height05.js. These finite checks are not a PDE solver, native CORE SAT execution, or a formal verification of the continuum argument. Native CORE NOT_RUN. Global regularity UNKNOWN. Independent continuum review pending. Main, active registry, scheduled orchestration, certificates and proof memory untouched.

Next attack must derive an actual dynamical upper bound on the product A*B, or a sublogarithmic integral bound, and cannot infer either one merely from a/H->0, finite energy or disappearing vortex height. This is the explicit unresolved bridge to a universal proof.
