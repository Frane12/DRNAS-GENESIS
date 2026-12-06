# NS R3 AXIAL-HEIGHT06 — horizontal enstrophy, axial energy gate and rate-free elongated-core obstruction

Research companion to #262–266. AXIAL-HEIGHT05 CI 47529972077 completed successfully. Consider the unforced incompressible Navier–Stokes equations on R^3, fixed nu>0, smooth finite-energy H^m prefix (m sufficiently large for all integrations and continuation), with a hypothetical finite maximal strong time T. The z axis is any fixed spatial direction after a rotation. No axisymmetry or vortex-count hypothesis. This is a sufficient criterion and a rate-free exclusion of a controlled anisotropic class, not an unconditional global proof or novelty claim.

## 1. Exact axial cancellation and horizontal enstrophy

Write u_h=(u_1,u_2), omega=curl u, q=omega_3, w=partial_3 u, Y=||grad u||_2^2=||omega||_2^2, D=||grad^2 u||_2^2=||grad omega||_2^2, E=||u||_2^2/2. Define X=||q||_2^2+||w||_2^2 and Z=||grad q||_2^2+||grad w||_2^2. The two-dimensional div-curl identity on horizontal planes and incompressibility give

 ||grad_h u_h||_2^2=||q||_2^2+||partial_3 u_3||_2^2,
 X=||grad u_h||_2^2, Z=||grad^2 u_h||_2^2.

The last identity follows by applying the first to each differentiated solenoidal field; it also follows by Fourier transformation. There is no assumption that u_3 vanishes. The exact equations are

 (partial_t+u.grad) q - nu Delta q
    = q w_3 + w_1 partial_2 u_3 - w_2 partial_1 u_3,
 (partial_t+u.grad) w - nu Delta w
    = -(w.grad)u - grad partial_3 p.

Here w_j are Cartesian components of w, not further derivatives. In the first equation the two products (partial_2 u_3)(partial_1 u_3) cancel identically. The second pressure term vanishes in the L2 pairing with the divergence-free w. Consequently

 (1/2) X' + nu Z
 <= C integral |grad u| |w| (|q|+|w|)
 <= C ||w||_3 sqrt(Y) sqrt(Z).

The last step uses Holder with exponents 2,3,6 and homogeneous Sobolev on q,w. Young's inequality yields, for a universal C,

 ** X' + nu Z <= C/nu * Y ||partial_3 u||_3^2. **

This is a full 3D nonlinear estimate, not a pure-swirl ansatz or a linearized equation.

## 2. Two horizontal-component bounds for full enstrophy

Differentiating NS, integrating by parts, and using divergence-free advection gives

 (1/2)Y'+nu D = - sum_(i,j,k=1)^3 integral (partial_k u_i)(partial_i u_j)(partial_k u_j).

Every summand with i or j horizontal contains a derivative of u_h. For i=j=3 use partial_3 u_3=-partial_1 u_1-partial_2 u_2. Thus the absolute value of the cubic term is bounded by

 C integral |grad u_h| |grad u|^2
 <= C sqrt(X) Y^(1/4) D^(3/4).

The second estimate is Holder and 3D L4 interpolation. Absorption gives

 ** Y' <= C nu^(-3) X^2 Y. **

There is a second, scale-critical bound. In each summand integrate the derivative of a horizontal velocity component by parts, moving it onto the other two first derivatives (for i=j=3 first replace the divergence as above). The resulting terms are bounded in magnitude by

 C integral |u_h| |grad u| |grad^2 u|
 <= C ||u_h||_3 D.

We used homogeneous Sobolev ||grad u||_6 <= C sqrt(D). Hence sufficiently small ||u_h||_3/nu on a terminal interval makes Y nonincreasing there. Also interpolation gives

 ||u_h||_3 <= C ||u_h||_2^(1/2) ||grad u_h||_2^(1/2) <= C (E X)^(1/4).

Both estimates are valid without symmetry. All integrations may be justified by smooth approximation and the displayed finite norms on compact time subintervals.

## 3. Scale-invariant axial energy gate

For nontrivial flow E,X>0 (if X=0, u_h=0 by L2 and then partial_3 u_3=0 by divergence, so u=0). Set

 R_z(t)=E(t) ||partial_3 u(t)||_3^2/(nu^2 X(t)).

It is dimensionless, invariant under Navier–Stokes spatial/time scaling and under translations; it refers to a fixed direction, not an arbitrarily rapidly turning frame. With E'=-nu Y, Section 1 implies

 ** (E X)' <= -nu Y X (1-C R_z), **
 (log X)' <= C R_z (-E'/E).

Suppose limsup_(t->T) R_z(t) < 1/C, where C is the universal constant in the X estimate. Choose theta<1 and t0<T with C R_z<=theta on [t0,T). Integrating gives

 X(t)<= X(t0) (E(t0)/E(t))^theta,
 E(t) X(t)<= X(t0) E(t0)^theta E(t)^(1-theta).

There are two exhaustive cases because E is monotone and has a limit E_T>=0.

* If E_T>0, X is bounded, so the first inequality in Section 2 and Gronwall give bounded Y up to T.
* If E_T=0, E X->0, hence ||u_h||_3/nu->0. The second inequality in Section 2 absorbs the cubic term and bounds Y up to T.

Both contradict maximality of T by standard H1 strong continuation and uniqueness. Thus a sufficiently small upper bound on the gate near T excludes finite-time loss of regularity. In particular R_z->0 suffices. No numerical threshold is asserted. An arbitrary nonzero fixed direction may be used, but the proof cannot simply replace it by a time-dependent frame without additional rotation terms. A hypothetical singularity must fail this smallness criterion for every fixed direction. One-directional derivative regularity is a well-developed subject (Kukavica–Ziane, J. Math. Phys. 48 (2007), 065203, doi:10.1063/1.2395919; see also Nonlinear Analysis: Real World Applications 58 (2021), 103207, doi:10.1016/j.nonrwa.2020.103207). No claim that this formulation is novel or stronger than all known criteria.

## 4. Rate-free anisotropic obstruction

Suppose an ACTUAL smooth finite-energy solution on a terminal interval admits a global spatial rescaling

 u(t,x)=(nu/a(t)) V_t((x_h-c_h(t))/a(t),(x_3-c_3(t))/H(t)),

where a,H>0, the axis direction is fixed, translations c(t) are arbitrary, and the time-dependent dimensionless profiles obey the uniform bounds

 ||V_t||_2<=M, ||partial_Z V_t||_3<=M, ||grad_h V_(t,h)||_2>=m>0.

Here grad_h is differentiation in the two rescaled horizontal coordinates. These are hypotheses about the entire field, not about a hand-selected local core amid uncontrolled other structures. No differentiability or specific time scaling of a,H,c,V_t is required for the following slice estimates. In particular neither enstrophy type-I nor a(t) comparable to sqrt(nu(T-t)) is assumed. By change of variables,

 E <= (M^2/2) nu^2 H,
 ||partial_3 u||_3^2 <= M^2 nu^2 a^(-2/3) H^(-4/3),
 X >= m^2 nu^2 H/a^2.

Therefore

 ** R_z <= (M^4/(2m^2)) (a/H)^(4/3). **

If a/H->0, the gate tends to zero, and Section 3 excludes a finite maximal smooth time. The conclusion also holds for a uniformly sufficiently small ratio relative to the profile bounds. This rules out a controlled coherent elongated critical-amplitude family even with super-type-I enstrophy and without prescribing the relative rate of time collapse. In particular it closes the elongated-profile escape tested in AXIAL-HEIGHT05 when the field really stays in this class and satisfies the momentum equation. No conclusion that all singular solutions have this shape, that every vortex has a unique axis, that these rescaled norms are automatically bounded, or that a local core admits the global rescaling.

A further useful sufficient statement follows from Section 1 without a lower profile bound. For fixed axis and fixed t0, if sqrt(T-t)/nu^(5/2) * integral_(t0)^t Y ||partial_3 u||_3^2 ds ->0, then X sqrt(T-t)/nu^(3/2)->0. Section 2 implies log(Y/Y(t0)) grows sublogarithmically as t->T. But the isotropic enstrophy inequality Y'<=C nu^(-3)Y^3 and H1 continuation imply Y>=c nu^(3/2)/sqrt(T-t) at a finite maximal T, a contradiction. This alternative criterion is also conditional. The rate-free gate proof above does not rely on it.

## 5. Exact kinematic escape: unbounded dimensionless amplitude

For clarity, aspect ratio alone still does not give the gate. Let W be a nonzero smooth compact solenoidal pure-swirl profile of the form (-Y,X,0) f(X^2+Y^2)g(Z), with nonzero axial derivative. Consider the assigned spatial fields

 v=(nu/a) A(a) W(x_h/a,z/H), H=ell^(1-beta) a^beta, A=K (H/a)^(2/3), 4/7<beta<1,

for a positive reference length ell and K>0. Put e=||W||_2^2/2, gp=||grad_h W||_2^2, gz=||partial_Z W||_2^2. The fields are smooth, solenoidal and finite energy at each a>0. They have

 E_v=nu^2 A^2 H e, X_v=Y_v=nu^2 A^2 (H gp/a^2+gz/H),
 R_z(v)= e ||partial_Z W||_3^2 A^2 (a/H)^(4/3)/(gp+gz*(a/H)^2).

As a->0, a/H->0 while R_z(v) approaches K^2 e ||partial_Z W||_3^2/gp; the value can be arbitrarily large. Energy is proportional to a^gamma with gamma=(7 beta-4)/3>0 and hence tends to zero. One can even prescribe the energy-law clock

 a'=-nu/(gamma e) (gp/a+gz*a/H^2).

This gives E_v'=-nu Y_v exactly and a finite collapse time with a^2 comparable to nu(T-t). The dimensionless amplitude A is unbounded, contrary to Section 4. These are assigned kinematic fields, NOT solutions of the full NS momentum equations; in fact AXIAL-HEIGHT02 excludes a nonzero finite-energy pure swirl persisting without meridional velocity. They do not prove singularity, and the energy identity alone cannot rule them out. This control identifies a precise unresolved obligation: show the true dynamics cannot escape through a growing dimensionless profile, loss of a fixed axis, or concentration among multiple interacting cores.

## 6. Executed independent finite tests

Actual BigInt JS audit executed before commit: 4096 axial vorticity source identities on trace-free gradient matrices, 4096 horizontal cubic production identities and bounds, 4096 solenoidal Fourier-mode div-curl identities, and 4096 exact rational anisotropic gate scaling checks using cubed norm expressions. Total 16384 passed. The audit checks algebra and rescaling only; it is not a PDE solver, formal continuum theorem checker, native CORE execution, or proof of the analytic estimate's universality. Reproduce node research/challenges/ns_r3_axial_height06.js. Native CORE NOT_RUN. Global regularity UNKNOWN. Independent continuum review pending. Main, active registry, scheduled orchestration, certificates and proof memory untouched.
