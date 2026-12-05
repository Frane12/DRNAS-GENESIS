# NS R3 AXIAL-HEIGHT07 — averaged angular momentum and asymmetric circulation recharge

Independent research companion to #267 (AXIAL-HEIGHT06, CI run 47530700695 completed successfully). Unforced incompressible Navier–Stokes on R^3, viscosity nu>0, smooth finite-energy H^m prefix, m sufficiently large for all indicated integrations, and hypothetical finite maximal strong time T. Fix a straight axis (called z). No axisymmetry unless explicitly stated. All assertions concern the indicated sufficient conditions or explicit spatial profiles, not an unconditional global regularity theorem or novelty claim.

## 1. Exact mean angular momentum equation

For r>0, let an overbar denote the angular mean of cylindrical components or of a scalar, at fixed r,z,t. Write U for the axisymmetric vector field with components bar(u_r), bar(u_theta), bar(u_z), and v=u-U. This is the rotational group average of the velocity, so div U=div v=0. Put

 l=x_1 u_2-x_2 u_1=r u_theta,
 Gamma=bar(l)=r U_theta.

Gamma is reduced Eulerian circle circulation, not material circulation. The Cartesian momentum equation and product rule give exactly

 (partial_t+u.grad) l = -partial_theta p + nu (Delta l - 2 omega_3).

Indeed u.grad l=x_1 (u.grad)u_2-x_2 (u.grad)u_1, and Delta l=x_1 Delta u_2-x_2 Delta u_1+2 omega_3. Angular averaging eliminates the pressure derivative and gives bar(omega_3)=Gamma_r/r. Incompressibility makes advection a divergence. Define tau_r=bar(v_r v_theta), tau_z=bar(v_z v_theta). Cross terms average to zero. Consequently

 ** Gamma_t + U_r Gamma_r + U_z Gamma_z =
 nu (Gamma_rr - Gamma_r/r + Gamma_zz) + F, **
 F= -(1/r) partial_r(r^2 tau_r) - partial_z(r tau_z).

All terms are exact for the full three-dimensional momentum equation. No pressure closure or phenomenological vortex model is imposed. There is also the Cartesian identity

 F=-bar(v.grad(r v_theta))=-r bar((v.grad v).e_theta),

where v.grad v is the Cartesian vector convective derivative, including cylindrical connection terms if expressed in cylindrical coordinates. Thus |F|<=r bar(|v| |grad v|). In particular F=0 for an axisymmetric velocity. For compact smooth fields the integral of F with cylindrical measure r dr dz vanishes by the flux form; this does not constrain its local sign.

## 2. Maximum principle with recharge

Assume G0=||Gamma(0)||_infinity<infinity and define S(t)=integral_0^t ||F(s)||_infinity ds, with the norm over r,z and possibly infinite integral. When S(t) is finite on a compact smooth prefix, the scalar comparison principle gives

 ** ||Gamma(t)||_infinity <= G0+S(t). **

For detail, smoothness and rotation averaging give Gamma(0,z,t)=0 at the axis (the first angular average of a constant Cartesian horizontal vector is zero). One may work on r>=epsilon with outer spatial truncation, use the spatially constant time barrier G0+S(t) and an arbitrarily small exponentially growing multiple of 1+r^2+z^2, then remove the truncations. The latter dominates the at-most-linear spatial growth of Gamma on compact smooth H^m prefixes; bounded U and (partial_rr-r^-1 partial_r+partial_zz)(r^2+z^2)=2 permit the comparison. The axis boundary contribution tends to zero since |Gamma|<=r ||u||_infinity. Apply the argument to both signs; locally time-integrable forcing can be treated by an absolutely continuous time barrier. Infinite S makes the bound vacuous. In particular S(T)<infinity suffices for bounded mean circulation, as does the stronger condition integral_0^T sup_(r,z) r bar(|v||grad v|) dt<infinity. This condition is not deduced from ordinary energy.

## 3. Closing the unbounded-amplitude escape for coherent elongated profiles

Use the fixed-direction axial energy gate of #267,

 E=||u||_2^2/2, X=||grad u_h||_2^2,
 R_z=E ||partial_z u||_3^2/(nu^2 X).

For a nonzero smooth solution, a sufficiently small upper bound R_z<r_* on a terminal interval suffices for continuation (see #267, including its E(T-)=0 case); the universal r_*>0 need not be numerically specified. Suppose an actual solution on a terminal interval has the global rescaled representation

 u(t,x)=(nu A(t)/a(t)) V_t(x_h/a(t),(z-c_z(t))/H(t)),

with positive a,H,A, the same fixed axis, arbitrary translations along it, and dimensionless profile bounds

 ||V_t||_2<=M, ||partial_Z V_t||_3<=M,
 ||grad_h (V_t)_h||_2>=m>0,
 sup_(rho,Z) |rho bar((V_t)_theta)(rho,Z)|>=g>0.

Here derivatives of the profile use rescaled spatial variables. The last assumption says the signed mean circular circulation detects a nonvanishing proportion of the profile amplitude; it excludes complete cancellation of opposite rotations, not merely a vanishing net global angular momentum. These are bounds on the entire rescaled field, not just a local vortex surrounded by uncontrolled velocity. No temporal rates or type-I bounds are assumed.

Changes of variables give

 E<=M^2 nu^2 A^2 H/2,
 ||partial_z u||_3^2<=M^2 nu^2 A^2 a^(-2/3) H^(-4/3),
 X>=m^2 nu^2 A^2 H/a^2,
 R_z <= (M^4/(2m^2)) A^2 (a/H)^(4/3).

Since Gamma=nu A rho bar(V_theta), its maximum satisfies g nu A<=||Gamma||_infinity<=G0+S(t). Therefore

 ** R_z <= (M^4/(2m^2 g^2)) [(G0+S(t))/nu]^2 (a/H)^(4/3). **

If [(G0+S(t))/nu] (a/H)^(2/3) ->0, the gate tends to zero and T cannot be the finite maximal strong time. In particular a/H->0 and finite total asymmetric recharge S(T) exclude singularity in this profile class, without prescribing the relative temporal shrinking rate. For an axisymmetric solution S=0 identically; this closes the unbounded-amplitude escape of #267 for this entire class of genuinely swirling axisymmetric profiles, even if the amplitude is not assumed bounded at the outset. It does not exclude general axisymmetric singularities without the profile and aspect-ratio assumptions.

Conversely, if a/H->0 and a finite maximal T exists in this class, there is a sequence t_j->T such that

 G0+S(t_j) >= c(M,m,g,r_*) nu (H(t_j)/a(t_j))^(2/3).

Thus S(T)=infinity is necessary within this class, with the stated scale-relative limsup lower bound, not an all-times rate and not a sufficient condition for blowup. Arbitrary 3D solutions need not have a coherent fixed-axis elongated profile or nonzero signed mean circulation. The missing global theorem would have to address those cases as well as an estimate on the actual source F.

## 4. Exact opposing control: asymmetry can generate either sign of mean rotation

For integer m>=1, p>=1, take a smooth compact radial cutoff chi(r^2) equal to 1 near r=0 and a nonzero smooth compact axial cutoff g(z). Define f(r)=r^m chi(r^2), h(r)=r^(m+2p) chi(r^2) and the smooth compact planar streamfunction

 psi=g(z)(f(r) cos(m theta)+h(r) sin(m theta)).

Define the spatial initial velocity by u_r=-(1/r)partial_theta psi, u_theta=partial_r psi, u_z=0, equivalently u_h=(-partial_y psi,partial_x psi). It is Cartesian smooth, solenoidal and finite energy, with U=0. Smoothness at the axis follows from the integer angular harmonics times polynomial radial factors and smooth cutoffs. The circular mean rotation initially vanishes identically. Direct angular integration yields

 tau_r=(m g(z)^2/(2r))(f h'-h f')
      = m p g(z)^2 r^(2m+2p-2) chi(r^2)^2,
 tau_z=0.

Hence F=-(1/r)partial_r(r^2 tau_r) is strictly negative wherever r>0 is sufficiently small and g(z)!=0, and changing h to -h gives strictly positive F there. At the initial time Gamma_t=F by Section 1. Standard local smooth existence realizes this instantaneous statement for actual unforced NS solutions with the indicated smooth compact initial data. This does not give a terminal blowup trajectory or prove indefinite recharge. It disproves a sign claim that non-axisymmetric structure can only reduce the signed angular mean; it can generate rotation from zero mean. Under isotropic NS scaling u_lambda=lambda u(lambda x,lambda^2 t), G scales as a scale-invariant circulation, F scales as lambda^2, and E at a time slice as lambda^-1. Hence small instantaneous global energy alone cannot control the maximum instantaneous F. There is no contradiction to the energy law or to global regularity.

## 5. Executed independent finite tests

Actual exact integer JS audit executed before commit: 192 polynomial radial profile fixtures verifying Wronskian, flux-convection equality, explicit recharge source, zero integrated radial source and opposing signs; 2048 arbitrary zero-mean finite angular Fourier coefficient flux identities subject to cylindrical incompressibility; 2048 Cartesian torque-cancellation identities. Total 4288 fixtures passed. Polynomial cutoff fixtures (1-r^2)_+^k have finite differentiability at the outer boundary; the analytic argument uses C-infinity profiles. Reproduce node research/challenges/ns_r3_axial_height07.js. The finite checks verify algebra, not continuum proof completeness, actual terminal NS evolution or native CORE SAT decisions. Native CORE NOT_RUN. Global regularity UNKNOWN. Independent continuum review pending. Main, active registry, scheduled orchestration, certificates and proof memory untouched.
