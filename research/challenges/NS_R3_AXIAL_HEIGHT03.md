# NS R3 AXIAL-HEIGHT03 — finite swirl work and axial return-flow obstruction

Independent companion to AXIAL-HEIGHT01 (#262) and AXIAL-HEIGHT02 (#263). Fixed nu>0, smooth finite-energy unforced incompressible Navier–Stokes on R^3 on [0,T), sufficiently regular and decaying for the energy integrations and circulation maximum principle below, with bounded initial reduced circulation. No novelty or global regularity claim. This note distinguishes axial return flow from its ability to sustain critical concentration.

## 1. Exact energy exchange (axisymmetry)

Write u=u_r e_r+u_theta e_theta+u_z e_z, with cylindrical radius r and no angular dependence. Define E_theta=1/2 integral u_theta^2, E_m=1/2 integral (u_r^2+u_z^2), D_theta=integral (|partial_r u_theta|^2+|partial_z u_theta|^2+u_theta^2/r^2), D_m=integral (|partial_r u_r|^2+|partial_z u_r|^2+|partial_r u_z|^2+|partial_z u_z|^2+u_r^2/r^2), with all integrals over R^3. From the angular and meridional momentum equations, incompressibility and integration by parts,

 E_theta' + nu D_theta = -J,
 E_m' + nu D_m = J,
 J=integral j, j=u_r*u_theta^2/r.

Pressure does no global work on the meridional divergence-free velocity. Positive radial velocity gives j>=0 (transfer from swirl to meridional flow); negative radial velocity gives j<=0 (transfer from meridional flow to swirl). This is a local sign for the exchange term, not a local sign for either full energy derivative; transport, pressure and diffusion fluxes remain in the local equations.

## 2. Finite total absolute work, and terminal estimate

The reduced circulation Gamma=r*u_theta satisfies the scalar drift-diffusion equation Gamma_t+u_r Gamma_r+u_z Gamma_z=nu(Gamma_rr-Gamma_r/r+Gamma_zz), Gamma=0 on the axis for smooth flow. Its maximum principle gives |Gamma|<=G0=||Gamma(0)||_infinity. For r>0,

 |j|=|Gamma|*|u_r/r|*|u_theta/r|
 <= (|Gamma|/2)*(u_r^2/r^2+u_theta^2/r^2).

The angular part of the Cartesian velocity-gradient norm for axisymmetric fields is exactly (u_r^2+u_theta^2)/r^2, so the ordinary energy identity yields, for 0<=s<t<T,

 integral_s^t integral_R3 |j| <= (G0/(2 nu))*(E(s)-E(t)).

In particular the absolute exchange is integrable up to any finite putative singular time, and its terminal tail tends to zero as s approaches T. This rules out an infinite amount of absolute swirl-meridional work, including cancellations, but it does not rule out infinite intensity on a shrinking volume. The two exchange directions separately have finite accumulated work. For a parabolic cylinder Q_l of spatial radius l and time length l^2/nu define G_l=ess sup_Ql |Gamma|, D_l=(1/(nu*l))*integral_Ql |grad u|^2, W_l=(1/(nu^2*l))*integral_Ql |j|. Then W_l <= (G_l/(2 nu))*D_l. Thus a vanishing circulation on a region with bounded normalized dissipation makes the normalized exchange vanish there. Neither bounded D_l nor vanishing G_l is deduced from energy alone. A finite unnormalized energy/work tail need not imply its normalized version tends to zero. No implication of full regularity is claimed.

## 3. Exact return-flow obstruction (no axisymmetry)

For an arbitrary smooth solenoidal finite-energy velocity field at a fixed time, consider the side of an infinite straight cylinder of radius R>0 around the z axis. The divergence theorem for finite height cylinders gives

 integral_{-L}^L integral_0^(2pi) R*u_r(R,theta,z) dtheta dz
 = - integral_{disk_R} [u_z(x_h,L)-u_z(x_h,-L)] dx_h.

By the spatial L2 bound there exists a sequence L_j->infinity along which both cap integrals tend to zero (the sum of the two squared L2 slice norms is integrable in L>0; apply Cauchy-Schwarz on the disk). Thus the signed lateral flux on this sequence tends to zero. If the lateral normal velocity has one sign everywhere on the cylinder, its integrated magnitude over increasing heights is nondecreasing. It must vanish, and continuity then makes the normal velocity identically zero on that side. Consequently any strictly inward patch at a fixed cylindrical radius forces some strictly outward patch on the same cylindrical side, and conversely. This is a geometric instantaneous return-flow statement; it does not give a lower bound on the swirl at the return patch, on a positive axial separation, or on its duration. It does not assert absolute integrability of the general signed side flux. For axisymmetric compact fields the same statement is the zero z-integral of u_r at each radius.

## 4. Opposite-sign control: return flow does not fix exchange direction

Take smooth compact even reference functions f(r^2), g(z), with g nonconstant, and u_theta=r*f(r^2)*g(z). Set A=u_theta^2/r=r*f^2*g^2. Choose compact meridional streamfunction psi=r^2*f^2*g*g', u_r=-psi_z/r, u_z=psi_r/r. The field extends smoothly through the axis and is solenoidal. Integration by parts in z gives

 J=-2*pi*integral psi_z*A dr dz=2*pi*integral psi*A_z dr dz
 =4*pi*(integral_0^infty r^3*f^4 dr)*(integral_R (g*g')^2 dz)>0.

Replacing psi by -psi leaves the swirl and cylindrical return-flow condition unchanged but gives J<0. Both are legitimate smooth compact initial data; no full-time trajectory prescribed. This refutes a geometry-only assertion that the sign of global swirl work is fixed by the existence of axial return flow. At an inward patch the exchange is necessarily negative, but compensation may occur elsewhere. In nonaxisymmetric fields the angular gradient is ((partial_theta u_r-u_theta)e_r+(partial_theta u_theta+u_r)e_theta+(partial_theta u_z)e_z)/r, so the angular dissipation bound from Section 2 cannot simply be applied to arbitrary cylindrical components. For instance a smooth solenoidal compact extension of a locally constant Cartesian horizontal velocity has zero gradient on the constant neighborhood but nonzero cylindrical components there. It can be made with the curl of a cutoff vector potential. The axisymmetric decomposition and circulation maximum principle are not general 3D statements.

## 5. Executed finite checks and status

Executed exact JS BigInt rational audit in the chat before commit: 288 opposite-sign work fixtures (144 profile pairs), 144 zero net cylinder flux fixtures, 4096 pointwise work identity/inequality fixtures; total 4528 passed. The polynomial fixtures f=(1-r^2)_+^m, g=(1-z^2)_+^n with m,n=4,...,15 have finite boundary differentiability; the proof uses C-infinity profiles. Reproduce node research/challenges/ns_r3_axial_height03.js. Arithmetic fixtures are not a PDE solver, formal continuum theorem checker, or native CORE SAT execution. Native CORE NOT_RUN. Global regularity UNKNOWN. Independent continuum review pending. Existing main, active registry, scheduled orchestration, certificates and proof memory untouched.

Next attack: control the scale-normalized energy exchange and positive vortex stretching simultaneously, including the return region and possible anisotropic shrinking of the active set. Finite unnormalized exchange alone is insufficient; an unconditional rate or additional dynamical estimate is needed.
