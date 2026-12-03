# RADIAL-FEED01 — local mechanical feeding, 5D radial comparison and pressure compensation

Research-only analytic adapter, parent CLOSED-CYCLE01 #208 exact head 0f22fc8d8013a42975d5734753b9056a13b682e0. Parent dedicated and common CI succeeded. No change to main, registry, scheduler, solver or theorem memory. No native new decision or numerical PDE trajectory.

## Local energy identity and conditional regularity

Fix a center x in R3, viscosity nu>0, smooth existing unforced incompressible solution on [t0,T), finite energy E(t)<=E0, normalized kinematic pressure p. Assume a suitable weak continuation at the candidate time T for application of the CKN local criterion. Write e=|u|^2/2,
    K(r,t)=int_Br e,
    D(r,t)=int_Br |grad u|^2,
    F(r,t)=int_boundaryBr (p+e) u.n .
The mechanical flux F is outward when positive; a pressure gauge depending only on time cancels since int_boundary u.n=0. The exact local kinetic energy identity e_t+div((e+p)u)=nu Delta e-nu|grad u|^2 gives
    K_t=nu(K_rr-2K_r/r)-nu D-F .
This separates viscous boundary diffusion from dissipative destruction of kinetic energy. A single negative F does not imply instability.

Let W=K/r^3. Algebraically,
    W_t-nu(W_rr+4W_r/r)=-(nu D+F)/r^3 .
The radial operator is the five-dimensional Laplacian, only a mathematical transform, not an extra physical dimension. Smoothness at the fixed center makes W a smooth even radial function at r=0 on every compact smooth prefix.

For fixed r0>0, gamma>0, define a(t)=sup_{0<r<=r0} [-F(r,t)]_+/(K(r,t)+gamma r^3). Suppose a is integrable on [t0,T). Then Y=W+gamma satisfies Y_t-nu Delta_5 Y<=a(t)Y. Initial and boundary data are bounded by C0=max(sup_{0<r<=r0}Y(r,t0), E0/r0^3+gamma), using the global energy inequality. Apply the parabolic comparison principle on the 5D ball, with integrating factor exp(-int a), on compact smooth subprefixes. Uniformly r<=r0, t<T, Y<=C=C0 exp(int_{t0}^T a).

For r<=r0/2 with T-r^2/nu>=t0 use a radial cutoff phi(s)=1 for s<=r, =1-10z^3+15z^4-6z^5 for z=(s-r)/r in [0,1], zero for s>=2r. It is C2, monotone, 0<=phi<=1, Delta phi<=6/r^2 (max absolute second derivative in z is 10/sqrt(3)<6). The local balance and F_-<=a(t)(K+gamma s^3)<=a(t)C s^3 imply
    int e phi <= 8 C r^3,
    nu int e Delta phi <= 48 nu C r,
    int (e+p)u.grad phi = int_r^2r phi'(s)F(s)ds <=8 C r^3 a(t).
After integrating from T-r^2/nu to T on smooth prefixes and taking the limit, obtain
    (nu r)^(-1) int_{T-r^2/nu}^T int_Br |grad u|^2 <= (8 C/nu^2)(7+int a) r^2 .
By Caffarelli–Kohn–Nirenberg epsilon regularity the point (x,T) is regular. Equivalently a candidate singular point must have int a=infinity for every fixed local starting cylinder. If F>=0 throughout those spheres then a=0, a sufficient special case. Not a necessary condition for regularity, and not a universal bound on a. No claim that every smooth fluid has outward flux. A bound uniform over centers also bounds pointwise velocity on the smooth prefix by taking r->0.

## Exact ball-averaged pressure and angular compensation

Convolving the Newton kernel N=1/(4 pi |z|) with uniform measure on B_R gives Hessian -I/(4 pi R^3) inside, (3 nn^T-I)/(4 pi |z|^3) outside. Hence the ball mean of the normalized Poisson pressure is
    p_B = -K(R)/(2 pi R^3) + (1/(4 pi)) int_out (2 u_r^2-|u_tan|^2)/|z|^3 .
In particular -E0/(2 pi R^3)<=p_B<=E0/(pi R^3). This is a fixed-radius bound, not a pressure floor uniform as R->0. For arbitrary center, increments delta u=u(x+z)-u(x), A(s)=sphere mean of radial increment squared, B(s)=sphere mean of tangential increment squared. Constantin's local formula, ball-averaged in radius, gives
    p(x)-p_B = int_0^R (2A-B) ds/s + (1/R^3) int_0^R s^2(A+B) ds.
Thus a uniform upper bound of int_0^R [B-2A]_+ ds/s for fixed R controls negative pressure at every center. Use normalized pressure, not arbitrary additive time function. Seregin–Sverak (2002) proves regularity under suitable control of its negative part, including a uniform lower bound. No uniform angular-defect bound has been derived. Pressure is nonlocal; do not identify pressure depression with positive mechanical energy input.

For symmetric trace-free S, skew W and Gaussian envelope exp(-|x|^2/(2R^2)), construct
    u=exp(-|x|^2/(2R^2))[(1-|x|^2/(3R^2)) Sx + x(x.Sx)/(3R^2)+Wx].
It is exactly solenoidal and has finite energy. Set sigma=tr S^2, omega=||W||_F^2. The angular averages follow from isotropic spherical moments:
    p(0)=R^2(7 sigma/90-omega/6),
    E=pi^(3/2) R^5(7 sigma/48+omega/4).
At omega=7 sigma/15 the center pressure is zero even with nonzero rotation. Negative and positive pressure are both possible. Fixed-energy concentration u_b=b^(3/2)u(bx) multiplies p(0) by b^3 and does not change E, refuting an energy-only uniform pressure floor over arbitrary initial data. This is not a time-evolving singular solution.

## Adverse scalar ledger

At nu=1, tau=1-t>0 choose K=sqrt(tau) r^3/(r^2+tau)^(3/2), D=r^3/(2 sqrt(tau)(r^2+tau)^(3/2)), F=-K[15 tau/(r^2+tau)^2+3/(2(r^2+tau))]. Exact radial balance, finite total E=sqrt(tau), E'=-D(infinity), F(infinity)=0. Nevertheless W(r=sqrt(tau)) is proportional to 1/tau and (1/r) int_{1-r^2}^1 D(r,t)dt=1/sqrt(2). The relative inward flux F_-/K=9/(2 tau) at r=sqrt(tau); adding gamma r^3 to denominator does not cure divergence near T. This is scalar bookkeeping only; no realizable solenoidal velocity or Poisson pressure has been established. It shows that the local scalar and global energy laws do not automatically close the feeding bound.

The previous pure Gaussian self-similar rotation example has zero spherical mechanical flux (u.n=0) but a nonzero tangential PDE residual despite satisfying global energy; not a solution. The radial reduction excludes concentration at a fixed center for any actual solution with F>=0 on all its local spheres, without requiring the Gaussian shape.

## Verification and scope
Symbolic audit with exact fractions and SymPy: 125 polynomial radial-operator fixtures, 257 rational cutoff checks, 87 Gaussian sign cases (45 negative, 12 zero, 30 positive), 261 concentration checks, 375 ball-pressure kernel inequalities, 64 dyadic budget checks, scalar exact identities. Finite tests support algebra only. The analytic implication requires independent review. Global regularity UNKNOWN. Continuous R3 trajectory NOT_RUN; native decision NOT_RUN. Next proof obligation: derive an integrable bound for inward mechanical feeding or a weaker sufficient local criterion directly from the coupled pressure/velocity PDE, not from a hypothesized pressure floor, core geometry, or finite energy alone.

References: G. Seregin and V. Sverak, Navier-Stokes Equations with Lower Bounds on the Pressure (2002), DOI 10.1007/s002050200199; P. Constantin, Local formulae for the hydrodynamic pressure and applications (2014), DOI 10.1070/RM2014v069n03ABEH004896; Caffarelli, Kohn, Nirenberg, Partial regularity of suitable weak solutions of the Navier-Stokes equations (1982).
