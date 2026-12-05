# NS R3 VORTEX-LOCK21 — localized annular energy transport and inverse-exterior gradient cost

Research-only successor to LOCK20 #255 exact head ffba60307d889d99f0790c90fd791c8198d08da3, whose arithmetic CI 47506209740 completed successfully. Scope: arbitrary sufficiently smooth finite-energy unforced incompressible R3 solution on a compact smooth window, constant physical viscosity nu>0, normalized Poisson pressure. Use the fixed-window inertial normalization of LOCK20. No geometric hypothesis, anisotropy hypothesis, claim of literature novelty or global theorem. Main, active registry, scheduled orchestration, earlier certificates and proof memory unchanged.

## 1. Normalization and a local energy transfer observable

With fixed physical center a, radius R, interval length h, let E_*=(1/h)int int_{B_R(a)}|u|^2 dx dt>0. Set y=(x-a)/R, theta=(t-t0)sqrt(E_*)/R^(5/2), U=R^(3/2)u/sqrt(E_*), P=R^3 p/E_*. The normalized viscosity mu=nu sqrt(R)/sqrt(E_*)=1/Re_*, interval [0,kappa] with kappa=h sqrt(E_*)/R^(5/2). Define
 epsilon=sup_theta int_{|y|>1} min(1,(2/|y|)^5)|U|^2 dy,
 M^2=sup_theta ||U||_2^2,
 C0(theta)=int_B1 |U|^2 dy, so average C0=1,
 G_A(theta)=int_{5/4<|y|<5}|grad U|^2 dy, D_A=(1/kappa)int G_A dtheta,
 Delta=(E(t0)-E(t1))/E_*=mu int ||grad U||_2^2 dtheta >= mu kappa D_A.
Here E(t)=||u(t)||_2^2/2. All quantities are dimensionless and invariant under NS scaling of the window.

Use a fixed nonnegative radial C2 cutoff chi, equal to 1 on r<=2, zero on r>=3, with chi=1-10(r-2)^3+15(r-2)^4-6(r-2)^5 on 2<=r<=3. It satisfies 0<=chi<=1, chi'<=0. The usual smooth local energy identity (test momentum by chi U, with pressure and viscosity retained) gives
 e_chi(kappa)-e_chi(0)+mu int_0^kappa int chi |grad U|^2 = int_0^kappa [int (|U|^2/2+P) U.grad chi + (mu/2)int |U|^2 Delta chi] dtheta,
 e_chi=(1/2)int chi |U|^2.
Let J_chi denote this signed left side, net energy transported into the weighted core, including diffusion through the cutoff, and tau=|J_chi|/kappa. This is not absolute flux, not total core dissipation, and not the rate of change of a moving radius. All windows use a fixed cutoff. Standard local energy and pressure decomposition tools: D. Chae, Localized energy equalities for the Navier-Stokes and the Euler equations, Adv. Math. 254 (2014), 69–78; for the pressure constant subtraction method see Quantitative Regularity for the Navier–Stokes Equations Via Spatial Concentration, Commun. Math. Phys., doi:10.1007/s00220-021-04122-x. The specific inequality below is independently derived from the smooth momentum equation and elementary estimates; no novelty assessment.

## 2. Full pressure-aware annular transport estimate

Split P via Riesz transforms of U tensor U into three sources r<=3/2, 3/2<r<4, r>=4; name them P_in, P_near, P_out. No restriction on where pressure acts. On the fixed shell 2<r<3 the separated inner-source pressure kernel is bounded and
 |P_in|<=C(C0(theta)+epsilon).
For the outer source, subtract P_out(0,theta), which does not affect the integral because int U.grad chi=0 by incompressibility and compactness. For |y|<=3, |z|>=4, the derivative bound on the Newton Hessian along the segment from 0 to y gives
 |K_ij(y-z)-K_ij(-z)|<=C |z|^-4.
Thus
 |P_out(y)-P_out(0)| <= C int_{|z|>=4} |U(z)|^2 |z|^-4 dz
 <= C epsilon^(4/5) M^(2/5)
by Holder against the weighted exterior kinetic energy and the full L2 energy. Constants universal for the specified fixed shells, not optimized. Unlike a raw pressure bound C M^2 this uses the gauge-invariant pressure oscillation and the averaged inner energy.

On 5/4<r<5, ||U||_2<=C sqrt(epsilon). Use a smooth cutoff supported on that shell and equal to one on 3/2<=r<=4. Sobolev and interpolation yield
 ||U||_{L3(3/2<r<4)} <= C epsilon^(1/4)(G_A+epsilon)^(1/4).
L^(3/2) boundedness of the double Riesz transforms gives ||P_near||_(3/2)<=C||U||_{L3(3/2<r<4)}^2. Consequently the near pressure flux plus advective flux have absolute value <= C epsilon^(3/4)(G_A+epsilon)^(3/4). The inner and outer fluxes are bounded by C sqrt(epsilon)(C0+epsilon+epsilon^(4/5)M^(2/5)) using shell L1 controlled by shell L2; the diffusion term is <=C mu epsilon. Time average uses average C0=1 and concavity of x^(3/4). We obtain
 tau <= C [ (epsilon D_A)^(3/4) + sqrt(epsilon) + epsilon^(3/2) + epsilon^(13/10) M^(2/5) + mu epsilon ].
This estimate bounds net transport for ANY smooth window under the definitions, including isotropic core stresses, arbitrary velocity direction, and nonzero far background. It even bounds the time integral of absolute values of the instantaneous integrated flux terms (using the gauge-subtracted outer pressure), but does not estimate pointwise absolute flux density independently of pressure gauge. At epsilon=0, all transfer is zero. No gradient norm of the pressure is assumed to be finite uniformly near a hypothetical singularity.

## 3. Necessary shell gradient cost in active transport windows

Assume a sequence of windows has tau>=tau0>0, M<=M0, 0<mu<=mu0 and epsilon->0. For sufficiently small epsilon, the last four terms of the bound are smaller than tau0/2 after multiplication by C. Therefore
 D_A >= c/epsilon,
 Delta >= c mu kappa/epsilon,
 epsilon >= c mu kappa/Delta
where c>0 depends on the specified tau0 and the fixed inequalities. No anisotropy or orientation assumption. The exponent 1 is stronger than LOCK20's exponent 2/5, but the hypotheses differ: this is a cost of sustained net annular energy transport, not a bound for all rotating or concentrating cores. The gradient cost is localized to the surrounding shell rather than the whole domain. Delta=0 cannot coexist with tau>=tau0 and sufficiently small epsilon.

A useful contrapositive follows directly from the estimate and D_A<=Delta/(mu kappa):
 tau <= C [ (epsilon Delta/(mu kappa))^(3/4) + sqrt(epsilon)+epsilon^(3/2)+epsilon^(13/10)M^(2/5)+mu epsilon ].
For sequences with kappa>=kappa0>0, bounded M and mu, Delta->0 and epsilon->0, if epsilon/mu is bounded then tau->0. If kappa is additionally bounded above, the total normalized transfer J_chi tends to zero as well. If the windows approach a finite terminal time T, their global energy drops tend to zero from ordinary dissipation integrability, and Delta->0 when E_* stays bounded away from zero. This last energy-atom regime is conditional, not asserted for all singularities.

Crucial negative answer to the proposed product-decay route: LOCK20 already implies Re_* epsilon^(2/5)>= c kappa/Delta under its own persistent-anisotropy assumptions. In the NEW active-transport regime above, the improved cost instead gives
 Re_* epsilon^(2/5) >= c^(2/5) mu^(-3/5) (kappa/Delta)^(2/5).
If mu->0 and Delta->0 with kappa bounded below, this lower bound DIVERGES. There is no proof that the product must decay. In fact, if nonvanishing transfer and shrinking exterior energy are sustained, the required physical energy budget forces relative exterior energy to stay large enough compared with mu. It does NOT force divergent physical dissipation for arbitrary allowed scalings. As a scalar ledger, epsilon=q^20, mu=q^40, D_A=q^-20, kappa=1 has Delta=q^20->0 while D_A=epsilon^-1 and the product equals q^-32. This is not a realizable NS trajectory, only an obstruction to deducing a contradiction from these inequalities alone.

The main unresolved gap is whether an actual hypothetical singularity must have windows with tau bounded below, and how such windows are distributed across scales. It is not justified to assume energy crosses a fixed annulus at a fixed normalized rate merely because high vorticity or L3 concentration grows inside it. Shrinking energy quantiles or moving cutoffs require tracking their actual time evolution and the boundary-motion term. A core may already be inside the test shell, the net flux may cancel, or E_* may vanish. Thus this result does not give the needed universal critical-feed budget of LOCK18, nor prove global regularity.

## 4. Independent exact spatial flux controls

For compact radial swirls w=f(r)(-y,x,0) with f=(1-r^2/16)_+^k, k=3,...,8, take d=curl(z w) and U_lambda=w+lambda d. These are solenoidal, w.d=0 and the azimuthal/poloidal cross pressure source has zero divergence by axisymmetry (also checked symbolically). Let J(r)=int_0^r s^4 f(s)^2 ds. Actual decaying Poisson pressure of w has degree-two coefficient p2=-2J/(3r^3), verified by the radial pressure ODE. Bernoulli B has coefficient B2=p2-r^2 f^2/3. Then d_r=2r f P2(c) and d_theta=-r c sqrt(1-c^2)(3f+r f'), c=z/r. Define instantaneous inviscid cutoff transport F_chi(U)=int (|U|^2/2+p[U]) U.grad chi. Its first variation at lambda=0 is exactly
 dF_chi/dlambda = (8pi/5)int_2^3 chi'(r) r^3 f B2 dr >0.
The derivative of the instantaneous viscous cutoff flux (mu/2)int |U|^2 Delta chi is zero because w.d=0. Independently differentiate the local momentum work at the same state. The first variation of -int chi U.((U.grad)U+grad p) is -int chi d.grad B[w], since cross pressure vanishes and w.d=0 cancels the paired advection terms. The radial/polar angular integral equals -(8pi/5)int_0^3 chi r^2 [r f B2'+(3f+r f')B2] dr. Direct exact polynomial integration matches the flux variation for all six profiles without numerical quadrature. This checks nonzero local energy transport in admissible spatial fields and the signs of the full pressure-aware local identity, not any finite-time lower bound tau. The compact profiles have finite differentiability at r=4; smooth radial approximants preserve strict first-variation signs since the cutoff is away from the support boundary and the integrals converge. No claim these are time trajectories or near-isolation cases.

## 5. Executed checks and status

Actually executed local Python/SymPy/Fraction script in this turn. Six exact radial profile comparisons of surface flux and independently computed full inviscid momentum work; spherical angular moments; cutoff boundary matching through order 2; pressure radial ODE, divergence-free perturbation, cross pressure cancellation; 512 exact rational exponent checks including the scalar escape. All passed. Local script SHA256 f233116da32a50832acfbc4617cd0b4050b9bdd8b0b3073d0854b152910c48b9 and Git blob a6e84dc7e03b889eecdd483dc9d0bc18a1e384c2. Reproduce python research/challenges/ns_r3_vortex_lock21.py. These checks are initial-state analytic expressions and finite algebra, not a fluid trajectory, independent theorem verifier, or native CORE SAT test. Next direction: analyze energy transfer between actual time-dependent concentration quantiles and shell-motion term, or find a shape-independent critical norm transport constraint for vanishing-energy cores. Retain all earlier adverse controls. Universal regularity UNKNOWN, independent analytic review pending; PR-only reproduction audit, no main/registry/scheduler changes.
