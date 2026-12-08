# NS R3 Z-COLLAPSE10 — remote pressure reactivation and terminal localization

Research-only sequel to #280 (dedicated CI 47562908980 success) and #279. Scope: unforced classical incompressible NS on R3, nu>0, smooth finite-energy H^s prefix with sufficient regularity for the following identities, e.g. smooth compactly supported solenoidal initial velocity and its local classical solution. No claim of novelty or global regularity. Main, native registry, proof memory and scheduler unchanged.

## 1. Full strain dynamics and the zero crossing

Let A=grad u, S=(A+A^T)/2, Omega=(A-A^T)/2, omega=curl u, H=Hess p. Taking the symmetric part of D_t A=nu Delta A-A^2-H gives
    D_t S = nu Delta S - S^2 + (|omega|^2 I-omega tensor omega)/4 - H.
Let lambda2 be the simple middle eigenvalue of S, with unit eigenvector e. At an initial slice where lambda2=0, grad S=0, Delta S=0, omega=0 and u=0 at the point, ordinary symmetric eigenvalue differentiation gives partial_t lambda2=-e^T H e. Thus the vanishing local bridge in #280 is not an autonomous invariant. The pressure is the actual full momentum pressure, not an externally prescribed force.

## 2. Exact compactly supported opposite-crossing initial data

Set A0=diag(-1,1,0) in xyz coordinates. For a smooth radial cutoff chi, equal to one on the unit ball and zero outside radius 2, define U=curl[chi(x)((A0 x) cross x)/3]. This is compact smooth divergence-free, and U=A0 x on the unit ball by the curl identity for trace-free homogeneous linear fields. In that ball S=A0 and omega=0, with lambda2=0 simple and e=e_z. At the origin u=0 and Delta S=0.

For e0=e_z or e_x take c=4 e0 and V_c(y)=phi(|y-c|^2) e0 cross (y-c), with any nonzero smooth nonnegative radial bump phi supported in [0,1). V_c is compact smooth divergence-free and lies in the unit ball centered at c. Its support is disjoint from U. Each u0=U+a V_c, a>0, has exactly the same local velocity and all derivatives near the origin. Standard local smooth NS existence gives actual time derivatives at t=0.

Pressure satisfies -Delta p=partial_i partial_j(u_i u_j). With N(r)=1/(4pi|r|), disjoint supports imply p=p_U+a^2 p_V, up to an irrelevant additive constant under the standard finite-energy normalization. At the origin, the remote contribution to e_z^T H e_z is an ordinary absolutely convergent integral of D^4 N(-y)[e_z,e_z,V_c(y),V_c(y)]. For unit e, n=r/|r| and arbitrary v,
  4pi |r|^5 D^4 N(r)[e,e,v,v]
  =105(e·n)^2(v·n)^2
    -15[(v·n)^2+|v|^2(e·n)^2+4(e·v)(e·n)(v·n)]
    +3[|v|^2+2(e·v)^2].
Here V_c(y)·y=0 because c lies on the swirl axis. For e0=e_z, e_z·V_c=0 and (e_z·n)^2>=9/25 since |y|<=5 and |y_z|>=3. The displayed contraction is <=-(12/5)|V_c|^2. Consequently the remote H_zz is strictly negative. For e0=e_x, |y_z|<=1 and |y|>=3, so (e_z·n)^2<=1/9. The contraction is >=(4/3)|V_c|^2 (including the nonnegative 6(e_z·V_c)^2). Thus H_zz is strictly positive. Both integrals are nonzero since V_c is nonzero on positive-measure sets. The corresponding magnitude lower bounds use |y|<=5, giving constants (12/5)/(4pi*5^5) and (4/3)/(4pi*5^5) times ||V_c||_2^2.

Choose a sufficiently large that the remote term dominates the fixed finite H_zz from U for both cases. The two remote fields are rigid rotations of each other and have identical L2 norms, hence the two full initial velocities also have the SAME kinetic energy for the same a. They have opposite signs of partial_t lambda2 at the origin (positive for the z-centered swirl, negative for the x-centered swirl). This is an exact initial-time statement for actual smooth NS solutions, with identical local velocity germs and identical total initial energy. It refutes a purely local invariant sign condition at a vanished middle eigenvalue, not eventual global depletion or regularity. No global condition lambda2<=0 is assumed for these fields, and no singular solution is constructed.

## 3. Far-pressure Hessian: finite critical-time budget

For any spatial point x, unit direction e and R>0 define H_far,e(x,t;R) by integrating D^4 N(x-y)[e,e,u(y,t),u(y,t)] only over |x-y|>=R. This is a split of the pressure-Hessian singular integral, not the Hessian of a moving output truncation. All contact terms and near cancellations belong to the remainder H_near,e=e^T H e-H_far,e. From the displayed fourth derivative formula, |D^4 N[e,e,v,v]|<=204|v|^2/(4pi |r|^5) (the crude coefficient uses Cauchy-Schwarz, not a sharp tensor norm). Ordinary energy E(t)=||u(t)||_2^2/2<=E0 gives the uniform bound
    |H_far,e(x,t;R)| <= (102/pi) E0 R^(-5).
A second bound follows by Holder with |r|^-5 in L^(3/2)(|r|>=R), ||u||_6^2<=C||grad u||_2^2, so |H_far,e|<=C Z(t)/R^3 with Z=||omega||_2^2. Neither estimate assumes a fixed vortex center or axis.

For any hypothetical finite maximal smooth time T, set tau=T-t, tau0=T-t0, L=log(tau0/tau) on t0<=t<T. For E0>0 choose
    R(t)^5=E0*tau^2*(1+L)^2.
Then R(t)>0 tends to zero but
    tau^2 sup_(x,e) |H_far,e(x,t;R(t))| <= (102/pi)/(1+L)^2.
Integrating with dL=dt/tau, the cumulative dimensionless contribution from this distant pressure source on [t,T) is at most (102/pi)/(1+L(t)), tending to zero. This statement concerns the normalized forcing term in the strain equation, not a complete bound on lambda2 or its eigenframe dynamics. In particular it excludes a persistent order-one normalized Hessian contribution from distances >=R(t). The zero-energy case is trivial.

If additionally the terminal enstrophy is Type I bounded, W(t)=sqrt(tau)*Z(t)/nu^(3/2)<=C_W, choose the smaller radius R=K sqrt(nu*tau), K=(1+L)^(2/3). The second far estimate gives tau^2 sup|H_far,e|<=C C_W/(1+L)^2, again integrable in L. The Type I premise is not established by this note. With the energy-only radius above, R/sqrt(nu*tau) tends to infinity, so a critical-scale near source remains entirely admissible. There is no inference that the normalized pressure itself or the near source vanishes.

## 4. Reproducibility and next target

The fourth derivative identity, both transverse swirl identities, the compact curl extension and 4218 rational geometric comparisons on 2109 lattice points were checked locally with SymPy/Python. The workflow replays them. These checks are algebraic, not independent continuum audits or PDE time integration. The bounds for the whole balls and all times are analytic arguments, not finite-grid extrapolation. Native CORE NOT_RUN, independent continuum review PENDING, universal regularity UNKNOWN. Standard gradient/strain dynamics context: E. Miller, arXiv:1710.05569; pressure Hessian context Phys. Rev. Fluids 5, 114604 (2020). No novelty claim. Next obligation: bound or force cancellation of the remaining signed near-pressure Hessian contribution and local vorticity/eigenframe terms on the SAME actual solution, connect to #280 B_eff gate, and handle eigenvalue collisions. No automatic implication from the geometric loss of a single vortex or from the distant-source bound to global regularity.