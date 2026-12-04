# NS-GRAV-03 — common Lyapunov functional for a linearized self-gravitating viscous mode

Scope: barotropic compressible Newtonian Navier–Stokes–Poisson, linearized at rest around a homogeneous positive density on a periodic domain with mean-subtracted Poisson. One nonzero Fourier mode, with real sine/cosine components (or separately real and imaginary parts). No nonlinear mode coupling, no claim of global regularity of the full PDE, and no modification to the NHC trust boundary.

Let gamma=nu_L |k|^2>0, nu_L=(zeta+4 mu/3)/rho0. Use dimensionless time tau=gamma t, delta=delta_rho/rho0, v=d delta/d tau, and two dimensionless transverse vorticity amplitudes w1,w2 (physical amplitudes divided by gamma). Then q=(c_s^2 |k|^2-4 pi G rho0)/gamma^2 and beta=nu |k|^2/gamma>0, where nu=mu/rho0. The reduced real ODE is

delta'=v, v'=-q delta-v, w1'=-beta w1, w2'=-beta w2.

The normalized gradient squared of the Fourier velocity is v^2+w1^2+w2^2; the physical tidal Frobenius norm is 4 pi G rho0 |delta|. These follow from the linearized continuity and Poisson equations and the Fourier longitudinal/transverse decomposition.

## Exact local reference

Choose a diagonal dissipation design Q=diag(q,1,2 beta,2 beta). Solve the symmetric matrix equation A^T P+P A=-Q for its ten unknown entries by exact algebra (no supplied P). The result is

P=[[q+1/2,1/2,0,0],[1/2,1,0,0],[0,0,1,0],[0,0,0,1]].

With X=(delta,v,w1,w2), V=X^T P X/2, giving

V= (v^2+(q+1/2) delta^2+delta*v+w1^2+w2^2)/2,
V'=-(v^2+q delta^2)/2-beta*(w1^2+w2^2).

P is positive definite for q>0 by its exact leading principal minors q+1/2 and q+1/4 (the latter repeats for the final two minors). Q is strictly positive definite for q>0 and beta>0. Thus exponential decay holds for every fixed admissible mode in the reduced model. For q=1, beta=1/2, Q=I, P<2I, so V(tau)<=V(0) exp(-tau/2). The norm bound is conservative, not a measured time scale.

The choice of Q is a design choice, not an autonomously discovered physical law. The local exact reference solved for P, and verified 55 rational pairs (q=2^i for i=-5..5, beta=1/8,1/4,1/2,3/4,1), plus exact eigenvalue controls at q=0 and q=-2. Some beta values in the mathematical sweep, notably beta=1, are not physically realizable for the assumed nonnegative bulk and shear viscosity in 3D; beta<=3/4 in that setting. The abstract reduced-ODE test intentionally includes that mathematical stress control. At q=0 a density mode persists; at q=-2 an eigenvalue is +1, so no positive definite nonincreasing Lyapunov function can control every trajectory of that unstable ODE.

## Existing unified DRNAS discovery

The portfolio and campaign submit only rational ODE vector fields and degree=2 to the already registered GENESIS discovery engine. No V or candidate coefficients are included. Any discovered functional may differ from the local reference. NHC scope is the input rational ODE. Campaign target is GLOBAL_ASYMPTOTIC and neutral control is POLYNOMIAL_FIRST_INTEGRAL. The neutral invariant in this ODE is delta+v.

```sh
python3 drnas.py --file research/ns_gravity/lyapunov_portfolio.json --seconds 180
python3 drnas.py --file research/ns_gravity/lyapunov_campaign.json --seconds 300
python3 research/ns_gravity/audit_lyapunov.py
```

The full installed runtime and NHC were not executed in the local chat container; its direct GitHub network access is unavailable. Local reference calculations ran in SymPy, not inside the installed DRNAS controller. This branch remains a draft until integrated execution and review. No novelty claim.

## Nonlinear open problem

The full nonlinear equations couple Fourier modes. A sum of linear energies alone has no established decreasing derivative for the nonlinear model. A valid nonlinear estimate must account for the advective commutators, variable-density viscosity, pressure closure, lower density bound, tidal potential, high-order derivatives and boundary conditions. Try small-data estimates under a strict Jeans stability margin first; do not confuse a positive result for this reduced ODE with an all-data global smoothness theorem.
