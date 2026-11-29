# NS-GRAV-02 — tidal tensor, velocity gradient, vorticity

Extends NS-GRAV-01 in the same research branch and uses the existing CORE portfolio, GENESIS discovery, and typed symbolic routes. No separate solver, new certificate type, or proof-memory bypass.

## Smooth compressible barotropic model

For positive density rho and p=p(rho), set dh/d rho = p'(rho)/rho, A_ij = partial_j u_i, T = Hess(Phi), S=(A+A^T)/2 and theta=tr(A). Define f_nu=(div tau)/rho, the viscous acceleration. The material derivative identities are

- D_t rho = -rho theta.
- D_t A = -A^2 - Hess(h) - T + grad(f_nu).
- D_t omega = A omega - theta omega + curl(f_nu).
- D_t (omega/rho) = A (omega/rho) + curl(f_nu)/rho.

In the smooth inviscid case the last relation gives a trajectory-wise estimate
|omega(t)| <= rho(t)/rho(0) * |omega(0)| * exp(integral_0^t lambda_max(S(s)) ds).
In the viscous case an additional source term must be controlled; no automatic sign is assigned for variable-density viscosity. These are conditional estimates, not a closed global continuation bound.

## Exact Fourier bridge

On the periodic torus set Delta Phi = 4 pi G (rho-rho_bar) and take the zero-mean potential. For each nonzero k, T_hat = (4 pi G) k k^T / |k|^2 * delta_rho_hat. With Frobenius matrix norm and a consistent Fourier normalization, Parseval gives

||T||_L2 = 4 pi G ||rho-rho_bar||_L2,

||T - tr(T) I/3||_L2 = sqrt(2/3) * 4 pi G ||rho-rho_bar||_L2.

The typed symbolic experiment tests denominator-cleared polynomial identities for M=k k^T, K=|k|^2: tr M=K, ||M||_F^2=K^2, ||3M-K I||_F^2=6K^2. The independent rational audit tests 100 deterministic nonzero modes. No L-infinity estimate follows from this L2 identity alone.

The harmonic local perturbation Phi_h=(x^2-y^2)/2 leaves Delta Phi unchanged while its Hessian is diag(1,-1,0). This refutes a local inference of the complete Hessian from its trace alone; it is not an allowed nonconstant periodic harmonic potential.

## Blind exact polynomial invariant search

Use dimensionless time and variables (a,H,R), where dimensional R=4 pi G rho/3 and H is the rate of relative radius change. In the homogeneous spherical Newtonian dust model:

a'=a H, H'=-H^2-R, R'=-3 H R.

The input contains the polynomial vector field only and degree bound 4. The existing GENESIS discovery engine searches the polynomial Lie kernel and submits its candidates to NHC. The independent local SymPy reference calculated the 42 by 34 Lie matrix, exact rank 32 and a two-dimensional kernel in the nonconstant monomial space. A basis is a^3 R and a^2(H^2-2R). Both are known mass and energy invariants. No claim of scientific novelty.

## NEMESIS-style counterexample

For 0 <= t < 1 in dimensionless units, the exact solution is
a=(1-t)^(2/3), H=-2/[3(1-t)], R=2/[9(1-t)^2].
It satisfies all three ODEs; a^3 R=2/9 and a^2(H^2-2R)=0. A homologous sphere has u=H x, A=H I, T=R I in its uniform interior, and omega=0, yet the interior density and velocity gradient diverge at t=1.

This invalidates a claim that bounded vorticity alone prevents collapse in all self-gravitating compressible models. It does NOT refute an incompressible Navier–Stokes theorem. This pressureless spherical dust model has a free surface, no pressure or viscosity, and is not a globally smooth positive-density solution of the full compressible Navier–Stokes–Poisson problem.

## Reproduce

```sh
python3 drnas.py --file research/ns_gravity/joint_portfolio.json --seconds 180
python3 research/ns_gravity/audit_joint.py
```

The local audit is a regression reference, not an NHC certificate. The expected two independent polynomial invariants are not included in the discovery task. Accept actual claims only from the registered NHC checker, with the reduced ODE scope. The full installed runtime has not been exercised in the chat environment.

## Next open step

Try to close simultaneous bounds on rho, velocity gradient, enthalpy Hessian, vorticity and tidal Hessian in a specified viscous positive-density barotropic periodic model. A density L2 bound or a vorticity-only criterion is insufficient by itself. Preserve all unknown cases. Do not transfer the existing unforced incompressible NS proof scope to this model.
