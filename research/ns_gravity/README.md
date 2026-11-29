# NS-GRAV-01 — Navier–Stokes + Newtonian gravitation

A structured research campaign executed by the existing DRNAS CORE controller through `drnas.py --file`. This is not a parallel solver, and no runtime, installation manifest, or NHC trust boundary is modified. The inputs use the existing symbolic, Navier–Stokes, autonomous, and research_campaign routes.

## Model and scope

For a compressible Newtonian fluid with constant shear/bulk viscosities, use continuity, momentum and Poisson equations:
- rho_t + div(rho u) = 0.
- rho (u_t + (u · grad)u) = -grad p + div(tau) - rho grad Phi.
- Delta Phi = 4 pi G rho (isolated model), or 4 pi G (rho-rho0) on the periodic mean-zero perturbation model.
- Close with a barotropic law p=p(rho) in the linear experiment.
- curl(-grad Phi)=0. Gravity does not directly force vorticity. Compression, stretching, pressure-density misalignment and viscous terms may matter indirectly. For constant density and suitable boundary conditions a prescribed conservative body acceleration can be absorbed into pressure; the solenoidal projected equation is unchanged.

The existing Navier–Stokes certificate route is deliberately used **only** for a separate unforced incompressible periodic control. No proof claim for a self-gravitating PDE is transferred from it.

## A. Local affine exact-symbolic test

Let u=(s*x-w*y,w*x+s*y,-2*s*z), Phi=b*(x*x+y*y+z*z)/2, and h=p/rho=-((s*s-w*w+b)*(x*x+y*y)+(4*s*s+b)*z*z)/2, with constant s,b and potentially time-dependent w. Use a constant kinematic viscosity nu. Let R=(u·grad)u+grad h+grad Phi-nu Delta u. The symbolic expressions, in order, must give:
1. div u = 0 (inverse time).
2. curl u = (0,0,2w) (inverse time).
3. Delta u = zero vector.
4. g = -b*(x,y,z).
5. curl g = zero vector.
6. Delta Phi = 3b; matching Poisson locally requires 3b=4 pi G rho.
7. Hessian Phi = b I.
8. advective acceleration.
9. Stationary R = (-2sw*y,2sw*x,0), a counterexample to assuming simultaneous nonzero s,w in a stationary solution with this h.
10. R+u_t = zero vector for w'=-2sw.
11. curl R = (0,0,4sw).

This is a local polynomial model. The quadratic potential and affine velocity do not provide a global finite-energy solution on R^3, nor periodic data. No gravitational collapse or Einstein-equation claim follows. The symbolic route remains RESEARCH_ONLY.

## B. Linearized self-gravity

Use nonzero Fourier wavenumber k in a periodic, mean-subtracted, homogeneous background rho0>0. Linearize the continuity equation and longitudinal momentum equation with c_s^2=dp/drho at rho0, and Poisson. For the fractional density amplitude delta,

delta'' + nu_L |k|^2 delta' + (c_s^2 |k|^2 - 4 pi G rho0) delta = 0,

where nu_L=(zeta+4 mu/3)/rho0 is longitudinal kinematic viscosity. After choosing a positive reference time and scaling gamma to 1, the autonomous ODE is delta'=v, v'=-q delta-v. The parameter q changes sign at the Jeans threshold. The quadratic energy E=(v^2+q delta^2)/2 satisfies E'=-v^2; it is positive definite only for q>0. This establishes asymptotic stability for positive q by LaSalle in the reduced ODE; it does not settle nonlinear PDE dynamics. At q<0 one eigenvalue is positive, and at q=0 there is a neutral mode.

The portfolio uses q=1,-2,0. For q=1, P=[[3/2,1/2],[1/2,1]] is positive definite and A^T P+P A=-I. For q=-2 the eigenvalues are 1 and -2, and q=0 has eigenvalues 0 and -1. The campaign sweeps a=-q in [-2,2], seeking the greatest sampled a for which the controller supplies GLOBAL_ASYMPTOTIC_STABILITY. Stable q=3 (outside the sweep) and unstable q=-2 are separate controls. Exact positive/negative controls are expectations, not claimed controller results before execution. No finite sweep proves the threshold for all q.

## Run from repository root

```sh
python3 drnas.py --file research/ns_gravity/portfolio.json --seconds 150
python3 drnas.py --file research/ns_gravity/jeans_campaign.json --seconds 300
python3 research/ns_gravity/audit_symbolic.py
```

The audit checks the supplied typed AST with the existing symbolic parser and exact algebra, independent of the research result, without writing proof memory. It is a regression check, not a registered NHC certificate. Only claims actually returned by the controller with its existing independent NHC proof scope may be treated as certified. Unknown, unsupported or timed-out tasks remain open. No claim of new physics or global regularity is made.

## Next research question

Test whether a candidate bound on the joint velocity-gradient and tidal-Hessian evolution controls vorticity growth in a compressible, self-gravitating model. Require a closed equation of state, boundary conditions, finite-energy initial data, non-vacuum assumptions (if needed), and a precise norm and continuation criterion. Search for counterexamples before extending the proof registry.
