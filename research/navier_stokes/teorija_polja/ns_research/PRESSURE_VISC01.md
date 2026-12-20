# CAPTURE PRESSURE-VISC01 — research only

For a smooth unforced incompressible periodic solution, use the conventions of MATEMATIKA.md. On the active set H>0 let L=P/(2Z²) and W=D/(2Z²), so H=L-W.

## Exact continuum identities

Write the pressure Hessian as Hess(p)=(Delta p)I/3+A_p with trace A_p=0. The pressure Poisson equation gives Delta p=|omega|²/2-|S|². The pressure term in P' thus equals the spatial mean of

    |omega|² |S|²/3 - |omega|⁴/6 - omega^T A_p omega.

The inviscid material stretching and deformation terms combine to |S omega|², since the antisymmetric part of grad(u) annihilates omega. Periodic transport integrates to zero in the continuum. Also

    mean |S omega|² = P²/(2Z) + mean |S omega - P omega/(2Z)|².

After normalization by 2Z³ the first term is L². The aligned part of H_tau including the exact Riccati damping is

    L² - 4 H² = (2W-L)(3L-2W).

On H>0 this quantity is negative when P>2D. It is not necessarily negative on the entire active set. The variance term is nonnegative. The trace-free pressure contribution has no fixed sign. The isolated quartic vorticity term is nonpositive but does not imply the total pressure contribution is nonpositive.

The signed viscous production contribution 2nu mean(Delta omega · S omega) and the stretching contribution to -D' have the same sign and magnitude; the pure viscous part of -D' is nonnegative. Do not interpret each term as a brake.

## Numerical protocol

Reuse the existing Galerkin RHS, pressure Hessian and Laplacian. Keep the pressure projection gap, stretch-deformation projection gap and production/dis­sipation split residuals as separate signed terms. The active-clock audit measures K, J_plus, pressure/viscosity/alignment budgets and active episode crossings; the positive-H interpolation and quadrature are numerical only.

The new stress jobs refine Taylor–Green and random 17 on 48³ and 64³ at matched time steps, retest random 2008 on 64³, and extend the recovery trajectory at 32³ to t=4.8. The integrated orchestrator is also rerun to validate compatibility. A large spectral tail or quadrature warning means REFINE, not a regularity result.

The open target remains an a priori upper bound for the signed cumulative G on the active set, independent of resolution and of the approach to a possible finite singular time. Equivalently, seek a bound on J_plus. No numerical sign observation is promoted to proof memory. Global regularity for arbitrary initial data is OPEN; R³ remains untreated by these periodic DNS tests.
