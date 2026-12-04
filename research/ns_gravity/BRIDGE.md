# NS-GRAV-06 — kinetic bridge reconstruction

The same integrated DRNAS research branch compares kinetic shear and gravity, not an ad hoc viscosity correction.

## A. BGK shear
For a linear transverse shear perturbation of a dilute gas at Maxwellian equilibrium, normalize time by collision relaxation time tau, speed by one-dimensional thermal standard deviation v_th and use K=k*tau*v_th. The normalized Maxwellian M(c) has variance 1. The Fourier kinetic equation is g'=-i*K*c*g-(g-U), U=integral M*g. Its isolated shear eigenvalue s in normalized time satisfies

1=integral M(c)/(1+s+i*K*c) dc.

For the real branch a=1+s>0, this equals sqrt(pi/2)/K*erfcx(a/(sqrt(2)*K)). A root exists for 0<K<sqrt(pi/2). Above that threshold this isolated hydrodynamic shear eigenmode is absent, not the underlying kinetic dynamics. The formal small-K coefficients are reconstructed using Gaussian moments: s=-K^2+K^4-4*K^6+27*K^8+...; no convergence claim. NS gives s=-K^2. The leading correction weakens damping. A positive fourth-order term cannot safely be extrapolated to arbitrarily large K.

## B. NEMESIS closure control
Two Hermite moments yield A2=[[0,-K],[K,-1]] with E=|X|^2/2 and E'=-X_2^2. Three moments yield A3=[[0,-K,0],[K,-1,-K],[0,2*K,-1]], W=diag(1,1,1/2), E=X^T W X/2 and E'=-X_2^2-X_3^2/2. The first model predicts the opposite K^4 correction (-1), the second matches BGK (+1). Both dissipate energy. Thus dissipation alone does not select a physically accurate closure. No claim of a nonlinear turbulent vortex solution.

## C. Gravity comparison
Use normalized 4*pi*G*rho0=1 and thermal variance=1 in the collisionless Maxwellian Vlasov–Poisson Jeans calculation about a homogeneous background with mean density subtracted. For 0<k<1, the growing mode satisfies 1=integral M(v)*v^2/(s^2+k^2*v^2) dv, or k^2=1-z*sqrt(pi/2)*erfcx(z/sqrt(2)), z=s/k. The comparison is the inviscid isothermal fluid s=sqrt(1-k^2), matched static threshold, not the viscous NS growth rate. Both have instability on 0<k<1; kinetic velocity dispersion alters the growth rate but does not remove Jeans instability. This does not describe relativistic black holes.

## Actual local audit
The exact SymPy reconstruction and independent SciPy quadrature ran in chat on 2026-11-29. 100 shear and 100 Jeans roots passed the specified order comparisons; max quadrature residuals 2.56e-15 and 2.24e-14 respectively (observed floating residuals, not rigorous error bounds). At K=1, BGK damping 0.697369 vs NS 1. At k=0.9, collisionless growth 0.155829 vs fluid 0.435890. The numerical integration uses a different representation of the dispersion relation than the root finder. No empirical data, no scientific novelty claim.

## Unified controller
Run from repository root:
```sh
python3 drnas.py --file research/ns_gravity/bridge_portfolio.json --seconds 300
python3 research/ns_gravity/audit_bridge.py
```
The portfolio submits only rational finite-dimensional fields for discovery and math, plus a scoped NS control; no desired Lyapunov function is supplied. The full installed runtime was not executed locally because the GitHub clone is unavailable in the chat container. The separate transcendental/kinetic audit is research-only and is not an NHC receipt. Keep the branch in review until integrated tests pass.

References: Kogelbauer & Karlin, spectral theory and spectral closure, DOI 10.1007/s00161-024-01323-2 and 10.1007/s00161-025-01379-8; Chapman–Enskog series, Phys. Rev. E 113, 045105 (2026), DOI 10.1103/8syr-fdzg; kinetic Jeans tutorial DOI 10.1063/5.0204214. For actual gas turbulence and thermal fluctuations see McMullen et al., Phys. Rev. Lett. 128, 114501 (2022), DOI 10.1103/PhysRevLett.128.114501. The latter is not modeled by deterministic linear BGK.

## Next
Derive a physically calibrated stress evolution with memory from kinetic moments, then test against nonlinear advection and spatially varying density. Demand correct hydrodynamic limit, conservation laws, energy/entropy inequality, closure convergence and independent kinetic controls. Do not assert that global kinetic smoothness proves global NS regularity.
