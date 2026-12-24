# Exact late-time brake in the near-optimal 2.5D family

Companion to CONTINUUM-STATIC-NO-GAP.md. Scope: periodic exact invariant class, NOT general three-dimensional regularity or the localized R³ dynamics.

Let the initial data be the construction in that proof, u=(epsilon v_0,theta_0), viscosity epsilon nu0. In slow time tau=epsilon t the exact full NS dynamics in this invariant class is

v=(2 nu0 N exp(-nu0 N² tau) sin(Ny),0),
theta_tau+v·grad theta=nu0 Delta theta.

The passive scalar retains its x Fourier numbers ±1. With normalized spatial means, E_theta=||theta||²/2, Z_theta=||grad theta||², m_theta=Z_theta/(2E_theta), and H_theta=Z_theta_tau/2, integration by parts gives

P_theta=-∫grad theta·S_v grad theta,
H_theta=P_theta-nu0||Delta theta||²,
|P_theta|≤nu0 N² exp(-nu0 N² tau) Z_theta.

The last estimate is the exact operator norm of the shear strain tensor times Z_theta. Poincare on x-number ±1 gives ||Delta theta||²≥Z_theta. Thus for tau≥tau_c=log(N²)/(nu0 N²), H_theta≤0, and H=epsilon(H_theta+epsilon² H_v)≤0, since H_v=-nu0||Delta v||². This is a genuine dynamic brake, not a normalization effect.

On [0,tau_c], the spectral variance identity for the scalar yields m_theta_tau=P_theta/E_theta-2nu0 V_theta≤2nu0 N² exp(-nu0 N² tau)m_theta. Therefore m_theta≤mu exp(2). E_theta_tau=-2nu0 m_theta E_theta implies Z_theta≥2E_theta≥z_min=2E_theta(0) exp(-2nu0 mu exp(2) tau_c)>0.

With Z=Z_theta+epsilon² Z_v, the full J_plus integral in physical time is bounded:
J_plus(∞) ≤ epsilon ∫_0^tau_c (nu0 N² exp(-nu0 N² tau))²/Z_theta d tau ≤ epsilon nu0 N²/(2 z_min).

This is a uniform (in epsilon) lifetime estimate for this particular exact family, without assuming monotonicity of delta and without reusing dissipation. It proves that the near-zero instantaneous static loss delta_0=O(epsilon²) does not make the action large in this example. The exact brake is depletion of the shear feeding the scalar-gradient dynamics. It is not a bound for unrestricted 3D fields: shear here has no replenishing nonlinear source. In particular localization to R³ was justified for initial static quantities only.

## Numerical replay
check.py evolves the scalar Fourier system of this same invariant class, not a generic 3D DNS. N=16, nu0=1; half-width M=16,32,64 in Y=Ny with tightened BDF tolerances; all quadratic output modes including both exterior modes included in B and delta diagnostics. The grid for J quadrature is shared (2001 samples); numbers are floating point indications, not rigorous interval bounds. The exact analytic inequality handles all times beyond tau_c, independent of the numerical truncation. For epsilon 1e-6 the initial delta is 5.1689188e-7, H>0, first sampled H≤0 at tau≈0.00189532 and J≈4.6620080e-6. Across all refinements J differs relatively by less than 1e-8. J/epsilon approximately approaches 4.662 for this tested epsilon range. No generalized continuum UNSAT or singularity claim.
