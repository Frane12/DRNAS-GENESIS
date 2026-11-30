# NS-GLOBAL-SYSTEM-01 — whole-fluid proof campaign

Domain: unforced incompressible 3D Navier–Stokes, fixed positive viscosity, on the periodic torus or R^3 as explicitly marked. No added force, modified constitutive law, or numerical truncation can discharge the original theorem.

## Gate 1 — reject false instantaneous closure

With kinetic energy E=||u||_2^2/2, enstrophy Z=||curl u||_2^2/2, stretching P=int omega^T S omega, and D0=||grad omega||_2^2, the exact balances for smooth solutions are E'=-2 nu Z and Z'=P-nu D0.

The proposed pointwise inequality Z'<=a(E,nu) Z+b(E,nu) Z^2 with finite coefficients depending only on kinetic energy and viscosity is false. Reuse the source-pinned NS-R3-01 cutoff audit: it constructs a smooth compactly supported solenoidal field with positive P and positive initial Z'. For v_lambda=lambda^(3/2) v(lambda x), E is fixed, Z scales as lambda^2, P as lambda^(9/2), and D0 as lambda^4. Thus Z'/Z^2 tends to +infinity while a/Z+b stays bounded. The same concentration fits inside a fixed periodic cell for large lambda; the field is mean zero as the curl of a compact potential. This refutes an energy-only instantaneous bound, NOT global regularity, and NOT bounds involving additional initial norms, geometry, or time history.

The original proof target is therefore replaced by a signed, time-integrated whole-system closure. Keep the original UNKNOWN and negative controls. The localization arithmetic is exact; its analytic cutoff construction still requires mathematical review.

## Gate 2 — global feedback decomposition

On the 2pi-periodic torus use volume-normalized Fourier coefficients. Split the *strain* into low and high cube frequencies at integer K, without deleting any modes from the PDE: S=S_L+S_H. P=P_L+P_H, where P_i=int omega^T S_i omega. The low strain operator norm is at most C_K sqrt(2E), with C_K^2=sum_{0<|k|_infty<=K}|k|^2=(2K+1)^3 K(K+1). Therefore

Z' <= 2 C_K sqrt(2E0) Z + (P_H-nu D0)_+.

On a smooth interval with Z>0, integration gives

Z(t) <= Z(0) exp( 2 sqrt(2E0) int_0^t C_{K(s)} ds
                   + int_0^t (P_H(s)-nu D0(s))_+/Z(s) ds ).

For Z=0, mean-zero u=0 on the torus and the unforced solution is zero. A finite uniform bound on these integrals up to a putative finite maximal smooth time is sufficient for continuation by H1 control. A fixed K with P_H<=nu D0 throughout is one sufficient special case. K may be adaptive; the integrability is an OPEN obligation, not an assumption to label as proved. On R^3 a separate continuous Fourier split and localization/continuation argument is required.

Pressure is included through the Leray projection of full nonlinear convection, and its direct global kinetic energy work cancels. Pressure-mediated strain dynamics are not yet closed. The independent audit computes the exact initial P in two ways (vorticity-strain triads and full projected Fourier convection), tests phase reversal, viscosity, amplitude, frequency and shear controls, and records the signed high-strain reserve at every cutoff. It never promotes finite initial observations to a time-uniform theorem.

## Gate 3 — integrated CORE / NEMESIS / NHC

Run the pinned IRS-09 adaptive H1 method on the unchanged original, reversed-phase datum, small control, and exact shear. Use the shared drnas.py entry point and registered certificate checking. A candidate may be called globally regular only for its own certified input. Independent audit output is RESEARCH_ONLY, not a new registered NHC certificate. No generic PDE proof is claimed.

Next proof obligation: derive a closed evolution bound for the accumulated signed high-strain deficit (including pressure Hessian and spectral transfer) or find an equivalent coercive functional that survives arbitrary concentration. A finite cutoff scan alone cannot solve this.
