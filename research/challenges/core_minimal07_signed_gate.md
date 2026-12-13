# MINIMAL07 — signed-memory analytic reduction (2026-12-13)

Scope: exact conditional inequalities for smooth, unforced, incompressible NSE on R^3, and sampled periodic Galerkin evidence. Not a global regularity proof.

## P0 evidence
Run 49148377248: five successful jobs. Low viscosity nu=0.002, seed=-8125, n=48, T=0.3: sampled signed-source window maxima for K=2,4,6,8 were 8.2160013, 5.2769876, 1.0130151, 0. No near-full viscous window at any K. At K=8, tau=3.90625. The compared 48-grid time refinements at nu=0.05 show a roughly fourfold replay-defect reduction. Native affine audit is not a PDE certificate.

## Exact reduction
E=||u||_2^2/2; Z=||curl u||_2^2/2; v=P_{|xi|>=K}u; Z_H=||curl v||_2^2/2; Q_H=||Delta v||_2^2. Let P3=int omega_H dot S_H omega_H, P_mix=P-P3, D_L=nu Q_L.
For any 0<mu<=2 nu K^2,
 Z'+mu Z = S_mu + P_mix + mu Z_L - D_L,
 S_mu=P3-nu Q_H+mu Z_H.
For fixed K, M=||grad u_L||_infty <= (2pi)^(-3/2) sqrt(4pi K^5/5) sqrt(2E0) with unitary Fourier transform.
Expansion of the stretching term gives |P_mix|<=6 M Z: the low-strain contribution is <=2 M Z; each of the two remaining cross terms is <=2 M Z by ||omega_L||_infty<=sqrt(2)M and ||S_H||_2=||omega_H||_2/sqrt(2).
Energy identity gives int_0^t Z<=E0/(2nu).
Let tau=1/mu and suppose every continuous window 0<=b-a<=tau satisfies int_a^b exp(-mu(b-s)) S_mu(s) ds <= J, J>=0, independent of t approaching a putative finite endpoint. Backward partition into tau-length blocks and one remainder gives
 Z(t)<=Z(0)+3 M E0/nu+mu E0/(2nu)+J/(1-exp(-1)).
This is conditional. The uniform window bound is not established by sampled DNS.

## New critical-norm gate
Integration by parts for divergence-free v gives P3=int Delta v dot (v dot grad)v.
Holder and homogeneous Sobolev imply |P3|<= C_S ||v||_3 Q_H, where C_S bounds ||grad v||_6/||Delta v||_2 on R^3.
For the original mu=2nuK^2, when Q_H>0 define rho=1-2K^2 Z_H/Q_H in [0,1]. Then S_mu <= (C_S||v||_3-nu rho)Q_H.
For the relaxed gap mu=nu K^2, the spectral inequality Q_H>=2K^2 Z_H gives
 S_mu <= (C_S||v||_3-nu/2)Q_H.
In particular S_mu<=0 wherever C_S||v||_3<=nu/2. If the exponentially weighted integral of (C_S||v||_3-nu/2)_+ Q_H is uniformly bounded on all continuous windows of length <=1/mu, the above Z bound follows and provides a continuation criterion.
This reduces the unknown to the positive critical-norm excess times high-frequency palinstrophy; it does not prove that excess has finite integral. The critical L^3 tail cannot be assumed uniformly small near a possible singularity. Numerical torus constants and quadrature must not be used as R^3 certificates.

## P1
Workflow core-minimal07.yml repeats the existing periodic solver at low viscosity with T=4 or 7, matched +/-8125 and time refinement. Requires sampled coverage of a full viscous window at at least one K; no claim of sign control or global regularity. Next diagnostic: record ||v||_3, Q_H, rho, positive excess and weighted windows using a justified periodic Sobolev constant separately from the continuum inequality. A spatially refined low-viscosity campaign and independent interval error control remain needed.
