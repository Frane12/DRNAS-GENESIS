# GRAND04 — joint bounded geometry/spectral storage
Research-only continuation of GRAND03 (PR #160) and the bounded-storage concept of ORCH26 (PR #158). No time integration, formal PDE proof, or transfer of periodic estimates to R3.

Normalize nu=1 and write E=||u||_2^2/2, Z=||omega||_2^2/2, D=||grad omega||_2^2, P=int omega.S.omega. E'=-2Z, Z'=P-D. D'=N-2||Delta omega||_2^2, with N obtained from the full differentiated vorticity equation and independently checked by integration by parts. All jet integrals use exact compact polynomial fields (ORCH15/GRAND02); smooth-extension review remains necessary.

Spectral storage: f=2Z^2/(E D) on intervals with E,Z,D>0. Parseval/Cauchy-Schwarz gives 0<f<=1. This is a scale-invariant spectral shape ratio, NOT the ORCH26 periodic sharp high-frequency fraction.

Geometric storage: choose two fixed physical points x,y for each initial datum from the GRAND03 rational scan. Do not reselect the points in time. Let a=omega(x), b=omega(y),
theta=|a cross b|^2/[(1+|a|^2)(1+|b|^2)], C=theta^2/|x-y|^2, U=D/(2Z). For each of the eight reconstructed finite GRAND03 survivors (p,B), set h=C/(C+B U^p). Both theta and h lie in [0,1] and are regular even if either point vorticity vanishes (U>0). The eight choices merely parameterize storage; no upper bound for the actual continuum coherence K is assumed. The point derivatives use the unforced vorticity PDE including full transport, stretching, diffusion; no velocity pressure approximation.

Candidate Phi=alpha*f+beta*h. If an endpoint-independent kappa>=0 can be established along every smooth prefix for the given datum,
  Z'/(1+Z) - Phi' <= kappa Z,
then integrating the energy identity yields
  log((1+Z(T))/(1+Z(0))) <= kappa E(0)/2 + |alpha|+|beta|.
For smooth nonzero data this would provide the conditional uniform H1 continuation bound on R3. The unresolved obligation is the trajectory inequality, not the algebraic integration. Arbitrary constants depending on a finite sample cannot close it.

Protocol: reconstruct all 40 GRAND03 pair cases and its full finite survivor catalog from source, then test both velocity signs at each descriptor. A fourth shape is held out completely. 92 pair cases (32 training, 36 holdout, 24 stress); some pair gates share the same initial field. Five signed coefficients for each bounded correction, eight inherited parameter choices = 200 candidate rows (including duplicates in baseline/ablation groups). Four ablations on exactly the same data. The training minimizer and frozen holdout/stress violations are audited by native CORE; strict-better UNSAT only concerns finite catalogs. Report true joint survival below the uncorrected training cap separately from training selection. No automatic theorem promotion and no CDCL fallback.
