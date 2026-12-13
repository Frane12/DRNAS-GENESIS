# COMPOSITE02 — high-band fraction weighted energy clock
13.12.2026. R3 OPEN; conditional analytical refinement of MINIMAL08. No continuum certificate or novelty claim.

For smooth unforced solenoidal NS prefixes on R3 at fixed K, retain MINIMAL08 definitions: Z=total enstrophy, Z_H=high-band enstrophy, B=sqrt(2) A K^(5/2) E^(3/2)/(3 nu), Y=Z_H+B, gamma=P_HHH/C (0 when C=0), a_nu=C_S^6/(864 nu^3). Under the established MINIMAL06 renewal estimate, B'<=-|J_H|. MINIMAL08 gives Y'<=a_nu gamma_+^4 Z_H^3. Rather than replace Z_H^3 by Z Y^2, retain both fractions exactly:
(1/Y)' >= -a_nu gamma_+^4 Z f_H h_H^2,
f_H=Z_H/Z, h_H=Z_H/Y (zero for zero denominator).
Both fractions belong to [0,1]. Consequently
1/Y(t)>=1/Y(a)-a_nu D_eff(a,t),
D_eff=integral_a^t gamma_+^4 f_H h_H^2 Z ds <= D_gamma <= E(a)/(2nu).
This is a sharper conditional continuation threshold than MINIMAL08: if D_eff<=D_*<1/(a_nu Y(a)) uniformly on smooth prefixes then Z_H and Z are bounded. It is not an independent a priori estimate on the fractions, nor an unconditional proof. At large Z_H, f_H and h_H may both approach one, so this refinement alone does not close the singularity scenario.

A second exact comparison separates self-production and cross-band renewal. Put F=[P_HHH-nu Q_H]_+, b=2 nu K^2 [1-P_HHH/(nu Q_H)]_+ for Q_H>0 (take b=0 when Q_H=0). Since Q_H>=2K^2 Z_H, Z_H'+b Z_H<=F+J_H. Duhamel gives Z_H(t)<=exp(-int_a^t b) Z_H(a)+int_a^t exp(-int_s^t b)(F(s)+[J_H(s)]_+) ds. The renewal integral is bounded by B(a)-B(t); F is the remaining obligation. If F=0 for all continuous times then Z_H(t)<=Z_H(a)+B(a), regardless of temporary cross-band growth. Sampled zero F is not sufficient for continuum or interval certification.

Numerical priority: same initial Fourier modes on 48/64/80 grids and temporal refinement; compare Z peaks on common T=2 (not maxima from unequal windows), energy and spectral diagnostics, and raw J_H=N-P_HHH. On the periodic mean-zero domain with normalized spatial average and integer wave numbers, use the existing mixed estimate |P_mixed|<=6 M Z, M<=sqrt(2E)*sqrt(sum_low |k|^2); Cauchy-Schwarz, Parseval and Poincare give |N_L|<=||Delta v||_infty*2sqrt(E Z)<=2 sqrt(2E) sqrt(sum_low |k|^4) Z. Thus a safe (loose) periodic renewal coefficient is A_K=6 sqrt(sum_low |k|^2)+2 sqrt(sum_low |k|^4), and B_per=sqrt(2) A_K E^(3/2)/(3nu). Do not use R3 constants in periodic simulations. Compute the weighted clock with B_per as a diagnostic; no threshold certification without appropriate periodic Sobolev constants, resolved trajectories and verified quadrature. Measure raw positive HHH, raw |J_H| and reserve separately. No proof from finite-dimensional balances.
