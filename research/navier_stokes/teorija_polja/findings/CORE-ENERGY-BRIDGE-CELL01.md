# CORE-ENERGY-BRIDGE-CELL01 — 16.12.2026
New executed local periodic 3D Fourier-Galerkin pilot; no universal R³ claim. Continues CORE-SPATIAL-RELAXATION-COMPLETE-LOG-AUDIT and CORE-TRANSFER-PHASE-P0-BRIDGE. Five completed evolutions, three initial geometries/sign configurations, two refinements of the same initial data; not five independent fields.

## Exact fixed-cell ledger
For an Eulerian periodic cubical partition with side h, E_i=∫cell e, rho_i=E_i/h³, F_ij=∫shared face [(e+p)u−ν∇e]·n_i, D_i=ν∫cell |∇u|², F_ji=−F_ij. Let Q_h=Σ E_i²/h³, R_h=Σ_{i<j}(rho_i−rho_j)F_ij. For continuum NS Q_h'=−2R_h−2Σrho_i D_i. For the finite Galerkin evolution add +2Σrho_i ∫cell u·r_G, r_G=−(I−M)Π(u×curl u). Gauge: pressure p=psi−e with mean psi=0; constant pressure shift cancels in each closed-cell sum by solenoidality, but individual face flux may change. These are Eulerian cells, not tracked material vortex cores. Spatial means used in all numerical tables (divide physical sums by box volume).
Exact subcell difference Q−Q_h=Σ∫cell(e−rho_i)²≥0. Cubical Neumann Poincare gives Q−Q_h≤h²/π²∫|∇e|². For nested partitions Q_h increases to Q on fixed smooth state. This inequality does not control ∫|∇e|² uniformly at potential breakdown; derivative of subcell error is not automatically small. R_h can be negative, so no universal downhill flux hypothesis.

## Executed method
T³ side 2π; ν=.03, T=.2, dealiased rotational NS (strict cubic 2/3 mask), RK4. Initial localized velocity is curl of a sum of three periodic Gaussian-like vector potentials, modes |k_i|≤9 on 32³; max speed normalized to 5 on 32³; same Fourier coefficients padded for 48³. Negative initial velocity and TG (rms speed 3) controls. Diagnostic padding 2N; Fourier sinc transverse face and volume averages, exact in real arithmetic for represented cubic flux products; explicit Galerkin correction. Five time snapshots each, h=2π/4,2π/8. No external force. N32 dt=.005 all three, N48 dt=.005 vortex+, N32 dt=.0025 vortex+.
|N|field|dt|E/E0|Q/Q0|Veff/V0|Y/Y0|
|---|---|---|---|---|---|---|
|32|vortex+|.005|.88063256|.62343709|1.24393259|.88734392|
|32|vortex−|.005|.87273092|.63956727|1.19089782|.99076579|
|32|TG|.005|.96287023|.82933215|1.11791046|1.11337384|
|48|vortex+|.005|.88061856|.62381448|1.24314049|.88776477|
|32|vortex+|.0025|.88063256|.62343707|1.24393261|.88734392|

N48 vortex+ m=8 integrated (trapezoid, five snapshots) R_adv=−.00488533975, R_p=.00996172317, R_nu=.00447925974, sum R=.00955564316; weighted D=.02461702819; correction C=−.00000615166. Q_h ratio .70899114, subcell variance ratio .49577456. m=4 R_adv=.00305154478, R_p=−.00068576556, R_nu=.00042972848. R_p changes sign with cell size. N32 vortex− m=4 R integral −.00142573524 (concentrating); weighted D=.01065818563, so Q_h nevertheless drops to .78798785. On m=8 same path R=.00993922955 (deconcentrating), Q_h ratio .68797176. TG m=4 equal mean densities by symmetry, R≈0 while Q_h falls; m=8 R positive at all five snapshots.
All 50 snapshot/partition algebraic checks: max absolute instantaneous Q_h balance defect 7.106e−15; max relative local rate residual 7.242e−15. These are consistency checks of the finite spectral model, not continuum error. Maximum absolute endpoint minus trapezoid-integrated Q_h derivative .03580622 (TG m=8; ~0.66% of observed change); five samples, no certified time integral. N32 vs N48 vortex+ Q ratio difference .0003774; dt/2 change about 2e−8; no rigorous spatial convergence, no domain or viscosity sweep. Fine-cell Galerkin integrated correction decreases .0000410366→.00000615166. Initial data and code/results available in current conversation as drnas_bridge_test.py and drnas_bridge_results.json, not uploaded as binaries here.

## Decision
The exact model works as a diagnostic and sign-resolved energy ledger. Net R_h is not always deconcentrating even with full Q decay; need a signed time/scale bound, including subcell Q−Q_h, not a universal pointwise sign. Next analytical task from actual PDE: control adverse R_h plus inner variance via full pressure/strain and cumulative record blocks, preserve P0. No new GitHub workflow dispatched; no automation/runtime/global proof-map modification. R³ OPEN.
