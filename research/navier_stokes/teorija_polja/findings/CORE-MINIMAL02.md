# CORE-MINIMAL02 — izolacija trostruke visokofrekvencijske interakcije
13.12.2026. P0 #424. R3 OPEN. Analitički izvod za glatko neforsirano nestlačivo rješenje prije mogućeg prvog singularnog vremena, u H1, s potrebnom integrabilnošću. Nije globalni dokaz.

## 1. Egzaktno uklanjanje miješanih članova iz otvorene obveze
Fiksni K>0, v=P_{|xi|<=K}u, w=u-v. Omega_v=curl v, Omega_w=curl w, S_v=S(v), S_w=S(w), omega=Omega_v+Omega_w. E=||u||2^2/2, Z=||omega||2^2/2, Q_H=||grad Omega_w||2^2, Q_L analogno. P_www=integral Omega_w^T S_w Omega_w.
P-P_www=integral [omega^T S_v omega + Omega_v^T S_w omega + Omega_w^T S_w Omega_v].
For unitary Fourier transform, M=max(||S_v||_{Linf,op},||Omega_v||_infty) <= c K^(5/2)||u||2 <= c K^(5/2)sqrt(2E0), c=1/(pi sqrt(10)), by Fourier Cauchy-Schwarz, integral ball |xi|^2=4pi K^5/5. Each mixed term <= 2 M Z in absolute value since ||S_w||2 <= ||grad w||2 <= ||omega||2 and orthogonality. Therefore |P-P_www|<=6 M Z.
Energy identity gives integral_0^t Z<=E0/(2nu), hence integral_0^t |P-P_www|<=3 M E0/nu, uniform up to any smooth prefix. Q=Q_L+Q_H.
Z(t)+nu integral_0^t Q_L = Z(0)+integral_0^t(P_www-nu Q_H)+integral_0^t(P-P_www).
Sufficient and (for bounded Z) equivalent up to a finite additive constant on finite time intervals: bound signed prefixes of P_www-nu Q_H by a priori C(E0,initial norms,nu,K,T). Reverse direction follows from Q_L<=2K^4 E0, and mixed bound. No uniform high-frequency estimate has been proved. A fixed K does not render P_www bounded; w depends on full u, is not autonomous. Use fixed K independent of unknown high norms. The high-high-high term here is total enstrophy stretching of w, not identical to projected high-frequency enstrophy flux N_K.

## 2. Source run 49145308259
Four T3 Galerkin RK4 tests, E0=1, T=.2, independent initial seeds 8121/8122/8123, N32/N48. Max instantaneous balance defects E 1.609823385706477e-15, Z 5.684341886080802e-14, q 1.3739009929736312e-15, divergence 6.523258043322125e-17. These are algebraic residuals, not continuum solution errors. A/A-fine K6 sampled signed prefix 2.455430934294951 / 2.455845135925445, quadrature defect .0005521272749891004 / .00013804038418108178. No spatial refinement of same initial condition. Signed clock native 9.284356552 s: signed_prefix3 IMPLICATION_PROVED conditional on endpoint budgets; positive_excursions_not_implied IMPLICATION_REFUTED with b=1, r=(1,-1,1), z=(0,1,0,1). Not a PDE counterexample. R3 OPEN_ANALYTIC. GAMMA native still running at read time.

## 3. Next attack
Preserve signs in P_www and nu Q_H; use COMPOSITE54 weighted scale windows, NEAR35 critical harmonic extension and GAMMA only if their PDE assumptions can be established. Test the actual mixed-term split and bound on independent full periodic trajectories before attempting a uniform R3 lemma. No empirical coefficient closure, no inference from total finite energy alone. Do not equate signed prefix criterion with a stronger positive-part integral. 
