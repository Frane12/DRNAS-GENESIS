# P0 — CAPTURE-DYADIC-RENEWAL71 (2026-12-18)
Status: exact conditional consequence on a smooth unforced finite-energy R3 prefix; sampled T3 archive audit; global regularity OPEN. This is additive to PR #441, not proof-memory admission, new DNS, or native CORE/NEMESIS/NHC execution.

## 1. Dyadic renewal test (strictly weaker sufficient envelope than the uniform quadratic one)
Use RECORD70 conventions: E=||u||_2^2/2, Z=||omega||_2^2/2, P=int omega·S omega, D=nu||grad omega||_2^2. E'=-2nu Z, Z'=P-D. Let tau=int Z dt, finite budget E(t0)/(2nu). At successive first hits t_n of Z_n=r^n Z_0, r>1, put q=r^-2, J=P/(2Z^2), S_n=int_(t_(n-1))^(t_n) (P')_+ dt/(2Z_n^2), C_N=sum_(n=1)^N S_n. Signed endpoint identity gives (J_n)_+<=q(J_(n-1))_++S_n. On the final corridor where Z>=Z_(n-1) prior to t_n, J<=M_n=(J_(n-1))_++r^2 S_n. Since d log Z/dtau=2J-D/Z^2, every such disjoint corridor spends at least log(r)/(2M_n) clock. M_n>0 on a genuine record. Consequently sum 1/M_n <= E(t0)/(nu log r). Summing the geometric recurrence gives sum_(n<=N) M_n <= A+B C_N with A=(J_0)_+/(1-q), B=r^2+1/(1-q).

NEW: for every dyadic index block 2^k<=n<2^(k+1), exact Cauchy gives
    4^k/[A+B C_(2^(k+1)-1)] <= 4^k/sum_block M_n <= sum_block 1/M_n .
Thus an infinite record sequence on ONE trajectory necessarily satisfies
    sum_(k>=0) 4^k/[A+B C_(2^(k+1)-1)] <= E(t0)/(nu log r) < infinity.
An even more local variant replaces A+B C_N in the denominator by (J_(2^k-1))_+/(1-q)+B sum_block S_n. In particular any eventual uniform bound C_N=O(N^2 log N) excludes infinite first hits (harmonic divergence); likewise O(N^2 log N log log N). This is not implied by mere pointwise C_N/N^2->infinity, and the weaker logarithmic envelope must hold eventually, not only on an arbitrary sparse subsequence. Constants depend on fixed initial data, nu and r. No claim that these envelopes follow from NS. J,S,M,C have units time/volume, tau and reciprocals volume/time (on R3 with density 1); B dimensionless. On T3 spatial averages replace volume by 1 consistently. The standard local H1 continuation implication is used only if unbounded enstrophy is excluded on a maximal smooth finite-energy prefix.

Pressure link without double count: on sufficiently decaying smooth fields (or periodic), P'=int J_src, where
J_src=|S omega|^2 - omega^T Hess(p) omega -2nu sum_j (d_j omega)^T S d_j omega -4nu sum_j (d_j omega)^T(d_j S) omega.
This follows by applying (D_t-nu Delta) to omega^T S omega, using Lomega=S omega, LS=-S^2-Omega^2-Hess(p), Omega omega=0, then integrating. Take positive part only AFTER integration for S_n. Neither the pressure term nor positive renewal is an extra kinetic-energy sink. This is the alternative record70 P0 route, not a proof of RAW08 S_K/B_hi nor of material K normalization.

## 2. New actual archive audit
Initial and checked main HEAD 081949dd6be125285278a02eb17361e3816ca9c1. Canonical P0, #300/7791056260, #416/7837830330 and latest comments through 7838922827 inspected. Original five run IDs 49648202110/49648784770/49649696068/49654108754/49660793690: 54/54 jobs successful, 54 artifact metadata, not replayed. CAPTURE07 50275594513 terminal 8 success, 1 cancelled (N64 refine job 155068565842); no active or queued runs in checked repository query. CAPTURE09 through CAPTURE16: checked 10 new run IDs 50276726379/50276879350/50277559227/50277999370/50278778727/50280224687/50283231824/50283809853/50285040502/50286012278; 56/56 jobs success and 56 artifact metadata (8+2+8+11+1+11+1+12+1+1=56). No inference of truth from CI.

Downloaded and independently checked byte SHA256 + ZIP CRC for six artifacts:
- 17219083994: 803b2dabe4c99b4fa5d66fc15cd2ea800ab91f75b75b9d20eba3977642203d3c (CAPTURE13)
- 17221022347: caafc508645c684025bfcd5c84e18402b5d4f8761d20a40e008c1e787176a902 (CAPTURE14 TG64 stress)
- 17220469925: 4470eaf47cad94108f07dfb13a22f5764d39800f0f529140532284c1344f7368 (same, half dt)
- 17220684814: 248691f8e09977fed22f5a6a80595cc72f2a740482195e3e93bd578d9df18d5f (TG96 stress)
- 17221407959: 9230a1e64e88b7babb349870f3d8ee6109dd4eeadc836b76e58aca58cce2c47f (CAPTURE15)
- 17222730466: a106f80cc39fa832ca17cefb69b2b98075c5136664f68e8abdf936f2a4b90105 (CAPTURE16).

Direct audit.csv comparison (TG seed17 nu=.0025 T=4; max absolute differences divided by max abs of finer reference over identical audit times): N64 dt=.005 vs .0025, 41 nodes, pressure 4.56926e-7, Pdot_full 6.32820e-7, no signs disagree. N64 vs N96 dt=.005, 21 nodes, pressure .6702604, Pdot_full .6325726, omitted_Pdot .703863 (2 sign disagreements for omitted), P .133628 (1 sign disagreement). Third doubling (6->12) dose/floor 4.13132449 / 4.13116559 / 2.74717255 respectively; all three records for each configuration fail prescribed combined audit/tail screen. N96 tail_D whole path .4539708. This is a sampled spatial-resolution obstacle despite small dt differences, not a continuum failure or proof.

CLOCK: E0=.5,Z0=1.5, ell0^2=E0/Z0=1/3; interpolated t(E/E0=.9)=2.569623994/2.569624295/2.563877733, theta0=.019272180/.019272182/.019229083. E50/E20/E01 and all Z decay thresholds .9/.5/.2/.01 right-censored at T=4. Final E/E0=.68807068/.68807067/.69608835; final Z/Z0=12.67907364/12.67907324/12.18481628. No new matched Re across geometry, material K, memory or global normalization time. Complete CLOCK inventory still unavailable.

CAPTURE16 byte replay: critical band .70<=rho=D/P<=.80, 42 sampled active nodes, 42 negative full drifts, 36 sign mismatches vs Galerkin drift, only 4 pass relative Pdot defect screen; across 669 active nodes 221 positive, 448 negative, 300 mismatches. Rechecked exact reported Fraction quotient (Ddot-rho Pdot)/P: -13/64 and +407/14896 at rho=3/4, nu=1/16. Source 33851cc8f827c94a853164c44e7a072ea1156071 capture16/drift.py gives exact 2D3C full initial tangents. This is not an independent Fourier rederivation, but opposite signs refute universal attraction/repulsion at the optimal ratio, not the cumulative dose identity. CAPTURE15 snapshot includes only nine histories; do not treat as all 12 CAPTURE14 results. 4200 local exact rational checks on geometric recursion + finite dyadic CS, not PDE simulations.

## 3. Next
Test the true weighted renewal envelope on a fixed trajectory using resolved signed P' integration and full residual reconstruction; spatial tail is the dominant measured blocker. Do not duplicate existing capture runs, infer regularity from finite horizons, assume a monotone ratio, or infer independent dissipation from pressure. Native CORE/NEMESIS/NHC NOT_RUN in this cycle; no new DNS. Independent NHC review pending. Main unchanged. R3 OPEN.
