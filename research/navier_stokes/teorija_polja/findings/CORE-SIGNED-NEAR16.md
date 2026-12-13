# CORE-SIGNED-NEAR16 — adverse preloaded periodic field
13.12.2026. Follow-up to RAW REVISION08, REMOTE-COMMUTATOR14 and conditional native scalar PR #415 (run 49123491199). This is a new local numerical integration, NOT a new native Core run.

Use the sharp reservoir B=F_(K/2), rho=1/16, W=clip((|k|²-K²)/(3K²),0,1), Z=<u,(W-rho V)u>/2, V=1_{|k|>=K/2}. Set Q=1.5, b=P_>=Q u, N(u)=P(u×curl u). Signed near work n=< (W-rho V)u,N(b)>; remote r=< (W-rho V)u,N(u)-N(b)>. With lambda=(31/32)nu K², Z'+lambda Z=n+r+v, v=-nu<grad u,(W-rho V)grad u>+lambda Z. Here near means the entire high-high term, not only comparable local triads; no smooth reservoir commutator is assumed. The identity follows directly by differentiation and Leray projection. Each work has units energy/time, integrated memories energy. Normalize by E0=1, an upper bound on B* for the exact unforced trajectory, hence stronger than normalizing by B* for positive work.

Adversarial phase chosen after exploratory runs; initial field consists of shear, two scalar modes and six small 3D perturbations with fixed seed 17, adjusted high amplitude to Z(0)=0 up to roundoff. Same coefficients across grids. Strict cubic dealiasing, rotational projected full Fourier–Galerkin RHS, RK4, nu=.005, K=4, Q=1.5, tau=12.5. Signed exponential memory integrated by trapezoid from t=0 along sampled positive excursion; no full tau window. Positive at all subsequent sampled times; no continuous sign or quadrature certificate. All energies decrease at sampled times.

| N | dt | T | time of max near | near/E0 | net/E0 | max memory identity defect |
|---|---:|---:|---:|---:|---:|---:|
|24|.01|1|.57|.15535182067147035|.13757685853880045|1.49546e-5|
|32|.01|.65|.65|.3407110810656915|.2884603531949127|1.89328e-5|
|32|.005|.65|.65|.34072402742654373|.28847455322068527|4.73337e-6|
|48|.01|.65|.65|.3296485274950539|.27499911889106465|2.00746e-5|
|64|.01|.65|.65|.3296293369098049|.2749653099231728|2.00898e-5|

At N64, remote memory=-4.9274332111826e-7, viscous correction=-.05466353424331092, Z=.27498539974917374, E(T)=.8482242562147, sampled B*=.9996255382963413. Max nonlinear energy skew defect 4.485e-16, max modal divergence 3.879e-18. First sampled near memory above .09 E0 at t=.2 (N64). 48/64 near difference .00582% relative; dt halving on N32 changes near by .00380%. Not a rigorous continuum error estimate. N24 is underresolved. All runs share a single chosen initial family and are not independent holdout. The cap .09 B* fails numerically even on a short initial window; net memory also exceeds RAW REVISION08 sufficient .116333 threshold at K=4. This does not refute an eventual high-K contraction for each fixed trajectory, any R3 theorem, or the conditional implication of PR #415. A short-window cap cannot be asserted unconditionally; retain negative control and investigate adaptive geometric/spectral localization and eventual uniform tail bounds. No new proof-memory promotion.

Reproduce with [test.py](../evidence/CORE-SIGNED-NEAR16/test.py) and NumPy/SciPy, e.g. OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python test.py --n 64 --dt .01 --T .65 --out n64.json. For N24 use T=1; others T=.65. Code Git blob d1a9cc066cf8965a9b8f953640267ad3f4c9f3eb matches local executed file. Local SHA256 acf1519f7d0f162b124aa8d81ca6493b7010a58b54df983345377a4325e09660. Full row JSONs archived locally, not uploaded; this table is the numerical summary. No R3 computation, interval validation or independent expert review. Universal regularity OPEN.
