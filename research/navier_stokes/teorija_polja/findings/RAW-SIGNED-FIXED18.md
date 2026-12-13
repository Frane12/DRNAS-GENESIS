# RAW-SIGNED-FIXED18 — signed curvature and fixed-cut first-passage bridge

14.12.2026. Targeted continuation of RAW-FIXED-LOG15, RAW-PRESSURE-SIGNED17 and RAW-PERMUTATION-BRIDGE16. Smooth unforced solenoidal NS on R³, physical norms and sufficient integrability on smooth prefixes; separately normalized periodic Fourier–Galerkin tests. R³ OPEN. No bibliographic novelty claim.

## 1. Exact signed fixed-multiplier dynamics
Let A=-Δ, N=-Π(u·∇u), W=m_K(Λ), m_K(r)=r³/(r²+K²), K>0 fixed. H=<u,Wu>/2, B=<u,AWu>/2, D_W=<u,A²Wu>/2, C=<Wu,N>, C_A=<AWu,N>. The symbols J_W=<WN,N>+<Wu,DN(u)[N]> and K_W=<WΔu,N>+<Wu,DN(u)[Δu]> are the full weighted quartic and cubic sources of PERMUTATION16 (not global enstrophy J and not the masked middle S4). Then
H'=C−2νB, B'=C_A−2νD_W, C'=J_W+νK_W.
For H>0 set g=C/H, h=B/H, V_W=D_W/H−h²≥0. Exact:
(log H)'=g−2νh;
g'=(J_W+νK_W)/H−g²+2νhg;
h'=C_A/H−hg−2νV_W.
The signs of J_W,K_W and C_A are retained. The system is not closed by H,g,h; additional phase-sensitive terms remain. No moving-cut derivatives are omitted because K is fixed.

## 2. First-hit identity and conditional curvature criterion
Two integrations of C' and the H equation give, exactly,
H(t)−H(s)+2ν∫_s^t B(r)dr=(t−s)C(s)+∫_s^t (t−r)[J_W(r)+νK_W(r)]dr.
Also H''=J_W+νK_W−2νC_A+4ν²D_W; the first identity is preferable because B≥0 is retained as an actual viscous cost, not paid twice. If a fixed solution has the hypothetical finite endpoint T* and the FIXED-HIT14 continuation premises hold for threshold h_* >0 (chosen independently of K), sufficiently large K must first hit H=h_* at t_K<T*. At fixed smooth s, H(s)=O(K^-2), C(s)=O(K^-2), since m_K≤r³/K² and Λ^(3/2)u and Λ^(3/2)N have finite L² norms. Thus the same solution must satisfy
∫_s^t_K (t_K−r)(J_W+νK_W)dr ≥ h_*+2ν∫_s^t_K Bdr−O(K^-2).
Consequently a liminf as K→∞ of sup_{s<t<T*} of the signed double-time impulse strictly below h_* excludes this endpoint under the inherited premises. This is a reformulation/alternative sufficient criterion, not a proved upper bound or an automatic improvement over FIXED-LOG15. No restriction to positive J, no separate absorption budget, no inference from different initial fields. The actual signed impulse of ONE solution remains open.

## 3. Analytic all-cut obstruction with identical modal spectrum
On normalized T³ use SIGNED17's u=(-sin y,sin x,w), w=a(cos2x+cos2y)+b cos x cos y, a=5/2, b=±6. The Euler horizontal field is stationary, vertical Euler evolution w'=Lw, L=sin y ∂x−sin x ∂y, L*=-L. Let T=sin x sin y(cos y−cos x), ||T||²=1/8, Lw=(4a−b)T, AT=5T. For any radial W define F(s)=m_K(sqrt(s)); L(Ww)=(4aF(4)−bF(2))T. Parity gives C=C_A=K_W=0 at t=0 for either sign (viscosity preserves the relevant initial parity); E,H,B,D_W and all instantaneous modal energies coincide. Differentiating weighted cubic work along the exact nonlinear tangent gives
J_W=(4a−b)[(4a−b)F(5)−4aF(4)+bF(2)]/8.
Here F(s)=s^(3/2)/(s+K²) increases on s>0; F'(s)/sqrt(s)=(s+3K²)/(2(s+K²)²) decreases. For x∈[4,5], y∈[2,4], F'(x)≤sqrt(5/2)F'(y); integrate over both intervals to obtain F(5)−F(4)≤sqrt(5/2)/2 [F(4)−F(2)]. Thus for b=+6 the bracket 4[F(5)−F(4)]−6[F(4)−F(2)] is strictly negative. For b=−6 the bracket 10[F(5)−F(4)]+6[F(5)−F(2)] is strictly positive. This proves opposite signs of J_W, hence of g'(0), for EVERY K>0, not just sampled cuts. (log H)''(0)=J_W/H+4ν²V_W; the difference of the two curvatures equals the difference of J_W/H because V_W is identical. Both H'(0) are negative for ν>0. No claim that H grows immediately or that each sign persists indefinitely. This extends the SIGNED17 obstruction to the complete family of fixed-cut concentration weights on T³; identical R³ localized spectra and all-cut R³ signs have not been proved here.

## 4. Executed independent full periodic time test
Python/SciPy FFT, normalized T³, 3|k_i|<n dealiased Fourier Galerkin RK4, full projected rotational quadratic RHS on retained modes, ν=.01, T=.04. Initial pair above and matched genuinely z-dependent perturbation (.1 cos z,.07 cos z,0). Same initial spectrum to floating accuracy in each pair. Four matched configurations (n,dt,perturbation amplitude): (24,.002,0), (24,.002,.1), (32,.002,.1), (24,.001,.1), eight integrations in total. Cuts K=4,8,16,32,128,10^6 (last probes low-r/K asymptote, not modes around K). At K=8, perturbed 32³ pair:
b=+6: H(0)=.5682439781681123, g'(0)=−.2278765119321726, g(T)=−.009061876326942742, log(H(T)/H(0))=−.0028057315638441945, E(0)=8.128725, E(T)=8.111144736504567;
b=−6: same H(0) and E(0), g'(0)=4.089788448485283, g(T)=.16315080625860445, log(H(T)/H(0))=.0006400952699257782, E(T)=8.11113197589828.
At every noninitial sampled time in all eight integrations, all six cuts retain the corresponding sign of g. Maximum absolute initial componentwise Fourier amplitude mismatch 3.083e−16; max analytic J_W discrepancy for unperturbed pair 9.77e−15; central directional difference errors for g',h' at initial states 2.016e−9 and 7.841e−11 respectively. Maximum sampled divergence 2.24e−19. Matched perturbed endpoint max absolute g difference across six cuts: spatial 6.182e−13, time 6.642e−13. Max sampled high-edge fourth-moment fraction 7.315e−13 at 24³, 3.148e−16 at 32³ (edge defined in checker). Short structured test, not blind independent holdout, arbitrary data or R³ DNS; not a validated continuum enclosure. No physical R³ Fourier-ball constants applied to normalized T³. No separate direct time-quadrature test of double-time identity yet; instantaneous derivative identities checked, not continuous first hits.

## 5. Reproduction and scope
Run the included check.py with Python, NumPy and SciPy (OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1). Generates result.json with all six cuts and sampled time rows. Local executed source SHA256 0973778843213a897301ea2784fe988699a3182d46dbd0cb103c547b6b707a5e; local output SHA256 32e878997e2f55848fe20e79a7fc892ef7f36969982598ea98a453876949c9ef. Runtime-dependent print timings are not evidence. Initial main 61f5ea3fbd225ed966b790405612cea78527a815. Autonomous choices of pair, cut panel, perturbation, time and grids. No new native CORE dispatch or proof-ledger promotion. Next target: on same-trajectory archives measure the actual signed weighted impulse and its viscous cost, separate J_W and K_W, with matched refinement; seek a bound uniform in K on a fixed solution. R³ OPEN.
