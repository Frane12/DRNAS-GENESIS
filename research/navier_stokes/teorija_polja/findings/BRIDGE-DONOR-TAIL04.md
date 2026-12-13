# BRIDGE-DONOR-TAIL04 — conditional spectral moments and exact crossing reserve
13.12.2026. Targeted continuation of DONOR-JENSEN03, MOVING-DONOR02/RENEWAL03, QUANTILE-SHAPE01 and CORE-AUDIT-BRIDGE11. R³ OPEN. On smooth unforced solenoidal prefixes with sufficient integrability; physical Fourier norms on R³, normalized spatial mean separately on T³. No bibliographic novelty claim.

## 1. Conditional Jensen, avoiding dilution by inactive modes
Use M_d(k)=2ν∫r³ c(k/r)dε, with dε the radial pushforward of |û|²dξ/2, c as DONOR-JENSEN03. c is convex, nonincreasing, strictly positive on 0≤x<5/8 and identically zero for x≥5/8. Let B_>=∫_{r>8k/5}r³dε, Z_>=∫_{r>8k/5}r²dε. For B_>>0,
M_d/(2ν)≥ B_> c(kZ_>/B_>)>0.
Proof: apply Jensen on the active set using probability r³dε/B_>. Its mean x is strictly below 5/8. The omitted integrand is exactly zero; conditional Jensen also dominates unconditional Jensen by convexity. If B_>=0 use zero, not division. Positivity is conditional on actual nonempty tail; it does not assert universal positive dissipation at every k. Single-shell equality is possible on T³; thin annuli approximate it on R³. A simple rational lower bound from the supporting line at the left of the cutoff is
M_d/(2ν)≥ (100467/409600)[(5/8)B_>−k Z_>].
Here −c'(5/8−)=100467/409600. No new viscous channel.

## 2. Exact two-band moment reduction
Define F={r≥2k}, T={8k/5<r<2k}, and M_j(U)=∫_U r^j dε. c0=2804057/5898240; p1(x)=−1/(3x)−19x/24+361x³/2304, p1(5/8)=−5838503/5898240.
On F, c(k/r)=c0−15k/(16r)+95k³/(256r³). On T, c(k/r)=p1(5/8)+r/(3k)+19k/(24r)−361k³/(2304r³). Hence the exact identity
M_d/(2ν)=c0 M3(F)−(15/16)k M2(F)+(95/256)k³ M0(F)
 +p1(5/8) M3(T)+M4(T)/(3k)+(19/24)k M2(T)−(361/2304)k³ M0(T).
At r=2k either branch gives the same value; at r=8k/5 integrand zero. This finite set of actual band moments replaces the continuum K integration exactly. Terms individually may cancel; do not treat them as independent positive budgets. Units of each term M3: physical L²/T², multiplied by ν gives critical energy/time.

An alternative lower bound without the fourth moment of the transition band is the exact F contribution plus M3(T)c(k M2(T)/M3(T)), with zero contribution for an empty band. It is at least the split Jensen sum, which is at least conditional Jensen and the global unweighted Jensen bound. Use max with JENSEN03's weighted bound if useful, never sum overlapping budgets. Insert the lower bound for M_d into the MOVING-DONOR02 signed budget with actual H on the running maximum; RENEWAL03's M_D additionally includes donor viscosity, so replace only the crossing portion, not the whole M_D. This does not bound the signed M_I or J_a+J_c a priori. Controlling the actual band moments is a separate open PDE obligation; in a numerical approximation a finite mode sum is not the true continuum tail.

## 3. Executed independent regression
1000 exact Fraction mixtures, 12 rational radii and weights each, seed41604: all exact moment identities and inequalities pass. Reused the eight UNIFIED01 ZIPs, CRC PASS, archived B verified from actual final_field.npz and rFFT weights. SHA256 per archive retained in local result.json. At k=2,4,6,8,12 and terminal adaptive K: 48/48 improved over the max of previous global and weighted Jensen03 bounds (threshold 1e-12); maximum absolute direct-sum vs exact moment identity defect 1.3642420526593924e-12. Eight adaptive cuts: previous bound zero 8/8, new conditional positive 8/8. Minimum conditional ratio to direct crossing integral .83763176782952; minimum hybrid (exact F + transition Jensen) ratio .9381094532631183.
All values below are M_d/(2ν), terminal adaptive cuts only; floating arithmetic:
|case|direct|conditional|hybrid|
|---|---:|---:|---:|
|holdout64|.455213399940|.383305643783|.443423087909|
|reverse48|.177950786600|.149706269758|.166937315125|
|reverse64|.444586974877|.374632284912|.432498979690|
|reverse64fine|.444587100733|.374632393692|.432499104560|
|reverse96|.528745240007|.442893810118|.516715045143|
|shear48|.000005780498|.000005766107|.000005766107|
|shear64|.001964566928|.001956227340|.001956411481|
|shear64low|.001651549322|.001638302115|.001638715827|
No new NS integrations. The random UNIFIED01 cases fail empirical tail screen; this is a check of the spectral functional on archived Galerkin fields, not a continuum certificate, independent validation trajectory or bound on positive renewal.

## 4. Reproduction and checkpoint
Local audit.py SHA256 f0f52e9d9be91cb2f35ea52f9d346c4d8fc4d0b40df6d6105049f18e6ab243a1, result.json SHA256 d8a897c10d0562f0a107e797c4e1a25105e673f7b6571e06f31eda59c98c750b. Python NumPy/SciPy; read eight original UNIFIED01 archives from run 49165229304 (artifact IDs in QUANTILE-SHAPE01), use FFT frequency radii and Hermitian rFFT weights, sum M_j on F,T, compare to direct c integral; use Fraction for rational fixtures. Source PDF uploaded DRNAS_AUDIT_BRIDGE11_2026-12-13.pdf seven pages, SHA256 72c2168b4d8953a4d03bffacdaec5627b09c046f054954a3eeaa392cd5953366; pages 5–7 identify signed integral and unresolved tails. Reviewed latest MOVING-RENEWAL03, including L≤1 correction to MOVING-DONOR02; that correction does not change c or this proof. HEAD before write 08aa6b858b772867efdc5e1f722b4872af0fa5b2. LOCAL-DONOR02 5/6 SUCCESS, 256³ active at check; no duplicated DNS, no scheduler change or native dispatch. Branch-protection read 403; ordinary non-force create, preserve existing content. No promotion of PDE prefixes or R³ proof ledger. Next: use band moments and signed M_I−M_d in same field trajectories, explicitly pay remaining nonlinear renewal; archive full tail evidence and avoid assuming future regularity.