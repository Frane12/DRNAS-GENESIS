# RAW-GRAM-EXCHANGE32 — signed determinant exchange and averaged sharp-cut localization

14.12.2026. Targeted continuation of MOMENT-GRAM31, CURL-DEFECT30, TERMINAL-TRIAD28 and FIXED-HIT14. Smooth real solenoidal unforced NS on R³, ν>0, sufficient regularity/decay on smooth prefixes, physical L² and unitary Fourier transform. Separate normalized periodic Fourier–Galerkin checks. No bibliographic novelty claim; general R³ OPEN.

## 1. One exact signed source

C=curl, A=C²=−Δ on solenoidal fields, B(a,b)=−Π[(a·∇)b], N(a)=B(a,a), v=P_{>L}u, F_L=P_{>L}(N(u)−N(v)), m=||v||², D_H=||Cv||², H=<v,Cv>, λ=H/m, z=(C−λ)v, Q=||z||²=D_H−H²/m. All cuts are fixed in time on the interval being considered. At m>0 put Y=mQ and X=D_H Q. From GRAM31,
Y'/2+ν(X+mR)=mP+I_Y, R=||Cz||², P=<Av,N(v)>, I_Y=m<(C−λ)z,F_L>+Q<v,F_L>.
Define G_L=(mA−2HC+D_H)v. Then I_Y=<G_L,F_L> and mP+I_Y=<G_L,N(u)> exactly, since <v,N(v)>=<Cv,N(v)>=0. G_L is a polynomial in moments with no division by m; all balances extend at v=0. The remaining self source is included in <G_L,N(u)>, not added again. No additional viscosity budget.

## 2. Split bounded-frequency inputs including sharp-boundary leakage

For 0<M≤L/2, let l=P_{≤M}u, w=P_{M<r≤L}u. Define F_low=P_{>L}[N(u)−N(u−l)]. Low-low outputs of N(l) vanish for r>L. Hence F_low=F_bulk+F_edge, with F_bulk=P_{>L}[B(l,v)+B(v,l)], F_edge=P_{>L}[B(l,w_-)+B(w_-,l)], w_-=P_{L−M<r≤L}u. Edge output is supported L<r≤L+M; denote w_+=P_{L<r≤L+M}u. Let I_low=<G_L,F_low>. In R³ use A_j=(2π)^(-3/2)∫_{r≤M}r^j|û| dξ, j=0,1,2. Then ||l||∞≤A0, ||∇l||∞,op≤A1, ||Cl||∞≤A1, ||∇Cl||∞,op≤A2; A1≤MA0, A2≤MA1. In periodic diagnostics use the corresponding Fourier sums with normalized means.

For F_bulk, writing ω_l=Cl, integration by parts and the curl of the two cross-advections give exactly
<v,F_bulk>=−∫v·(v·∇)l,
<(C−λ)z,F_bulk>=∫z·[(z·∇)l+(ω_l·∇)v−(v·∇)ω_l+2λ(v·∇)l].
The high output projector disappears in the test since test vectors are supported on >L; transport by l cancels in each norm. The identities use the full unforced solenoidal operator, not a homochiral projection. As |λ|sqrt(m)≤sqrt(D_H), Q≤D_H, sqrt(mQ)≤D_H/L, this yields
|<G_L,F_bulk>|≤(5A1+A2/L)mD_H≤(11/2)MA0 mD_H.
This bound does not require the sign of strain or helicity.

For edge output r≤L+M, the spectral operator norm of the multiplier mA−2HC+D_H is bounded by (sqrt(m)r+sqrt(D_H))²≤(2+M/L)²D_H, since mL²≤D_H. Hence |<G_L,F_edge>|≤(2+M/L)² D_H ||w_+|| (A0 L+A1)||w_-||, by L² bounds on the two advections. Applying 2ab≤a²+b² and M/L≤1/2 gives
|<G_L,F_edge>|≤(75/16) A0 L D_H (||w_-||²+||w_+||²).
No sign/cancellation assumption on crossing flux. For L=2M equality at zero-measure shell boundaries is harmless (strict output >L).

## 3. Averaging the cut and selecting a fixed cutoff on one actual trajectory

Use reference band [B,2B], B≥2M (B here is a frequency, not the force budget). Write D(t)=||∇u||², m_{>c}=||P_{>c}u||². Since L≤2B and each radial frequency belongs to the moving shell (L−M,L+M] for a set of L of length ≤2M, Tonelli gives
(1/B)∫_B^{2B} L (||w_-||²+||w_+||²) dL≤4M m_{>B−M}.
Consequently
(1/B)∫_B^{2B}|I_low(L,t)| dL≤(97/4) M A0 D(t)m_{>B−M}(t).
The low Fourier bound A0≤sqrt(E(s) M³/(3π²)) on smooth [s,T] follows from Cauchy and E'=−νD. This is a physical R³ estimate; periodic tests use actual discrete A0. For a hypothetical finite strong-solution endpoint T*, D integrable on [s,T*) by energy and m_{>B/2}(t)≤2E(s) tends to zero at each t<T*. Hence δ_B=∫_s^{T*}D m_{>B/2}→0 by dominated convergence. For fixed M the cut-averaged absolute cumulative low work tends to zero on any [s,T]⊂[s,T*). A diagonal choice M_B→∞, M_B≤B/2, with M_B^(5/2)δ_B→0 (using fixed dimensional references) also works; no explicit uniform rate is asserted. For each B and specified terminal T≤T*, choose L_B∈[B,2B] whose time integral of |I_low| is at most twice the average (zero average: almost every L works). L_B is fixed for the whole interval; selection may use the complete trajectory, not an online adaptive cut. This is not a bound for every sharp cutoff. The same chosen cut controls every subinterval by nonnegativity of the absolute integral.

## 4. Bridge to conditional first-hit obstruction

Inherit all FIXED-HIT14 / MEMORY26 / TRIAD28 continuation hypotheses: fixed smooth initial s, ν>0, hypothetical finite endpoint T*, first hits H_K(T_K)=h_*>0 independent of K, selected a_K with d_K=T_K−a_K=o(K^(−4/3)), G_K(T_K;a_K)→0. Choose B_K proportional to K^(4/9) with fixed dimensional references, and R_K proportional to K^(7/12) as in TRIAD28. Any L_K∈[B_K,2B_K] preserves L_K³d_K→0 and the triple-high response bound. Apply §3 on [s,T_K] with M_K slowly growing, then choose such L_K. Thus ∫_s^{T_K}|I_low(L_K,t)|→0. The same fixed cutoff is used for v in GRAM31, whose necessary signed source bound is liminf ∫_s^{T_K}(mP+I_Y)≥4ν²h_*/S², S=S1 S1/2 the physical homogeneous Sobolev constants. It follows that
liminf_{K→∞}∫_s^{T_K}<G_{L_K},N(P_{>M_K}u)>dt≥4ν²h_*/S².
All inputs of the surviving source exceed M_K→∞ and test/output frequencies exceed L_K→∞. They need not be comparable. Equivalently a strict upper gap for this remaining actual signed source excludes the hypothetical endpoint under inherited hypotheses. The cutoff selection does not require changing ν or replacing the trajectory. The new result localizes GRAM31's cumulative source, including boundary leakage, not just TRIAD28's recent vector force. It neither controls the remaining high-high source nor proves global regularity. Low modes can still affect the evolution indirectly through u; direct low-input source removal is not a decoupling theorem. No universal sign or quantitative rate of cutoff selection.

## 5. Executed tests

Verified all 20 listed SHA256 entries of the parent MOMENT-GRAM31 ZIP. Actual periodic unforced full retained quadratic NS Galerkin RK4, strict 3|mode_i|<n mask, ν=.02, T=.05. Three families E0=1: prior generic 41628 and two_signed 41631, new multiscale seed41632, with 30% initial energy at r²=1 and 70% at 5≤r²≤16. Eight distinct configurations, 24³/32³ matched dt=.005 for all, 32³ dt=.0025 for generic and multiscale. First pass used N(u)−N(u−l) subtraction; relative cap quotient exceeded 1 on near-zero low forcing at roundoff scale, though absolute tolerance passed. Replaced with exact bilinear rotational expression Π[l×Cu+(u−l)×Cl] and independently checked against subtraction. Reran eight configurations, then one portable import-only replay (17 actual integrations including development passes, eight distinct). No tolerance relaxation. Panels (M,B)=(1,2),(1,3),(1.25,3); on integer lattice M=1 and 1.25 select same low input support, not independent families. For each panel actual sharp-cut work is constant on each of finitely many radial intervals, so the cut-average uses exact interval lengths up to floating arithmetic, not finite uniform sampling of L. 56 intervals over three panels per stage. 2000 exact rational scalar checks of the shell constants and weighted interval integration (regression, not proof by sampling). Final pass: 408 stage evaluations, 22,848 cut groups, 1,224 cut averages, 92 additional independent bulk/edge comparisons at endpoints (degenerate high mass skipped). All inequalities pass in tested discrete norms. Max independent split 5.00371e−17, rotational/subtraction 1.96697e−16, independent edge reconstruction 1.14436e−16, bulk integrated identity 1.11022e−15, G representation 2.80867e−15, total source split 3.99680e−15. Max pointwise cap ratio .002353414, cut-average cap ratio .000508524; bounds very conservative. Max sampled Y ledger residual 3.82085e−9 from same-stage RK4 quadrature. Max Q4 edge fraction .000492802 (all pass .001 diagnostic). No interval or continuum certificate. Actual low work positive in 17027 and negative in 2710 stage/cut samples; remaining values roundoff or below threshold 1e−12. These counts include refinements and repeated supports, not independent observations.

For M=1,B=2, finest available runs:
|family|mean across cuts ∫\|I_low\|dt|mean signed ∫I_low|mean signed ∫<G,N(u−l)>|best sampled interval ∫\|I_low\|dt|
|---|---:|---:|---:|---:|
|generic32 fine|.00120925293088|−.00088415198665|−.01113685820044|3.73975525e−10|
|two_signed32|5.25782011e−7|−5.24806238e−7|.03927176360736|8.54740039e−14|
|multiscale32 fine|.02115154170131|.02060542969601|.05174343755120|.00102293709378|
The minimum interval is chosen retrospectively, often in the low-energy tail; not evidence that the R³ asymptotic threshold is satisfied. In particular multiscale low work is nonzero and positive on average, so it cannot be ignored at finite cut. Matched 24→32 maximum absolute averaged low-integral difference generic 5.14e−13, two_signed 2.03e−14, multiscale 6.865e−8; max signed-source change multiscale 2.506e−5. Matched dt halving on 32³ maximum averaged low-integral change generic 1.404e−12, multiscale 1.857e−7, signed source multiscale 1.554e−9. Absolute-value integrals may have sign-change quadrature errors; no validated time enclosure. No new R³ numerical simulation, native CORE dispatch or proof-ledger admission.

## 6. Reproduction and scope

Initial main 422c71f44a6e282db58205dae08e8d001977277a; preserve concurrent SEGMENT research. Parameter panel and new seed chosen autonomously. Run OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python check32.py (or indices 0..7). Portable checker SHA256 c848db6425c1a0bcfd287686d36a41ec9b3ecd638a72d929e4ab555b699e86bb, Git blob 4bb82235ad4dd7c23daad10ad50db7e568462173. Local summary.json SHA256 388b897b27325c0c6432e0cfaeb9b878c9c9b72cceea493e9f52d1ac35f0ffdc. Complete ZIP DRNAS_RAW_GRAM_EXCHANGE32_reprodukcija.zip SHA256 71bdd988407dfa6be4d4cdd339abd3449fb02c8d804a44098b9d28920107676b contains the checker, selected summary, all eight final-pass JSON histories, logs and immutable parent ZIP. Parent modules can be extracted in parent/ or loaded from the unchanged sibling repository folders. ZIP not uploaded to repository. Next: control the surviving all-growing-frequency signed source, potentially using the Gram projection and scale-ratio geometry, without claiming a positive dissipative sign for all triads. R³ OPEN.
