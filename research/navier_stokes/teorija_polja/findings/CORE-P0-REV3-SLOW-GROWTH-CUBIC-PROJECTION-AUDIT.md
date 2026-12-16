# P0 REV3 — slow net-envelope growth and the actual omitted-mode work

16 Dec 2026. Continuation of e90d1ab24f88b87e3d91deaff3b8d970f71f9f89 (adverse pressure sign), coordinated with actual pre-write HEAD 7f7a63e5e3069d86ee908f0c7da3d9c5ff2e4f42 (new cubic signed ledger, read in full). Same P0, no new independent campaign, no claim of bibliographic novelty. The following reciprocal criterion sharpens the previously sufficient uniform cap, while the independent TG endpoint replay tests the combined tangent and the new cubic source, not a single-term sign. Global R3 OPEN.

## 1. Exact reciprocal summability and a weaker sufficient signed-clock bound

Smooth decaying unforced solenoidal R3 prefix, nu>0, same physical integrals and hypotheses as CORE-P0-REV3-EFFECTIVE-ENVELOPE-RESET.md. First-hit records Yn=2^n Y0, I_n complete intervals, J_n final ascents, DeltaE_n=E(start J_n)-E(end J_n). Let w_n=1/(n+1), H_n=ess sup over dmu_n on J_n of calG_n, C_gamma=(sqrt(1+gamma²)-gamma)^(-5), gamma=1/6, D0=729 pi² beta nu³ log(2)/2. Here beta has units time/L³, as corrected in the current cubic ledger. Previous proved reciprocal estimate, for good indices G={n:e_n<=log(2)/2}, reads

    DeltaE_n H_n² >= D0 w_n/C_gamma².

Under hypothetical finite H1 breakdown the complement of G has finite harmonic weight, since sum w_n e_n<=beta E0/nu+5nu T/s0. Use a fixed positive reference G_* with units L^-1, for example calG_0(0), and g_n=log(H_n/G_*). Since the J_n are disjoint, the physical energy law gives the exact consequence

    sum_{n in G} w_n exp(-2g_n) <= C_gamma² G_*² E0/D0.

Consequently any sufficiently late bound H_n<=C sqrt(log(n+2)), C with units L^-1, excludes finite H1 breakdown. Indeed on good indices it implies a divergent lower sum proportional to sum 1/[(n+1)log(n+2)]; deleting the bad indices with finite harmonic weight does not change divergence. It is even enough that the bound hold on a subset with divergent sum of 1/[(n+1)log(n+2)]. In contrast to the uniform-envelope or uniformly bounded dyadic mean criteria, this permits unbounded slow growth. No universal upper bound of that growth rate has been derived.

For any finite nonempty subset B of good indices, W_B=sum_B w_n, E_B=sum_B DeltaE_n>0, weighted Jensen on exp(-2g) gives the necessary bound

    (sum_B w_n g_n)/W_B >= (1/2) log[D0 W_B/(C_gamma² G_*² E_B)].

All log arguments are dimensionless. In particular for B=G intersect [N,N²], W_B~log N at hypothetical breakdown and E_B tends to zero; hence the harmonic-weighted mean log gain must exceed (1/2)log log N by an amount tending to infinity (up to a fixed dimensionless constant). This is a quantitative lower price on the actual net renewal. It is not a new independent physical energy or a proof that such renewal is impossible.

For clarity, the prior exact signed clock at frozen k_n is R_n=(log calG_n)'=3A'/2A+T'/T-Z'/Z-3Y'/2Y. With C_j>=0 the exact threshold credit at the change k_j->k_(j+1), the previous reset identity gives, for t in I_n and G_*=calG_0(0),

    log(calG_n(t)/G_*) =
       sum_{j<n} int_Ij R_j + int_{t_n}^t R_n
       - log(n+1) - sum_{j<n} C_j.

Thus it suffices to bound the actual right side by C0+(1/2)log log(n+2) on the relevant J_n, rather than insist on its boundedness or a nonpositive pressure contribution. Include all intermediate descents and every actual reset; do not identify a reset with dissipation.

Sharpness of bookkeeping alone: purely scalar sequences H_n²=C² log(n+2)[log log(n+e^e)]^(1+eps), eps>0, DeltaE_n=D0 w_n/(C_gamma² H_n²), satisfy this reciprocal lower-price relation and have summable energy loss. They are NOT NS fields or a constructed singular trajectory. They show that a mere finite energy ledger cannot force the new growth cap; actual dynamics or a stronger independent estimate is still required.

## 2. New actual archive replay — combined log tangent and current cubic ledger

Reused original Taylor–Green endpoint u_288 in archives 16982212996 (96³) and 16995626801 (128³), SHA256 4f4204e68e086dbb80a9661bf94a71a706491235cfa020045ecbc1960774f739 and 79a70a20691c0f8238bfbcfc9732e346b31fac05c891dbb7565ac5ffa53fa1b9 respectively; independently rehashed both and ZIP CRC passed. Also freshly fetched artifact 16996529649 (RECORD-BLOCK49 base96), SHA256 14d2cc688cd9ad3e389f4f9a17c76f06635859fcf70d224444dd20eac062cdd4, CRC OK, 2106 accepted-endpoint rows; observed max Y/Y0=11.5904861121. Thus n=3 for the final 96 ledger. At 128 use the same nominal n=3 for comparison; only endpoint ratio 11.3790628254 was verified here, not the complete prior maximum. Both endpoints are at tau=12, not at a newly reached 16Y0 reset.

All following numerical values are T3 normalized spatial means and simulation time units, nu=.015, beta=.07001400420140048 in this periodic diagnostic convention, Y0=525.2814422133232, frozen k=360.3400965648057. No R3 numerical constants asserted. Two distinct underlying DNS endpoints (one branch on two grids), four same-state quadrature panels: 96 padded to 144 and 192; 128 padded to 192 and 224. No new time evolution. Strict original component masks checked against stored velocity. Quadratic products resolved on padded grids; nonpolynomial F quadrature tested by padding, not certified.

From each actual stored field, reconstructed N=P_Leray(u cross curl u) on full product-resolving Fourier grid; computed viscosity nu Delta u separately, and omitted-output correction -P_out N for actual Galerkin tangent. N includes pressure projection, transport and deformation together (not a pressure-only work measurement). For S_t in each channel compute F_t=(S:S_t)/sqrt(|S|²+k²), T'=2 mean(F F_t), A'=-2 mean(Delta F F_t). Calculate Y',Z' independently in Fourier space, with zero omitted contribution by orthogonality. Compare total log rate with independent spectral derivative pairing. Evaluate A by |grad b|²/[4(b+k²)] with b=|S|² and independently by -mean(F Delta F). Use stable F=b/(sqrt(b+k²)+k).

Largest padding on each state:

| quantity | evolved 96, pad192 | evolved 128, pad224 |
|---|---:|---:|
| Y/Y0 | 11.5904861121 | 11.3790628254 |
| calG | .000165271485868 | .000321310097689 |
| nonlinear log rate R_N | 203.215284987 | 231.643479888 |
| viscous log rate | -39.278694974 | -62.001939830 |
| full NS tangent log rate | 163.936590014 | 169.641540057 |
| omitted-output Galerkin correction | -141.384513039 | -144.956376146 |
| retained Galerkin log rate | 22.552076974 | 24.685163911 |
| same-state next-threshold calG ratio | .010451752185 | .011307888147 |
| current cubic W=T³/D_n | .000744334201 | .001014726283 |
| current cubic I-density | .000043633788 | .000156059543 |
| cubic L full NS tangent | .032401508114 | .042005588684 |
| cubic L projection correction | -.017798041770 | -.021791580381 |
| cubic L retained Galerkin | .014603466344 | .020214008303 |
| same-state next-threshold W ratio | .000811170279 | .000858057713 |

The new cubic ledger is from the orchestrator at 7f7a63e5, not a new derivation claimed here. Evaluated its exact rearranged L=(T²/D_n) T' +2nu I-density, I-density=T² A chi²/D_n, chi=A/B, D_n=(n+1)² Yn². In particular the omitted correction enters only through T', not A'. The measured T' split N/viscous/omitted is 4111.93806/-1523.34537/-1421.96289 (96), 5063.85337/-2334.53571/-1416.06812 (128). Max relative identity defect for calG² Y=8 T² A chi²/[(n+1)² Y²] on these two cubic replays 1.76e-16. The trial next-threshold W ratios obey the exact upper bound (4/5)²/4=.16. They are counterfactual same-state reset tests; neither is an actual fourth record reset or physical energy loss.

Important negative result: the omitted output cancels 86.24%/85.45% of the full log tangent on the 96/128 endpoint. Even in the new A'-free cubic ledger the correction removes 54.93%/51.88% of the full instantaneous L. Thus elimination of the gradient-clock derivative is useful but does not make the projection correction negligible. All measured total rates here positive; no universal sign inferred. The net work after a complete time interval and actual reset remains UNKNOWN.

Four panel max absolute rate-split/spectral pairing defect 4.98e-14 (floating algebra/Parseval check of the same instantaneous tangent, not an independent time derivative). On same field 96 pad144->192 relative differences calG 9.28e-5, full rate 1.48e-4, retained rate .0013803; 128 pad192->224 calG 6.30e-5, full rate .00100995, retained rate .00087869. A direct-vs-Fourier relative difference at largest pads 7.33e-6/8.96e-6. Across *evolved* grids, relative to 128, calG differs 48.56%, full rate 3.36%, retained rate 8.64%, cubic retained L about 27.76%. Same-state padding improves integration, not the evolved solution. No spatial convergence claim for the geometry or signed cubic integral, no dt convergence, no time quadrature from two endpoint fields, no interval cert.

Executed local reproduction check.py SHA256 5d22aeea4a05d02b77e3b0c1ba93a2f6c659e39979923948aa651580bdbf83f2, results.json SHA256 76c236793d47e506c80200c058d1c04120a8a5c3309015250d58e051a0e42085. Script/results local, not claimed remotely uploaded. Reproduction algorithm above; final script takes n,padded_n,nominal_record_index,snapshot_key and the authenticated ZIPs; e.g. python check.py 128 224 3 u_288. Four primary panels executed, then two largest-pad panels replayed with cubic outputs added (same states, not six independent states). Streaming execution unavailable; synchronous calls completed successfully.

## 3. Operational ledger and one next priority

Start actual main e90d1ab; actual pre-write main 7f7a63e5 read, including the new cubic ledger, and preserved. Fresh job and artifact listings: priority runs 49648202110/49648784770/49649696068/49654108754/49660793690 14/10/17/12/1 successes (54 total); RECORD-BLOCK49 49777187164 and RECORD-WINDOW 49777255129 4/4 each; NEMESIS 49815176375 1/1; PR433 replay 49502512752 2/2; RECHARGE-ANGLE08 49495633293 3/3 with existing artifacts 16858375545/16857438615/16856674019. No new job or artifact ID established in these sets. No broad Actions listing, new log replay, new workflow dispatch, independent NHC/native or R3 interval certificate. Reused archived data for a genuinely different endpoint diagnostic, not counted as new DNS. 18 historic RAW08 interior windows remain unverified.

Next single priority: in existing record worker retain T_k, A_k, full and retained T'_k and the omitted-mode signed cubic correction at every accepted step, with true first-hit interpolation and matched dt/grid refinement. Then test the cumulative reset-adjusted L of the already existing cubic criterion. No duplicate solver campaign or assumption that the sampled positive/negative log rates are the cumulative answer. Universal bound, including the weaker slow-growth criterion above, remains OPEN.
