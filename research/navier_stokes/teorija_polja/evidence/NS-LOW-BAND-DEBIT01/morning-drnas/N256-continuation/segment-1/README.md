# N256 same-trajectory continuation — segment 1 independently verified

Run 51536744375, job 159275728943, artifact 17752824735. ZIP length 227000807 bytes and SHA-256 `30af94d45eb652e8f0cc99addf58816c1c613e7c71291e354d078e356d3bb0cf` independently recomputed; all 17 payload entries listed in SHA256SUMS pass, 18 total archive files. The full scalar CSV rows are preserved here as JSON and checkpoint hashes/tails independently recomputed, with no new evolution.

Source N192 artifact 17714015929 exact t=2.8 checkpoint SHA `c5e15a3e02652813351771ee3e4b97658879764c10cf2cde9d59a45b9ec75bf8`. The refined run uses N256, K84, nu=.00265, half-step factor .5. Original Fourier modes preserved and newly available modes zero at the source time; E/Z/D embedding invariant checks passed. This is a new spatially refined trajectory **from t=2.8**, not a refined trajectory from t=0.

Segment 1 completed its horizon t=2.96, 506 accepted RK4 steps (6603–7108), all passed strict per-step tail gates D<=.05 and Z<=.01. Largest tail_D=.010811826092004158 and tail_Z=.00021573159826056675. Solver elapsed ~5893 s (98.22 minutes), process peak 9748.87 MiB. Final native anchor t=2.96 step7108 SHA `452b20be43d7b9ea9386a3bed48baceb36d167dd0e7292aed0724871add78c6e` and separate native interval checkpoint t=2.9575664516556737 step7100 SHA `28d40bdd3cbf1a38ab5d5f844581f7f4e7f85c2e27cabf17e1bd5337a53efe03` both independently passed native spectral recomputation. Final anchor E=.4611965591990874, Z_old=4.641289802279763, D=2.761254798500714, relative divergence~2.67e-15, exactly zero mask leak. Segment2 job 159328530856 verified source setup and is actually integrating t2.96→3.12; no completed segment2 artifact yet. No duplicate integration or extrapolation.

## Positive H but weakening global net production

| t | Z_old | P | D | H=P-D | R=P/D | G_old | Q_new | Phi_new | J'_old |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|2.80|4.28677568|4.45148219|2.21624797|2.23523422|2.00856685|1.96291725|10.67142333|.01520448|.06342403|
|2.88|4.46498454|4.70471962|2.48736104|2.21735858|1.89145023|1.59690318|9.71897361|.01390292|.05523470|
|2.96|4.64128980|4.95000833|2.76125480|2.18875353|1.79266627|1.32381377|8.84157583|.01270075|.04791568|

Z_old is original half-enstrophy; new Z=2 Z_old, Q_new=2EH/(nu Z²), Phi_new=H_+/(2 Z²), J'_new=J'_old/8. G_old is unchanged original campaign diagnostic. H and Q decline on the sampled anchors despite rising enstrophy and production. P−D remains positive, hence no complete dissipation crossover and no J plateau. Old-J sampled prefix to t=2.8 .1646765929516732, segment increment .00887236406331593, stitched total .17354895701498912 (new convention .02169361962687364). All segment clocks sampled trapezoids, not rigorous time-integral bounds; do not double count N192 t=2.88 overlapping suffix. G²Z original clock stitched from 2513.373578505126 to2515.270507662445.

## Signed sector: complement crosses, raw B does not

q=|u×omega|²/(Z_old |omega|²)>1 (equivalently q_new>.5), h=(u×omega)·(curl omega-(Z_old/E)u)-nu|curl omega-(Z_old/E)u|², d0=2nu Z_old²/E. Original H=H_A+H_B-d0. Same physical ledger, no extra dissipation reserve. On N256:

|t|B volume fraction|P_B|shifted dissipation_B|H_B raw|H_B−d0|
|---|---:|---:|---:|---:|---:|
|2.80|.00689322|.45631173|.20515691|.25115482|+.04169502|
|2.88|.00620071|.45958597|.22517583|.23441014|+.00626274|
|2.96|.00544583|.43911168|.23309364|.20601804|−.04153438|

Signed complement crosses on the sampled bracket (2.88,2.96], with raw H_B still positive. Complement positive-part action rate vanishes at the terminal sample, raw B action remains positive. This is a first **resolved numerical crossing of the baseline-compensated sector**, not proof of permanent closed sector, cumulative bound, or global shutdown. At the identical t2.8 input, prior pad288 H_B−d0=.04393411; new pad338=.04169502 (absolute difference .00223909), illustrating indicator quadrature sensitivity near small signed residuals. Polynomial indicator partition itself is not a certified continuum quadrature.

Smoothed q boundary flux (eps=.04) remains positive +3.63621→+4.02644→+4.37375, and polynomial chi alternate layer +4.45403→+5.19563→+6.75850. Pressure contributions dominate these sampled layer terms; the finite widths/definitions are not interchangeable, no coarea limit or true sharp-interface transfer claim. A decreasing sector volume and even negative complement cannot imply its interface stops being fed. No double-counting between regularizations.

## Pressure/geometric B-stock budget

At t2.8→2.96, pressure P′ contribution becomes more negative −16.38715→−18.69244; this is one signed P′ component, not H′ or a total temporal pressure theorem. Pressure contribution to normalized B-stock remains positive 1.45331→1.30955. Mixed C −.055324→−.053684; vector+longitudinal heat −.854921→−.939658. Physical normalized stock derivative still positive +.543066→+.316208, while normalization yields negative total −.249741→−.365466. D magnitude and direction both grow, 1.338418+ .877830 initially, to1.630598+1.130657 at t2.96. Thus delayed physical weakening is observed, but normalization separate and no full physical B-stock crossover.

## Native overlap and limits

N192 t2.88 and N256 t2.88 are both eligible samples from same physical t2.8 initial state. Relative differences E−8.48e-9, Z+2.03e-6, P+.04167%, D+.09163%, H−.01430%, pressure P′ contribution+.00279% relative magnitude. B pressure +.381%, vector heat magnitude +1.71%, longitudinal heat magnitude +2.54%, full normalized rate change 4.55%. Tail_D 4.6791%→.87521% is partly mechanical wider cutoff; not spatial convergence-from-zero. N192 t2.96 rejected at tail_D 5.38%, excluded from physics comparison. N256 t2.96 now eligible; no inference from rejected fields and no additional tangent or simulated data beyond original artifact. Segment2 remains running. 

All identities/evidence herein concern this one sampled refined trajectory; no proof of global regularity, arbitrary repeated refeeding or universal cumulative bound.
