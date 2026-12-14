# RAW-HOLDOUT34 — targeted support diagnostics and frozen rational follow-up

14.12.2026. Parent HOLDOUT33 run 49225169828, head 1e8b7ca183fc22ffddb2d4145b34a132178521ba; aggregate artifact 16722746421, SHA256 cc3cd93b59662e3b62e77f309d9f6ee109837648543e11774fefb6f70c65a9a1. Downloaded actual ZIP, CRC and all 12 individual file hashes matched summary; exact initial solenoidality and conjugacy, equality with aggregate rows and continuity/strictness of 1050 stored successful-cell trace records independently audited. This is a trace-structure audit, not independent proof of their residual inequalities. HOLDOUT33 2/12 remains unchanged; no new native solver or DNS claim.

## Bottleneck
All ten failures are gradient-bootstrap failures. At M=64 versus M=128 (spatial support also enriched), the median I1=int upper ||grad f|| ratio is .527102328 (47.29% reduction). Median accepted prefix fraction increases .03125 -> .1015625. H02 15/64 -> 61/128, H03 18/64 -> 55/128. Independent floating replay of all twenty failed-reference stages using ordered complex convolution, full Leray projection and cubic Bernstein modal boxes matched the archived I1 to max absolute difference 6.66134e-16 and every archived split-prefix count. Integrated omitted-support gradient residual fraction min .9999979206, max .9999999965; this strongly identifies spatial support, not time stepping, as the primary loss in these particular polynomial references. These ratios are floating diagnostics, not interval bounds or PDE solution errors.

## Exact candidate inequalities
Normalized mean-zero T3, solenoidal reference v with full residual f=v_t-N(v)-nu Delta v, e=u-v. On a smooth prefix put a=||e||2, b=||grad e||2, D=||Delta e||2. Let g >= ||sym grad v||_infty, L>=||grad v||_infty, H>=||Hess v||_infty (operator/Frobenius bounds consistent with old verifier); its Fourier envelopes give L<=2g as a sufficient choice L=2g. All coefficients are uniform on each cell.

Split f at a fixed spectral radius: rL=||f_low||2, rH=||Lambda^-1 f_high||2. Exact L2 energy, duality and Young for any 0<mu<=nu give
    (a²)' <= 2(g-nu+mu)a² + 2rL a + rH²/(2mu).
The old norm comparator provides a whole-cell upper bound A; insert A for a on RHS and propagate a² with the old outward exponential comparison, taking the minimum with norm propagation. No time reset.

For gradient energy, the v.grad e transport contributes <=g b². The other linear term has two alternative upper bounds g b²+H a b and L a D (by integration by parts or direct testing against -Delta e respectively). Their convex combination with t in [0,1] is valid. In each existing nonlinear bootstrap branch let rem>0 and shift=penalty-rem so that self-work consumes part of viscosity, leaving rem D² and penalty b² on RHS. Use residual split low=||grad f_low||2, high=||f_high||2, a<=A, b<=cap<=R and Young on (t L A+high)D with cost mu/2*D², 0<mu<=rem. Then
    (b²)' <= [(4-2t)g+2shift+mu] b²
              +2[(1-t)H A+low]cap+(t L A+high)²/mu.
This includes the original square branch at t=0; compare both norm and square bounds under the same strict whole-cell bootstrap. L2 and H1 are separate energy inequalities; no double-spending viscosity within either. Dimensions on a fixed normalized torus follow physical scaling of Poincare (here minimum nonzero |k|=1). This is sufficient a posteriori analysis, not a closed a priori law or general R3 result.

## Targeted candidate support, not new certificates
Floating pilot on the same frozen H02/H03 initial fields, fixed M=128, enlarged support by ranking full omitted residuals. H02 64 -> 128 modes: I1 .0109980291 -> .00310531405 (71.76% smaller); H03 74 -> 138 -> 202 modes: .00909031427 -> .00380429603 -> .00189392583 (79.17% smaller). Original comparator alone reaches 128/128 on both enlarged references in floating arithmetic. Combined comparator floating peak E1 .00589414 and .00423949; sharp action upper candidates .000533281 and .00148562 (threshold 29/250). These are NOT certified numbers; exact replay required. No claim that all ten fail or pass after refinement. Selection is post-hoc targeted regression of the original holdout, never a new independent holdout. Frozen support and exact input hashes in support.json. Only two new rational jobs; original ten negatives kept. No prior proof-ledger admission.

## Execution and checkpoint
New worker uses original check33.py (blob 21ddf6df1b3f45ef76f5641682c0751c0471f2d2), check31.py (643d265814224a71e0773617322efedf505d8ddd), protocol.json (0ad5e425f8c023f340e89802990c1c58337d681f), fixed initial field hashes and exact initial donors. Replays ONLY the two enriched supports with original full non-cutoff rational residual and continuous reference, then baseline, mixed and combined comparators on identical cells. Retains failure traces. Exact results pending at publication. Main prewrite 2e7b10821626c111119974158a307d264324183a, 10 latest open PRs reviewed, no active/queued runs at check, main protected=false. No schedule change, no native CORE dispatch or expensive repeated DNS. Local floating replay and audit available in reproduction packet; no binary upload or new cumulative PDF until exact candidate outcome is available. General R3 regularity OPEN.

Reproduction: python3 research/navier_stokes/teorija_polja/evidence/RAW-HOLDOUT34/check34.py --case H02 (or H03).

## Exact outcome — 14.12.2026
Run [49227189899](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49227189899) at a3c949a4be0af36219b43723ba0b3177cf7702fc: both jobs completed SUCCESS (151442303930, 151442304218); actual logs report independent ordered convolution and rational residual controls passed. All three comparators in each case certify 128/128 cells and both donor action bounds below 29/250. Same frozen input, window, acceptance threshold; targeted regression, not independent holdout.

| Case | T | reference modes | full residual modes (max) | I1 | combined E1 | combined sharp S upper | combined ramp S upper |
|---|---:|---:|---:|---:|---:|---:|---:|
| H02 | 25/18 | 128 | 1496 | .0031053140482790183 | .005894141426300663 | .0005332805341534359 | .0005328190369126429 |
| H03 | 25/8 | 202 | 3090 | .0018939258314239748 | .004239494740746281 | .0014856211313895448 | .001481144664753046 |

Exact rational values in source artifacts. Original baseline on enlarged supports already passes; combined comparison further lowers E1 from .009583754837800244 and .006361785945592596 respectively. Original independent HOLDOUT33 score remains 2/12; cumulative targeted regression 4/12 (H01–H04), eight unresolved. No admission to a global R3 proof.

Independent artifact audit: downloaded actual ZIPs 16722474549 and 16723367657. ZIP SHA256 and member SHA256 matched the execution logs; CRC checks passed. All six routes, 768 trace records checked in Fraction arithmetic for strict incoming and whole-cell caps, exact continuity of carried error, terminal E1 equality, all action thresholds. This independently checks trace structure and artifact integrity, not a second full Fourier-residual execution. No new DNS or native CORE run in this follow-up. Prior pending statements above preserved as history. Concurrent main 775332efea80b17ca1ee3128427369075adcfd85 preserved (GRAM-TRIAD33). No active or queued runs at prewrite check. No new PDF in this status follow-up.

Artifacts: H02 ZIP ed8059eaec005001edf0a0fc396ec72f691e97b8d2f00e201d9019be3f5b9a46, result JSON 414f2214475c53a5b291d20b2c6a82a7066a5a0c352572f210173da3059a4c6c; H03 ZIP c50fce6849ae82421d89941745c5f0e49398575600cdd4388ab10686fa611de0, result JSON 95b28ab32feb10b3593a8d9a1ab183bf8db599a9c638eaedfacb4ef22f9f5283. Next: targeted H05/H07 support enrichment without altering frozen input or acceptance; H06/H08–H12 retain all negative outcomes. General R3 OPEN.
