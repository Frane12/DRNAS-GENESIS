# HELICAL51/52 — završena provjera i deduplicirano prostorno rafiniranje
14.12.2026. Research-only, T³ sampled; global R³ OPEN.

## Završeni HELICAL51
[CI 49275951436](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49275951436), 11/11 jobs success, nine actual integrations; [comparison artifact](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49275951436/artifacts/16744848715). H12 same exact initial field SHA256 ee5fd29564fe857896999a9378f74d69541f2ff735dd76883a73dd4ee259d4fe. Log-derived summary, not independently downloaded/rehashed result files in this review.

| Case | Finest | Integral Kmin/Krad | Integral Kpair/Kh | Max spatial difference | Finest edge J | screen |
|---|---:|---:|---:|---:|---:|---|
| H12 | 64 | .1201891734 | .6690191364 | .0339077586 | .0308857178 | REFINEMENT_REQUIRED |
| wideA | 48 | .2038199481 | .9603999787 | .2714695159 | .4075080537 | REFINEMENT_REQUIRED |
| wideB | 48 | .03556704228 | .3197488882 | .3616092621 | .2758119973 | REFINEMENT_REQUIRED |

H12 37 sampled times to T=50/9, no positive C' samples; Kpair<Krad in 36/37. H12 spatial and coarse-grid temporal gates pass, but 48-grid edge J=.05094698 exceeds .05. wideA/B temporal pass; spatial and edge gates fail. These are ratios of upper functionals on sampled trajectories, not physical reduction in nonlinear force or universal bound. The 14641 checks repeated by workers are the same finite scalar algebra, not independent samples. Full H12 certificate and original holdout status unchanged.

## HELICAL52: minimal new computations
Re-use all nine actual HELICAL51 result artifacts and the original frozen input, verify input SHA256, pin audit51.py and dependencies at 9839eb10c271bbcfb5288380b504d69b1638cca5. No rerun 32³/48³/64³; new profiles H12/96/1, wideA/96/1, wideB/96/1 only. Earlier DISSIPATION40 [96-grid CSV](https://github.com/Frane12/DRNAS-GENESIS/blob/1f98b388d81363e0680b3d82225e2a05ede5d031/research/navier_stokes/teorija_polja/evidence/RAW-H12-DISSIPATION40/dns-96-256.csv) contains scalar physical diagnostics, not helical Fourier state or Kpair. It cannot supply the new 96-grid helical ledger. Earlier 96 H12 uses 256 steps rather than 512. The new 96-grid computation supplies new helical observables; it is not an independent initial condition. Compare to archived H12 64/1 and wide 48/1 with exactly the same times, viscosity, seeds, operators and metrics. Use same 5% spatial and edge thresholds. Time convergence at 96 not established by earlier coarse-grid refinement. If remaining spatial/edge criteria fail, consider only next needed finer profiles; if they pass, consider one 96-grid temporal refinement before asserting full sampled qualification. No automatic 128³ or repeated expensive replay. Preserve negative results. No native CORE or continuum certificate. No duplicate job requested as of the main/Actions review immediately before this commit.
