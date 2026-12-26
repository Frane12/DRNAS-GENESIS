# Forced TG: coupled signed full-state audit (25 Dec 2026)

Scope: normalized torus, prescribed constant f=0.18 u0, nu=0.04, no alteration of equations. Same verified N48 t=1 anchor, N64 dt=.004/.002 and N96 dt=.004. All three reached t=6. This is NOT a continuum-in-time proof or a result for all initial data on R3. No new simulation was run. Native source archives verified by pinned SHA; 18 actual snapshots at t=1,2,3,4,5,6 and 251 diagnostic samples per lane. Audit run https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51700745683. Code commit 995e4a351f33d1a0937d61cf6489367cdc4e0f38.

## Exact identities

E'=W-nu Z, Z'/2=H=P-D+F_Z, W=<u,f>, F_Z=<a,f>, a=-Delta u, b=Leray(u cross omega), D=nu||a||^2. The force obeys -Delta f=3f, so F_Z=3W and W'=<b,f>-3nu W+||f||^2, F_Z'=3W'. Force input is entirely below |k|^2<=3. With T=<u_high,b>, E_high'=T-nu Z_high; E_low'=-T-nu Z_low+W. No transfer counted as dissipation.

P' = ||S omega||^2 - int omega.K.omega + 2nu int Delta omega.S omega + nu int omega.Delta S.omega + 2 int curl(f).S omega + int omega.S_f.omega.
D' = 2nu<a,-Delta b> - 2nu^2||grad a||^2 + 2nu<a,-Delta f>.
H'=P'-D'+F_Z'. All terms signed. P' also reconstructed independently by differentiating <a,b>. K reconstructed from -Delta p=tr((grad u)^2). Full quadratic output retained; pad >4K. Full tangent at finite trigonometric polynomial versus native Galerkin tangent distinguished. No local or moving subset cancellation assumed.

## Observed order (sample spacing 0.02)

All three lanes agree on bracket or sampled maximum:
- H' goes from + to - in [1.34,1.36], H maximum sample at 1.34.
- E' crosses down in [2.28,2.30], max E sample 2.28.
- Signed flux to higher scales T maximum sample 2.88.
- H crosses down [3.76,3.78], max Z sample 3.78.
- P maximum sample 3.82.
- E_high' crosses down [4.22,4.24], max E_high sample 4.22.
- D maximum sample 4.62.
- H' crosses back up [5.66,5.68], but H is still negative through all accepted diagnostic samples to 6.

Thus these events are not simultaneous. In particular P and the signed nonlinear forward energy flux can stay positive after global enstrophy starts falling. The pressure contraction in P' is **positive**, not the brake, at every one of the six reconstructed N96 times.

N96 signed values:
| t | stretch2 | pressure | visc omega | force omega + strain | P' | D' | F_Z' | H' |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.0738137 | 0.0510045 | -0.0573676 | 0.0271587 | 0.0946092 | 0.0730001 | 0.0000421 | 0.0216512 |
| 2 | 0.1320069 | 0.0514564 | -0.1573735 | 0.0484564 | 0.0745462 | 0.1094077 | -0.0041368 | -0.0389983 |
| 3 | 0.1654485 | 0.0456492 | -0.2435206 | 0.0577609 | 0.0253379 | 0.0708549 | -0.0049112 | -0.0504282 |
| 4 | 0.1755853 | 0.0417561 | -0.2792782 | 0.0583303 | -0.0036066 | 0.0208950 | -0.0040810 | -0.0285825 |
| 5 | 0.1690490 | 0.0410290 | -0.2801162 | 0.0556109 | -0.0144273 | -0.0089059 | -0.0028894 | -0.0084108 |
| 6 | 0.1546437 | 0.0403307 | -0.2631532 | 0.0523687 | -0.0158101 | -0.0202713 | -0.0018639 | 0.0025973 |
Viscous strain Laplacian evaluated, not discarded: |value| <= 1.4e-17 on the 18 fields.
Between t1 and t4 stretch2 grows by factor 2.379, visc omega magnitude by factor 4.868. The nonlinear creation of palinstrophy D'_nonlinear grows from .092201 to .463446; actual viscous removal D'_viscous grows in magnitude from .052515 to .473060. The forcing term D'_forcing is positive (~.030509 at t4). Thus H' negative is not attributable to a single member whose sign was assumed.

After t=3.76 through 6, actual RK4 work/loss increments .09275903779 and .10642847548, delta E=-.01366943769. Trapezoidal signed higher-scale transfer .04755632364 and high viscous loss .04950753482, delta high E=-.00195133197 (quadrature defect -1.208e-7). This is actual net dissipation while forward transfer and forcing remain positive. No claim that all subintervals or future cycles follow the pattern. Trapezoid estimates are not exact continuum integrals. J_total sampled t1..6=.01182599329; J_internal sampled=0 (H_internal remains <0 at all 251 samples).

Spectral centroid Z/(2E) goes 3.241→4.509 (t1..6); spectral variance 1.435→15.129. Mixed helicity contribution dominates high transfer in this TG example, e.g. t3 .0225010 vs .00086036 each homo-helical contribution (all positive at sampled fields). At t6 H' positive once more, yet H=-.02709497. No monotonicity or universal turn time follows.

## Verification

18 P' material residual max 1.12e-16 absolute; D' split max 1.60e-16; pressure projection and helicity reconstruction relative <2e-15. N64 dt/2 H' max relative 1.24e-11; N96 vs N64 same dt full H' max relative 2.81e-5, P' max relative 4.44e-5, actual pressure term 2.20e-8. N96 full-vs-Galerkin |H'| discrepancy <=9.49e-12; N64 <=1.59e-7. The larger P'/H' relative difference is retained, not counted as physical brake.
Raw log-reconstructed signed rows, field hashes and all cycle summaries in companion JSON. Output artifacts:
- forced-full-audit-N64-dt0.004: 17815416205, sha256:cb85b93a27038ffd79d25ac8f8fbb5342ca128d5a1dba0d68b2075763583a4a9
- forced-full-audit-N96-dt0.004: 17815135908, sha256:c3eb46e5b4985eae19c6f60b20c96dfa5827a3b964b7dc18d1def339d7083806
- forced-full-audit-N64-dt0.002: 17814803994, sha256:4e9f581558d35b3ae4ba9aca3e783bdf266acae6b80c54a50cec4e4b882f00cd

**Conclusion:** for this particular fixed low-mode forcing, a resolved delayed feedback sequence exists and is supported independently by 18 physical-field reconstructions. The global unforced R3 cumulative bound and general forced regularity remain open.
