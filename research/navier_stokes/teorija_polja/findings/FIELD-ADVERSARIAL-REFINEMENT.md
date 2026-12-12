# Adversarial refinement 2026-12-12

Continuation of #378 / FIELD-ADVERSARIAL-STRESS-COMPLETED.md; no regularity or blow-up claim. The previous N96 dt cap pair followed identical steps. This experiment halves the actual CFL and all other step caps. Same old reference optimizer and fixed seed selection, identical inputs checked by SHA-256 of raw Fourier coefficients (across platforms, tiny optimizer roundoff may alter hashes, requiring numeric comparison). All periodic L=2pi, nu=.0005, G0=144, strict 2/3 cut, full nonlinear RK4. New sparse wavenumbers, componentwise transforms, buffer reuse; float32 for N384 with independent f32/f64 comparison at N256. No R3 continuum certificate.

Local pilot executed with archived initial coefficients and archived reference solver (2N padded tangent, rather than CI reference 3N/2). At N32 RHS and one RK4 step relative discrepancies 1.50576e-16 and 8.47083e-17. Eight shifted FFTs remove quadratic aliases on the base Fourier cube; remove Nyquist planes, projection outside the 2/3 mask. Missing higher modes give a lower estimate of the full omitted nonlinear RHS norm fraction, modulo floating-point error, not a rigorous interval bound. At N32 t=.0405 lower .24604302 vs full .24771914. Not an upper bound or a certification of adequate resolution.

Actual N64 local pilot t=.06: f64 CFL=.25, steps 90, G=382.6695037406, E=10.4311699540, P=27891.2164619, lower residual .1869588153; f64 CFL=.125, steps 179, G=382.6695134602, lower residual .1869589142; f32 CFL=.25, 90 steps, G=382.6694557792, lower .1869587615. Top 1% spatial instantaneous |omega|² regions (not material particles): f64 E share .22661877, G share .64257872. Sampled balance defects ~1.1e-6 relative. These validate only the pilot implementation and short temporal/precision comparisons, not spatial convergence. Archived input raw SHA256 32329ced7f61ea33f2bf98c4c7aaf0aede14ae9171b2d6c7a294ee355cad67f9. CI reoptimizes using prior reference.

Six full high-resolution jobs gated by independent small reference audit: paired N192 f64 CFL, N256 f64/f32, N384 f32, N256 finer CFL extended to .2. Common target .12, actual achieved horizons must be checked. Outputs every .01, checkpoint every .02, alias-cancelled residual lower estimates at .06/.10/.12 and final target, common spherical shell energy/dissipation/transfer and top 1% spatial energy/enstrophy shares. Runner limits may prevent target completion, especially N384 and fine extended N256; wall budget 300 minutes per integration with explicit PARTIAL_TIME_BUDGET nonzero exit; artifact upload always attempted. An OOM or timeout is computational failure, not singularity. Check peak RSS, actual step counts, shared physical shells, initial data and precision before any interpretation. No changes to native runtime, schedule or proof memory. R3 UNKNOWN.

## Run 48947488805 and checkpoint recovery

[Original six-job experiment](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48947488805), commit `80b559d31f0de3d2084e78e5f6db0aad16093a56`. All six initial hashes match. Five jobs completed at 0.12. The extended f64 job stopped at step 2364, t=0.1657395446612734 after 18008.95 s, status `PARTIAL_TIME_BUDGET`. The last row has E=10.33278381, G=9331.72989, G'=480377.98, 47.78% of G near the componentwise cut. Treat the late interval as a stress test of the finite truncation.

### Spatial sensitivity at t=0.12

| Grid | Precision | CFL | G | max vorticity | Lower estimate of omitted nonlinear norm |
| --- | --- | ---: | ---: | ---: | ---: |
| 192 | f64 | .25 | 1112.9352 | 797.90 | 17.17% |
| 192 | f64 | .125 | 1112.9363 | 797.90 | 17.17% |
| 256 | f64 | .25 | 1147.1124 | 866.50 | 14.36% |
| 256 | f64 | .125 | 1147.1138 | 866.50 | 14.36% |
| 256 | f32 | .25 | 1147.1114 | 866.50 | 14.36% |
| 384 | f32 | .25 | 1175.5359 | 957.26 | 10.84% |

At N256 halving CFL changes G by 0.000118%. Going from N256 to N384 at matched f32 and CFL .25 increases G by 2.48% and maximum sampled vorticity by 10.47%. These are pairwise differences. Sampling the maxima on different grids also affects the comparison.

Direct Fourier comparisons keep modes represented by both fields with signed indices and real-FFT weights. Entries are 100 times the norm of the difference divided by the norm of the second, restricted to the same set. The gradient norm weights each squared coefficient by |k|².

| Fields at t=0.12 | Relative velocity, sphere below 12 | Relative velocity, common cube | Relative gradient, common cube |
| --- | ---: | ---: | ---: |
| N192 CFL .25 vs .125 f64 | 0.00000520% | 0.000260% | 0.00268% |
| N256 f32 vs f64 CFL .25 | 0.000163% | 0.000237% | 0.00117% |
| N192 vs N256 f64 CFL .25 | 0.4466% | 3.826% | 31.34% |

Differences are strongly scale-dependent. Even similar scalar G values can hide disagreements in the vector field. The independent f32 N256 vs N384 check is emitted by the compare job as `common-modes.json`.

### Full quadratic product of the saved trigonometric polynomial

Let B be the solenoidal projection of u × curl u for the snapshot, with zero mean. For each axis the input support ends at K=floor((N-1)/3), so B has no component beyond 2K. Padding to an even M>4K gives the full product before cutting back to the retained cube. The last two columns give the fraction of the L² norm outside the cube for B and for curl B respectively. These are instantaneous floating-point diagnostics. No inference about continuum solution error follows directly.

| N | CFL | t | Padded M | Omitted B | Omitted curl B |
| --- | ---: | ---: | ---: | ---: | ---: |
| 192 | .25 | .12 | 256 | 17.183% | 38.995% |
| 256 | .25 | .12 | 360 | 14.365% | 35.069% |
| 256 | .125 | .16573954 | 360 | 40.205% | 55.268% |

At the last saved time the eight-shift lower estimate is 38.104%. For the same trace, integrating G via the endpoint values and G' adds h²(G'left − G'right)/12 to the trapezoid on each actual interval. The absolute relative energy-balance defect changes from 1.69125e-4 to 4.83361e-8. Both estimates are kept. Improved quadrature does not establish spatial convergence.

### Reproduction

Run in `research/navier_stokes/teorija_polja/evidence/ADVERSARIAL-REFINEMENT`. Unpack each relevant original artifact to its own directory named by the tag. The original extended archive is [16616916162](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48947488805/artifacts/16616916162), SHA-256 `cfac5578754baa1f01799294f9fc3263f65b04b3221b79b88c9a6690c48fa9b6`.

```bash
python refine.py --selftest
python test_refine.py -v
python compare_fields.py 192-double 256-double
python snapshot.py 256-double-fine-extended/checkpoint.npz
python refine.py --resume 256-double-fine-extended --out continued \
  --n 256 --precision f64 --cfl .125 --nu .0005 --T .20 --minutes 330 --workers 2
```

Initial on-disk recovery test ran five more steps to t=0.1659841310 with G=9449.7433 and E=10.33163539. This short probe is separate from the production continuation. The small-grid tests compare uninterrupted and resumed final coefficients bitwise for both precisions, including a stop between sample times.

PR #379 reuses the three SHA-256-verified archives from run 48947488805. Once those expire run a fresh matrix. Fresh runs split the 256 f64 fine trajectory at the regular sample 0.12 into two jobs. New checkpoints embed their own trace and field hash to survive a later, incomplete trace write. A timeout still returns exit 2 with a partial archive. No restart repeats the optimizer or interpolates the saved field. Use the same grid, precision, CFL and viscosity with a separate output directory. The padded audit is sized here for N up to 256.
