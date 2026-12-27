# Independent local replay: C12 direct spatial contractions (2026-12-27)

**Status: PASS on 14 stored primary fields; endpoint spatial quadrature control PASS.** This is a separate numerical replay of actual frozen Fourier fields, not another PDE evolution, an interval-certified continuum estimate, or a proof of global regularity.

## Provenance and reproduction

- Original signed physical-term audit: [9eddd1a0](https://github.com/Frane12/DRNAS-GENESIS/commit/9eddd1a0a2c88d45af321a2a2cf649cc45504ab3), workflow [52180596005](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52180596005).
- Original source: [9364dcf8](https://github.com/Frane12/DRNAS-GENESIS/commit/9364dcf894dd8e49b7cede4ee06d863586ffb2a2).
- Frozen N48-primary input Actions artifact ID `17999794745`, ZIP SHA-256 `bc6ffabfc955045f4508fe0fb6a70477fb7ac7831ea820618f015fd24c8205b1`. Extract original ZIP into `INPUT/` with `report.json` and `fields/`. `report.json` SHA-256 `5521ee742770d39564657a1c8c434634a680f56531547a9b3abb4c80af8ae840`.
- Same seed, N=48, nu=0.0002, dt=0.001, T=0.6. Four original control trajectories are not four unrelated initial conditions. This replay covers the primary trajectory only, with nine additional saved times beyond the five original sample times. No raw fields or artifact credentials are committed here. Reproduction requires the original unexpired artifact or an archived copy with the same digest.
- Code verifies each original NPZ SHA-256 against its row and evaluates the seven direct spatial terms from the Fourier field. The independent alternative evaluation uses the product-rule gradient of `d` for the integrated Fisher cross term V3, not the Laplacian of log(rho+eps); both forms are reported. The scalar comparison uses the archived physical tangents, and the full instantaneous pressure is independently computed by the Fourier Poisson equation. The harmonic rate uses the archived entropy scalars and the sampled record, not a continuum record.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python C12_independent_spatial_replay.py INPUT C12_independent_spatial_replay_N96.json --grid 96
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python C12_independent_spatial_replay.py INPUT C12_independent_spatial_replay_N128_endpoint.json --grid 128 --time 0.6
```

Executed with Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, double precision.

## Numerical gates

- Max relative direct vs scalar reconstruction error across 14 fields: `8.6056053847535368e-14` (acceptance threshold `1e-6`).
- All total Fisher viscosity sums negative: `True`. The two independent V3 evaluations have max relative difference `2.5808087870787572e-09` at grid 96; endpoint grid 128 difference `9.9772144953871225e-14`.
- At t=0.60, Qsp/QKsp direct grid-96 vs grid-128 relative differences `1.8802742630190373e-16` / `7.0995052557908150e-15`. The 128^3 evaluation refines spatial quadrature of the same N48 field, not the PDE trajectory.

## Direct physical source and harmonic rate

Let J = xi (Qsp + 0.2 Y QKsp), the joint signed spatial input from these two terms only (not the full PS net).

| t | Qsp | QKsp | J | harmonic physical rate | mixed div FJ (Qsp) |
|---:|---:|---:|---:|---:|---:|
| 0.000 | 3433614.091058611 | 309111.327421321 | 1811057.167899531 | 0.006860466 | -1.372728143672e-12 |
| 0.025 | 3431405.662152776 | 309323.117978081 | 3697848.859244402 | 1.030947267 | -1.560679632651e-11 |
| 0.050 | 3425220.576850956 | 309450.834991241 | 3935248.951322122 | 3.881431861 | -2.946570782327e-11 |
| 0.100 | 3401037.686133199 | 309435.939027146 | 4318563.355175652 | 16.153107917 | -5.466395992491e-11 |
| 0.150 | 3361454.872954002 | 309009.188820174 | 4662730.393369108 | 38.783819692 | -7.408013604177e-11 |
| 0.200 | 3307100.889014516 | 308083.839521546 | 4977978.876158134 | 73.308026708 | -8.473085681627e-11 |
| 0.250 | 3238826.653329134 | 306552.649106031 | 5263498.899553085 | 120.735496707 | -8.362670620427e-11 |
| 0.300 | 3157682.171272457 | 304298.676689014 | 5516358.502681228 | 181.479503172 | -6.786011966103e-11 |
| 0.350 | 3064888.256415021 | 301206.911011235 | 5732922.386474281 | 255.316400403 | -3.468776978363e-11 |
| 0.400 | 2961804.030946278 | 297175.531771125 | 5909389.132568414 | 341.380293397 | 1.839550458243e-11 |
| 0.450 | 2849891.382562833 | 292125.728987408 | 6042177.567411401 | 438.194611997 | 9.359359313927e-11 |
| 0.500 | 2730677.713554278 | 286009.246557125 | 6128278.327324329 | 543.739886993 | 1.927585225394e-10 |
| 0.550 | 2605718.408092006 | 278813.130780897 | 6165570.993752133 | 655.554130787 | 3.173533548085e-10 |
| 0.600 | 2476560.449006287 | 270561.502659311 | 6153081.319753005 | 770.859324670 | 4.684288555748e-10 |

- The largest sampled J is at 0.55: 6165570.993752133; at 0.60 it is 6153081.319753005 (sample-to-sample decrease 0.202571246%). This is a sampled turnover, not a certified stationary time or proof of continued decrease. J is still 3.397508 times its initial value.
- Mixed FJ changes sign in the sampled bracket (0.35, 0.40); the root time is not certified.
- QKsp is not monotonically decreasing over the enlarged sample set: it initially increases to its sampled peak at t=0.05, then decreases in the remaining saved samples.
- Sampled harmonic response integral: 14-node trapezoid 152.675160137716; 14-node nonuniform Simpson 152.208216322589. The earlier 5-node trapezoid is 156.58365411446448, 3-node trapezoid 170.0737787219551. These quadratures are diagnostics, not interval bounds or demonstrated convergence of the cumulative functional.

## Scope and reproducibility

Signed original PS ledger and reserve remain untouched. No new dissipation credit; no changes to original F; no inference that the harmonic response dominates the signed net. The input field is periodic, not a certified R3 solution. Direct Q and QK are evaluated independently of temporal residuals, but the comparison uses the same archived field and archived tangents. The Gram and full PS ledger checks in the original audit were separately recalculated from archived JSON, not from a new Gram projection in this local replay. No cryptographic commit signature is asserted.

SHA-256 of exact published replay files:

- `426c9662f23860b53737deb52485c43b293da6bf900d9c3abe68dfb8a135942d`  `C12_independent_spatial_replay.py`
- `b2f31663d1d6f661ed283c9ac6772590ba059da79b6f95c059a6b2d08698b101`  `C12_independent_spatial_replay_N96.json`
- `62316c371acc42308bca54ef8bad1396738c813c8a7837bc60f6404b7e0f4ef9`  `C12_independent_spatial_replay_N128_endpoint.json`
