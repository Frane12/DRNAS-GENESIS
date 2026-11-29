# NS20 and NS25 — scoped, reproducible Navier–Stokes research checks

Status: independently rerun, proposed research migration, **not** registered in the full GENESIS/NEMESIS/NHC runtime. The public repository currently contains only the initial YM example and is not a complete runtime (see MIGRATION.md). No universal 3D regularity or blow-up claim is made.

## Provenance and deduplication

Source files from the DRNAS project library, created 2026-11-28 after the integration cutoff:
- `ns20_verify.py` (19:45:54 UTC), original SHA-256 `11d87d2bb5402635425db74bf2b0cf4d5f1650a7d97b40db45c45102b1e340a9`. The duplicate `ns20_verify(1).py` has the same hash; imported once. The portable version changes only the CSV path and adds assertions for solver success, positive sampled q, and refinement error < 1e-7. Tested portable SHA-256: `6be0cf0d3227ad0d00908e0295de933e4ac45cb400faea9805b9283532504e8d`.
- `ns25_verify.py` (20:03:27 UTC), original and tested SHA-256 `6793639eb63364a6e2885c6eb1b5e5f39b6e9bf40cc4eb278cb3894d7c169621`.

Independent execution 2026-11-29; Python 3.13.5, SymPy 1.14.0, NumPy 2.3.5, SciPy 1.17.0. These dependency versions match the repository's existing requirements. No additional external dependencies.

## Scope / acceptance firewall

| Check | Accepted conclusion | Excluded inference |
| --- | --- | --- |
| NS20 symbolic | For the prescribed axial strain a(t) and the Gaussian radial vorticity/swirl ansatz, the curl and the two tested PDE residuals vanish when q' = 4 nu - a q. | Not a general finite-energy 3D NS solution; the imposed linear background strain is not finite-energy on R^3. The script does not independently verify the full pressure/axial/radial system. |
| NS20 numerical | Three specified ODE trajectories reproduce the constant and singular-imposed-strain exact formulas; the relaxing-strain case is a numerical result. | A singular imposed strain is not a spontaneous NS blow-up; bounded cases do not prove general regularity. |
| NS25 symbolic | The constructed scalar balances and ratios are algebraically consistent with the checked identities. For the explicit local divergence-free vector field the origin curl and azimuthal residual are as asserted; radial integral primitives differentiate correctly. | Scalar balances need not be realizable by an NS velocity. The vector field is not an NS solution; no NS blow-up or general regularity certificate. A global cutoff and norm estimates are not independently implemented by this script. |

The acceptance labels above are the NHC/NEMESIS-compatible *policy* for these standalone checks, not evidence of actual execution of those missing runtime components. Full integration and end-to-end regression require the complete GENESIS bundle and its certificate API.

## Reproduce

From the repository root, in an environment with the pinned requirements:

```sh
python -m pip install -r genesis/DRNAS_GENESIS_0_13/requirements.txt
python research/navier_stokes/ns20_ns25/ns20_verify.py --output /tmp/ns20_results.csv
python research/navier_stokes/ns20_ns25/ns25_verify.py
```

Run without Python's -O flag (assertions must be enabled). The standalone checks both exited 0. NS20 maximum refinement differences: constant 2.22e-10, relaxing 3.86e-10, singular prescribed strain 2.12e-10. Maximum exact trajectory errors: constant 2.21e-12, singular 2.04e-12. Relaxing-strain minimum q = 0.7307200889279281 at t = 0.18971118635649367. The portable run produced byte-identical CSV output to the original run (SHA-256 `597c170b8b68d65c294783e4e9469a1cdfe78e88b65959459d80356b18705033`). NS25: zero energy, enstrophy and growth residuals; ratios Q and 3; divergence-free local field, expected nonzero azimuthal residual, and checked primitive derivatives.

Do not merge as a complete runtime integration until full regression and certificate dispatch are available.
