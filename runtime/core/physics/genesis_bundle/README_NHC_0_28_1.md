# DRNAS GENESIS 0.28.1 / NHC 0.2.0 — Deep certificate verification

This patch is based on the actual supplied GENESIS 0.28.0 NHC archive. It fixes the publication leak found by the previous stress test: adding an arbitrary `invented_conclusion` to a mathematically correct nested proof object was sufficient for the old adapter to relay that text inside its approved output.

## Change

- `DRNAS_GENESIS_0_13/nhc_schema.py`: branch-specific, typed reconstruction of published proof payloads. Recursive proof operators (`even_monomials`, `bernstein`, `witness`, `square_factor`, `split`) have exact key sets. A nested extra key, invalid operator, wrong type, or excessive depth rejects the certificate. Exact rational strings and integers are normalized as rational strings; no free-form narrative is accepted as a mathematical value. Boolean and integer slots are distinct.
- `nhc_verify.py`: reconstructs the publication certificate before running the mathematical auditor. Unverified top-level metadata is discarded, including search method labels where not required for the mathematical proof. Branch labels that are required are checked; the spectral witness label is checked when supplied. Only the checked reconstruction is returned. Task SHA-256 binding and fixed claim/scope definitions remain in force.
- `nhc.py`, `run_all.py`: version bumped to 0.2.0 / 0.28.1, existing separate verifier process and fail-closed gate retained.
- Rejected certificate is not proof of the opposite statement; absent another accepted certificate the gate returns UNKNOWN. A batch can still PASS for other independently accepted, scoped claims.

## Reproduce

```sh
cd DRNAS_GENESIS_0_13
python -m pip install -r requirements.txt
python benchmark_nhc.py
python benchmark_nhc_deep.py
python benchmark_nhc_variants.py
python run_all.py observer example_observer.json --seconds 15
```

Run with Python assertions enabled (not `-O`). Logs and JSON results are included. Prior results are preserved as historical files; they refer to earlier versions. `nhc_stress_0_28_0.json` is the archived original stress ledger, including the original publication failure and original short-budget runs. The new replay uses 15 seconds for the live cases, not the old two-second stress cap. The initial variants check found a malformed spectral method label was normalized rather than rejected (no narrative leak); the final version rejects it. The initial variant ledger is preserved.

## Trust boundary and remaining work

Only six certified dispatcher routes are supported (transform, transform_portfolio, discovery, reasoning, universal, observer). The other 18 still return UNKNOWN/NO_REGISTERED_VERIFIER. Raw research entry points can bypass publication control and are not certified. The code, local OS, interpreter and auditors must be trusted; process separation is not a security sandbox or a signed attestation. This patch does not yet implement the persistent-memory firewall, a general adversarial research agent (NEMESIS), adaptive budgets, or additional scientific proof adapters. It does not validate scientific conclusions, global singularity claims or experimental physics, or establish immunity to all hallucinations. The development checks overlap and are not an independent blind holdout. See the previous release README for the original integration architecture.

## Final executed results

| Suite | Passed / total |
|---|---:|
| Original regression | 158 / 158 |
| Deep replay and mutation | 436 / 436 |
| Alternative proof branches | 42 / 42 |

636/636 checks across three overlapping development suites, not 636 independent discoveries. Deep suite: 224 previous mathematical controls, 146 leaf mutations, 35 recursive controls, 13 process-level publication checks, 10 adapter checks, 8 end-to-end tasks. `nhc_attack_reproduction.json` includes the old archived output, final patched rejection and clean positive control. All six supported routes passed original regression. No new adapters were added. `SHA256_NHC_0_28_1.txt` records the final code and new result files. `SHA256_NHC_0_28.txt` refers to the historical original release and does not describe the modified files.
