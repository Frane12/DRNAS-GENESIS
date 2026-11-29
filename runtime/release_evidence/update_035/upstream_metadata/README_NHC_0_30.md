# DRNAS GENESIS 0.30.0 — YM integration and inventory

Development release derived from the actual 0.29.0 source archive. The integration is staged, not a claim that every YM module, its research memory, or CORE has been unified.

## Inventory and preserved sources

`research_archive/ym_inventory.csv` enumerates 165 visible Library ZIP names (107 distinct numbered YM labels) found using DRNAS_YM, DRNAS-YM, YM-number and YangMills filename patterns; it distinguishes metadata-only, nested-only, bundled and executed archives. 10 top-level ZIPs are physically bundled unchanged, including the historical YM53 collection and textbook reproduction collection. Their 51 nested ZIP entries are listed separately; they are not recursively validated or executed. Labels YM7–YM37 and YM39 were not found by these filename searches; this does not prove the corresponding source was lost or never existed. `ym_archive_pins.json` gives SHA-256 of bundled bytes; pins are local integrity checks, not signatures or authentication. No historical database contents are accepted as proof by GENESIS.

## Native research replay

```
cd DRNAS_GENESIS_0_13
python ym_research.py YM55 --seconds 90
python ym_research.py YM95 --seconds 90
python ym_research.py YM110 --seconds 90
python ym_research.py YM118 --seconds 90
python ym_research.py YM127 --seconds 90
python ym_research.py YM128 --seconds 90
python ym_research.py YM130 --seconds 90
python ym_research.py YM139 --seconds 90
```

Eight original modules ran to completion in this environment. C++ modules compile from their original source; YM95 uses one archived seed (10000 per arm, 952026), not all three historical runs. For YM55, YM110, YM118, YM128, YM139 the original scripts run; YM127 and YM130 also execute their original independent numerical/algebraic verification scripts. Python, NumPy, SciPy, SymPy, pandas and a C++17 compiler with Boost headers are needed as applicable. `ym_research.py` is a separate research entrypoint, not a certified dispatcher route. The runner checks archive hashes, extracts to temporary directories, deletes declared stale output files before execution, imposes stage wall-time limits, and reports fresh output hashes and original raw logs. It is not an operating-system sandbox against hostile code; run only trusted local archives. Native report results remain UNKNOWN for NHC publication, even when the research state is COMPLETED. No raw report is inserted into Memory Firewall. The temporary output files themselves are not retained by this runner; output hashes, bounded logs and available summaries are retained in the replay reports. Original archives remain bundled.

## Scoped proof integration

The certified dispatcher now has 11/29 supported routes (6 prior GENESIS + 5 YM); 18 unsupported routes still fail closed. Four new adapters use explicit exact proof schemas and distinct checking computations. All are compatible with Memory Firewall exact-task revalidation.

| Route | Source | Scope |
| --- | --- | --- |
| ym_dimension | YM127 | integer SI exponent arithmetic, conditional on seed assignments |
| ym_hamiltonian | YM130 | canonical polynomial vector field and exact dH/dt=0; not numerical trajectory or conversion efficiency |
| ym_tidal | YM139 | bound for restricted squared normalized objective ad/3+z(a+d)/4 on nonnegative simplex a+d+z=1; max 3/32, witness 3/8,3/8,1/4; no physical coupling proof |
| ym_su2 | YM55 | exact local curvature at rational first jets; Pauli matrix auditor vs vector cross product generator; no continuum/mass gap claim |
| ym_static_mixture | YM128 | exact normalized parameter arithmetic and positive-mixture prerequisites; formal moments are physical mixture moments only when prerequisites hold; not full covariant dynamics |

Use `python run_all.py ym_hamiltonian example_ym_hamiltonian.json --memory knowledge.db` (similarly for the other examples) and `--memory-only` for fresh revalidation. For the catalog, `python ym_catalog.py --list` returns 48 seed objects and 13 source relations; `python ym_catalog.py --definition G4 > task.json` creates a strict dimensional task; run with `python run_all.py ym_dimension task.json`. The catalog provides 2991 archived candidate definitions. Seed definitions are not verified physical laws. `ym_inventory.py` rebuilds inventory from the recorded library filename snapshot and bundled archives; it does not access the user's Library itself.

## Executed tests on 0.30.0

- `benchmark_ym_bridge.py`: 960/960 (140 archived YM130 shapes, 65 tidal bound cases, mutations, CLI and memory).
- `benchmark_ym_quantum_static.py`: 25073/25073 (8257 archived YM128 parameter cases including 1299 passing prerequisites and 6958 not passing, two mutations per case; 96 new SU2 rational local jets, two attacks per jet, and live CLI/memory checks).
- `benchmark_ym_nemesis.py`: 9044/9044 rerun of the 0.29 targeted YM127/NEMESIS suite.
- One additional catalog G4 end-to-end proof, PASS; eight native replay results separately recorded.

These counts are repeated development controls, not independent research results or an external blind holdout. The large replay suites call the verifier in process; live CLI tests exercise separate-process NHC and memory. Full older 636 and 124 regression suites have not been rerun in this release. NEMESIS is still the bounded polynomial witness search from 0.29; broader adversarial domain reasoning is not yet integrated. No proof of general non-hallucination, physical novelty, autonomous new physics, or cross-task generalization is claimed.
