# GENESIS 0.41.1 — STRUCTURE (experimental research engine)

PCMAX-inspired extraction of incidence components, weighted contradictions, and cancellation of internal flux variables. Registered in the existing public dispatcher, NHC separate process verifier, NEMESIS and proof memory. Input is a JSON object with `rows` (1–128 rational affine premises, at most 128 distinct variables) and optional `mode`: `both`, `contradiction`, `balance`. A row `{"a":{"x":1},"b":"3/2","sense":"<="}` means x ≤ 3/2. Exact integers/rational strings only; encode >= by multiplying both sides by -1. Variables must be identifiers; premises must already have consistent units. This engine does not parse arbitrary PDEs or discover a physical model from prose.

```sh
python run_all.py structure example_structure_energy.json --seconds 20 --memory proofs.sqlite
python run_all.py structure example_structure_balance.json --seconds 20 --memory proofs.sqlite
python test_structure_core.py
python test_structure_integration.py
```

`AFFINE_INCONSISTENT`: nonnegative multipliers for inequalities (signed for equalities) yield 0 ≤ a negative number. `AFFINE_EQUALITY_DERIVED`: exact weighted equality consequence of supplied premises; not an unconditional conservation law, may be vacuous if premises are inconsistent. `AFFINE_FEASIBLE_MODEL`: exact assignment satisfying every premise, sought by NEMESIS in contradiction mode. If no certificate checks, UNKNOWN. Physical validation always false. HiGHS only proposes weights and feasible points; rational verification is performed independently in NHC. No CDCL fallback. LP search/rational recovery and cancellation are incomplete implementations; not a complete symbolic PDE solver. No claim of general polynomial-time solving, physical discovery or novelty of Farkas' lemma. Memory rechecks proofs against exact source hash and task hash. `run_all_research_raw.py` returns unverified candidates only. Historical benchmark artifacts are retained; 16 new end-to-end GENESIS tests and 7 core tests passed locally, including one existing YM route. Full installed integrated base and all YM modules were not rerun.
