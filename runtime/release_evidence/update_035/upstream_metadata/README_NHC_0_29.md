# GENESIS 0.29.0 — YM bridge + NEMESIS pilot

Development release based on 0.28.2. Original 24 routes retained; 6 existing certified routes plus new `ym_dimension` (7/25). Other 18 still fail closed. Three original YM archives are bundled unchanged under `research_archive/ym/` (YM127, YM130, YM139); only the YM127 monomial dimensional task format is connected to the NHC dispatcher. Neither the original C++ generator, other YM127 functions, YM130 or YM139 execution, nor CORE SAT are integrated. No exhaustive inventory of every historical YM module was performed.

## Reproduce
```
cd DRNAS_GENESIS_0_13
python run_all.py ym_dimension example_ym_dimension.json --memory knowledge.db
python run_all.py ym_dimension example_ym_dimension.json --memory knowledge.db --memory-only
python benchmark_ym_nemesis.py
python benchmark_memory_firewall.py
```

YM dimensions are conditional on supplied seed vectors in SI order (kg,m,s,A,K,mol,cd); the generator and independent checker sum exact integer exponents. DIMENSION_MATCH/MISMATCH are scoped mathematical claims only; PASS with DIMENSION_MISMATCH certifies a mismatch, not the requested equality. Seed assignments, domain validity and actual physical meaning are not verified. The catalog replay directly calls the checker in process for bulk tests; five live dispatcher checks use subprocess NHC. No automatic import of old candidate conclusions as facts. Original YM archives remain untrusted research artifacts.

NEMESIS runs before the ordinary reasoning path for rational polynomial nonnegativity on boxes, up to 3 variables and degree 8. Bounded dyadic grid (up to level 6, at most 4096 points, default additional search budget 1 s; --nemesis-seconds 0 disables). Exact negative witness is submitted to NHC; absence of a witness is not proof of nonnegativity. The proof verification has an additional --seconds budget if a candidate is found. Explicit audit and memory-only do not invoke NEMESIS. A contradictory verified cache result produces UNKNOWN. No broad autonomous countertheory generation, adversarial verifier fuzzing at runtime, or other domain coverage yet.

## Executed tests
9044/9044 targeted development checks: 2991 archive dimensional expressions, 2991 mutated vectors, 2991 swapped claims, 32 generated polynomial witness cases, 32 forged witnesses, two search controls, five live dispatcher/memory checks. Generated witness tests have repetitions and are not blind. A broader memory regression was interrupted after 44 successful controls; no completed 0.29 full regression result exists. Old 0.28.2 logs/results are retained and are historical, not 0.29 results. See `ym_nemesis_results.json`, `ym_nemesis_test.log`, `memory_firewall_0_29_partial.log`. No physical or independent scientific validation.
