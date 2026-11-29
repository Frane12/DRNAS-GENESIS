# DRNAS GENESIS 0.28.2 — Memory Firewall 1.0.0

Based on the supplied actual 0.28.1 NHC Deep source archive. NHC remains 0.2.0; the dispatcher is 0.28.2. This release implements guarded persistent replay for the six existing certified routes, not a general autonomous learning system.

## Operation

- `run_all.py --memory PATH` enables a local SQLite database. Without this option the certified dispatcher remains stateless as before.
- The database contains `proofs` (engine, SHA-256 of canonical task, canonical certificate payload) and `attempts` (engine, task hash, fixed reason code and count). Attempt history is never consulted to establish mathematical truth. It does not preserve arbitrary hypothesis prose or full failed candidates. Those can remain in separate raw research archives.
- Before storing, `MemoryFirewall.remember` treats even an alleged PASS receipt as untrusted, reconstructs the candidate proof, and invokes the independent-process NHC auditor again. Only canonical accepted certificates are committed atomically. Invalid or incomplete batches do not replace previously stored entries. No claimed verdict, scope text, or generator narrative is saved as authority.
- On replay, the task and engine must match exactly. The database payload has a strict format, limits and version; each proof is rechecked by the current NHC implementation. The replayed normalized payload must equal the stored canonical payload. A mixed valid/invalid batch is rejected entirely. A cache miss, bad certificate, timeout or database error does not confer PASS. With ordinary `--memory` the dispatcher may independently solve the task from scratch; with `--memory-only` it returns UNKNOWN instead. `--audit` always checks the supplied candidate even if a cache exists.
- The existing certificate hash and task binding are not signatures; there is no cryptographic authentication of the database author. A valid proof inserted by someone else can pass because it is verified again. Local OS, Python, SQLite and proof auditors remain trusted. A hostile process with code or OS control can defeat these boundaries. No claim of universal immunity to hallucinations.

## Run offline

```sh
cd DRNAS_GENESIS_0_13
python -m pip install -r requirements.txt
python run_all.py universal example_universal.json --seconds 15 --memory knowledge.db
python run_all.py universal example_universal.json --memory knowledge.db --memory-only
python benchmark_memory_firewall.py
```

Use a new writable DB path, not an old policy JSON. `--memory-seconds` defaults to 10 seconds per memory verification, independently of the fresh search budget (`--seconds`); cache lookup and write each have their own additional verification budget. SQLite I/O is not covered by a hard whole-process wall-time limit. `--memory-only` excludes `--audit` and requires `--memory`. Read status from JSON, not exit code alone. The database is not shipped prepopulated.

## Scope and next steps

The six routes are transform, transform_portfolio, discovery, reasoning, universal and observer. The other 18 still fail closed for certified publication. Legacy `genesis.py` recipe files, `planner.py` policy files and raw research entry points remain untouched and outside certified memory. They are not imported; they are not evidence. This is exact-task certified reuse, not cross-problem transfer or automatic creation of new mathematical laws. Memory of failed attempts is a minimal diagnostic ledger, not adaptive strategy learning. NEMESIS, protected generalization, and additional verifier adapters remain future work.

Historical benchmark files refer to the earlier versions; the new benchmark and log contain the actual checks for this release. Development controls are not independent blind validation or empirical confirmation of physical theories.

## Executed results

124/124 checks passed, 0 failed. Six live dispatcher runs stored verified proofs, six fresh-process replays recovered the same scoped certificate hashes. All 48 targeted stored-record mutations were rejected. Twelve additional synthetic stable systems were stored and replayed, and twelve unstable-system forged proofs were rejected at write. Remaining tests cover task binding, clean restoration, fake PASS, UNKNOWN, attempt history, timeouts, mixed batches, duplicate JSON, oversized records, rehashed invalid math, audit precedence, legacy JSON and unsupported routes. Python 3.13.5, SQLite 3.46.1, SymPy 1.14.0, NumPy 2.3.5, SciPy 1.17.0. See `DRNAS_GENESIS_0_13/memory_firewall_results.json` and `memory_firewall_test.log` for the exact ledger. The full prior 636-test cycle has not been rerun in this release; its historical artifacts remain intact.


## Development 0.29.0
See README_NHC_0_29.md for scope and tests.

## Development 0.30.0
See README_NHC_0_30.md. The later release notes supersede earlier version coverage counts.
