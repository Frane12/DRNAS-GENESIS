# LYAP01–05 unified research replay

Run from the repository root:
```sh
python drnas.py --lyap all --seconds 60 --out runs
python drnas.py --lyap LYAP05 --seconds 30 --out runs
python migration/check_lyap_suite.py -v
python migration/check_lyap02.py -v
```
Original source snapshots are byte-identical to the five locally rerun scripts (all exit zero). The registry pins SHA-256, the runner uses isolated Python subprocesses with assertions enabled and a shared deadline, and writes per-module logs and a JSON receipt. Results are research-only; no claims, no proof-memory writes, no physical validation. Existing runtime manifest is untouched. This is a common CLI replay, not a new autonomous CORE/GENESIS engine or formal NHC certificate verifier. Full-checkout tests are required before merging. The modules do not yet exchange newly generated candidates dynamically. LYAP02 already has a separate cross-check against the integrated NS route. Global 3D regularity is open.
