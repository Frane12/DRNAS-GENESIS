# Changelog

## 0.1.4-dense.1 — 2026-12-15 (experimental)

- Added an opt-in dense 3-CNF model builder. It recognizes complete parity patterns, estimates free bits by damped messages, projects onto the exact GF(2) solution space, and tries bounded symbolic repairs. It emits no UNSAT result.
- Added xor-combined, which tries the existing separator first and uses the remaining budget for the dense pass. Existing modes retain their routing.
- Added exhaustive small-system projection checks, sign-mask and repair checks, and a one-CPU paired benchmark with a source fingerprint recorded before generation.

## 0.1.3-xor-separator.2 — 2026-12-14 (experimental)

- Added xor-auto as a separate opt-in mode. On an unresolved partition attempt, existing REGIONAL5 receives only remaining time on the same monotonic clock. The default route and the isolated xor-separator mode are unchanged.

## 0.1.3-xor-separator.1 — 2026-12-14 (experimental)

- Added optional xor-separator mode with parity-supported grouping, exact bounded separator tables and reverse reconstruction. Normal routing is unchanged.
- Added independent DRUP replay for an empty projection on inputs within the existing verifier limit. No partial table can trigger a proof.
- CNF_ONLY=1 builds SAT without Boost-dependent operator modules.

## 0.1.2-adaptive-repair.1 — 2026-11-25 (experiment)

- Added an opt-in bounded multi-guard controller which ranks source-clause impact, tries conditional propagation, retains strict seed improvements, and independently checks complete answers. Paired fresh and separate transfer-generator controls; not the default schedule. CI results pending.

## 0.1.2-boundary-repair.1 — 2026-11-25 (experiment)

- Added an opt-in post-installation repair against the original clauses, with conditional propagation and independent model and prefix audits. See `experiments/boundary-repair/` for the frozen paired protocol and patch to the BOUNDARY100 kernel.

## 0.1.2 — 2026-11-25

- Imported the latest pinned WORDLIFT23 word-arithmetic recovery into the existing affine kernel, with source unit closure and its bounded circuit budget.
- Added two end-to-end shift/XOR/add circuit tests; all accepted models are checked against the original clauses.
- Re-froze the release source and generated another prospective 50-instance panel, keeping the earlier panels separately labelled.

## 0.1.1 — 2026-11-25

- Separated proof helpers from active cross-kernel messages after the first frozen pilot exposed avoidable work and regressions.
- Restored source-bound Hall/GF(2) recognizers and independent structural certificate checkers.
- Restored the UNIFIED projection/reconstruction/constructive-repair path and gave it a bounded chance after the FUSION kernel.
- Repeated soundness tests and froze a separate fresh panel. The original pilot remains recorded and is not relabelled as blind validation of this revision.

## 0.1.0 — 2026-11-25

- Established DRNAS CORE and the continuing `development/drnas-core` branch.
- Integrated pinned AFFINE23, UNIFIED3, UNIFIED8 factor reasoning, FUSION1 and GENERAL14 contract/memory kernels in one native executable.
- Added a checked cross-kernel RUP ledger, original-model acceptance, evidence composition and bounded serial scheduling.
- Added independent model, RUP, symbolic and capacity acceptance, external timeout, provenance and reproducible paired benchmark harness.
- Added truth-table soundness tests, signed GF(3) reconstructions, exhaustive factor projection checks and negative evidence/input tests.
- Kept delayed memory optional pending a stable verified gain.
