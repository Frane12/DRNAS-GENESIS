# Full DRNAS runtime migration (0.41.1) — staging only

The branch is based on NS20/NS25 draft PR #1. It is **not** a completed runtime import. The complete locally reconstructed release has not been pushed: the execution container has no direct GitHub network access or Git LFS client, and the connector cannot bulk-upload its local filesystem.

## Local reconstruction, 2026-11-29

- Original integrated 0.32.0 part 1 + part 2, updated using the original hash-guarded installers 0.41.0 (547 files) and 0.41.1 (31 files).
- verify_installation.py: 5,481 files checked, zero mismatches, including the full YM vault. This certifies byte integrity, not scientific truth.
- Fresh STRUCTURE tests: 7/7 detector and 16/16 integration checks.
- bridge capabilities: 41 research routes, 23 NHC routes, 196 runnable YM plans. Not a fresh replay of all plans.
- Fresh AR08 archived certificate replay: AR08.2 125, AR08.1 70, AR07.2 160. Not independent datasets and not fresh discovery.
- The original bridge regression script still expects 40 research and 22 NHC routes; update and rerun this test before merge. Full regression/CI remains pending.
- 32 research source files (including available NS reproduction packages through NS34, AR08, energy and associated material) are collected in the migration kit as non-registered research candidates. They must not automatically enter the NHC proof memory; standalone archived checks are not a proof of general 3D NS regularity.

## Required source archives (SHA-256)

| Archive | SHA-256 |
| --- | --- |
| DRNAS_INTEGRATED_0.32.0_DIO_1.zip | 5b714f999ff74f3f847c5581a8a4d77a34459d9ea72227e25ced6a2acc234923 |
| DRNAS_INTEGRATED_0.32.0_DIO_2.zip | 18860462fce39460c0d6121cd46841fd8e44902b830a9a313522e9be3e8279bb |
| DRNAS_INTEGRATED_0.41.0_UPDATE.zip | ccf8300bd4e81ac9a714297a93a15aa54ff79406eef858deb1eadcc7840037c7 |
| DRNAS_INTEGRATED_0.41.1_STRUCTURE_UPDATE.zip | 7ea4bc5308d431eac5fd6edf85bee5ed407c30bed0f606e155642d224c778aa5 |

Use the migration kit provided separately to reconstruct into runtime/ and research/migration_candidates/ without replacing the existing repo contents. The kit includes both updates, candidate manifest, and import script; the two original base archives are separate. The manifest covers ~2.81 GB; 2,491 YM vault blobs occupy ~2.52 GB. Some individual blobs exceed 100 MB. Git LFS (or reviewed external object storage) is required; never commit these large blobs as ordinary Git objects.

## Merge gates

1. Review source ownership, third-party licensing and private information: this repository is public. Verify LFS capacity before upload.
2. Stage only on this integration branch. Preserve all release hashes; keep candidates separate until reproducible integration tests and certificate checks pass.
3. Verify the complete release from a fresh checkout, including all LFS objects and regression tests. Run CI. Do not merge while runtime/ is absent or regressions are pending.
4. Promote verified candidates through GENESIS/NEMESIS/NHC only after registration, bounded execution, scope-specific verification and regression. Keep UNKNOWN, numerical results, conditional claims and mathematical proofs distinct.

No runtime upload or main-branch change is claimed by this status file.
