# DRNAS 0.41.1 migration status

## Verified locally on 2026-11-29

- Reconstructed the release from the two original 0.32.0 archives and the verified cumulative 0.41.0 and 0.41.1 updates.
- Prepared a fast-forward commit based on this PR branch. A fresh local Git checkout hydrated all 2,493 LFS paths. All 5,481 release-manifest entries matched before and after task execution. Git LFS integrity checks passed.
- Replayed CORE/GENESIS integration (75/75, 48/48 and 48/48), STRUCTURE (7/7 and 16/16) and the JSON bridge (53/53). The bridge test copy updated its two route-count expectations to 41 research routes and 23 NHC routes. The released manifest-covered files remain unchanged.
- Passed six checks through `drnas.py`, including CORE matrix counterexample, NEMESIS affine witness, NHC verification of GENESIS RG2, YM139 research output and invalid or unsupported input handling.
- The common entrypoint accepts full JSON proposals and the supported Croatian matrix question. The bridge reports 196 runnable YM plans. The fresh replay exercised selected plans.
- The migration contains 32 research source archives as candidates. NS20 and NS25 are provided as separately verified research scripts.

## Pending on GitHub

The draft PR contains the importer, task entrypoint, verification and Actions configuration. The runtime and the LFS payload of approximately 2.7 GB are staged locally. GitHub refused an unauthenticated Git push. The connected GitHub editor can update small repository text files. Git and Git LFS still need authenticated write access to transmit the staged objects.

After upload, verify the same commit from a fresh GitHub clone with LFS, confirm Actions, and then merge this PR. Keep the intake of subsequent research candidates behind registration and certificate checks.

### Reproduce the task interface after installing the runtime

```sh
python3 drnas.py --capabilities
python3 drnas.py -- 'Provjeri je li matrica [[1,2],[2,1]] pozitivno semidefinitna.'
python3 drnas.py --file runtime/developer_kit/examples/genesis_rg2.json
python3 migration/check_task_entrypoint.py
```

## Required source archives (SHA-256)

| Archive | SHA-256 |
| --- | --- |
| DRNAS_INTEGRATED_0.32.0_DIO_1.zip | 5b714f999ff74f3f847c5581a8a4d77a34459d9ea72227e25ced6a2acc234923 |
| DRNAS_INTEGRATED_0.32.0_DIO_2.zip | 18860462fce39460c0d6121cd46841fd8e44902b830a9a313522e9be3e8279bb |
| DRNAS_INTEGRATED_0.41.0_UPDATE.zip | ccf8300bd4e81ac9a714297a93a15aa54ff79406eef858deb1eadcc7840037c7 |
| DRNAS_INTEGRATED_0.41.1_STRUCTURE_UPDATE.zip | 7ea4bc5308d431eac5fd6edf85bee5ed407c30bed0f606e155642d224c778aa5 |

Use the migration kit provided separately to reconstruct into runtime/ and research/migration_candidates/ without replacing the existing repo contents. The kit includes both updates, candidate manifest, and import script; the two original base archives are separate. The manifest covers ~2.81 GB; 2,491 YM vault blobs occupy ~2.52 GB. Some individual blobs exceed 100 MB. Git LFS (or reviewed external object storage) is required; never commit these large blobs as ordinary Git objects.
