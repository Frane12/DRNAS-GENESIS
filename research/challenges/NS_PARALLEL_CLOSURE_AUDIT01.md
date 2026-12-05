# PARALLEL CLOSURE AUDIT01 — independent conditional scalar budget

Research only. The audit evaluates the monotone cubic scalar comparison `y' <= A*y+B+C*y^3` with positive coefficients. For a finite cap Y and starting upper bound y0, a downward-rounded right Riemann sum of `1/(A*y+B+C*y^3)` strictly exceeding the slab duration is sufficient to bound the comparison on that slab, conditional on the inherited PDE inequality and the actual starting error being at most y0. The left sum is an upper enclosure of the scalar integral; an insufficient scalar budget does not imply a PDE singularity. For a change of weight k to j, `y_j <= max(1,j^2/k^2)*y_k` by nonnegativity. This is not a continuous error chain: the slabs are disjoint, and the actual starting errors are UNKNOWN.

## Independent integration preflight, 2026-12-04

Pinned source run 47071326083 (STABILITY45); original audit run 47086579352, 3/3 jobs successful. Downloaded all three source ZIPs and all three output ZIPs; SHA256 matched GitHub artifact metadata and CRC checks passed. Independently recomputed the 256- and 2048-panel rational lower/upper integral enclosures for all four archived comparison rows and the strict positive-start budget on the late slab. Early and middle fixed-H1 comparisons and late fixed-H1 comparison are too weak. The late strict-endpoint comparison over [29/10,3] accepts a starting **upper-bound budget** 2221498411/8192000000 with lower crossing time approximately 0.1023748568 > 0.1. This is not a measured starting error or verified transition.

| Slab | Source artifact ID | Audit artifact ID |
|---|---:|---:|
| early | 15701402729 | 15708636622 |
| middle | 15701417879 | 15709322175 |
| late | 15701193986 | 15709755578 |

Source and output archive IDs identify immutable evidence; the independent replay checked matching embedded source hashes, not the original Fourier fields or inherited PDE lemmas. This documentation records the audit and triggers the existing shared regression on the integration branch. The original workflow is preserved byte for byte. No runtime, registry, NHC, NEMESIS, scheduler or proof-memory modification. Actual R3 entry and universal regularity remain UNKNOWN. Fresh dedicated and shared CI on the integration head are required before merging.
