# Provenance inventory and completion of N224 signed field reconstruction
24 December 2026. **Read-only; no new trajectory and no reconstruction of a field from scalar metadata.**

## Actual recoverable native inputs and no duplicates
Native accepted N224 continuation run 51632873032:
- primary artifact 17788715475, h=4.5e−5
- half artifact 17789431338, h=2.25e−5.
Both use exact original anchor SHA 64be688da15e7b5a0196d9a302a01e34a6c4062e2cd0efff77efd3de6b0c7580.

Each lane contains 9 actual saved fields (all resolved according to the numerical stage/endpoint guard). Completed signed source run 51639775981 contains three per lane: primary artifact 17791083338, half artifact 17789818596. Earlier full-stock reconstruction run 51637285352 contains all 9 per lane (primary 17788198789, half 17790255885). The new workflow first verifies these artifact IDs, names and parent runs; then recomputes/checks every native checkpoint SHA against paired metadata and both prior audits. Exactly the three previously fully signed hashes (anchor/mid/gate) are excluded. Remaining six per lane are partitioned into two disjoint batches of three. Expected common accepted times, subject to runtime hash verification: .06855, .06945, .07035, .07215, .07305, .07395. The excluded times .06765, .07125, .074175 are not reprocessed. No new DNS or duplicate source audit.

Every new sample includes signed full PDE H′, F0′, Gram, joint gradient and centroid rates, actual material pressure and transport commutator, separate convective gradient compression, mixed viscosity and independent tangent residuals. The optional strain-square gradient/centroid source split is included on the new fields; it was not present in the three older completed full-source outputs, and those three are not rerun. Earlier all-field stock decompositions remain. Finite saved samples are not a full time integral certificate: observed negative terms/episodes will be reported as sampled signs, not assumed monotonically between snapshots.

## Old 21 metadata records: native payload limitations
The full non-truncated repository tree at 7ce218ff921cb094411c40ff4a0a42809ab347df (before this workflow) was checked for causal_segment6/7 archive NPZ/ZIP/payloads. The exact accepted_N192_N224_manifests.json has 21 metadata rows, 19 distinct original native hashes. Four distinct native source payloads are present as lossless compact Hermitian archives:
- N192 t=.06045 (segment6);
- N192 t=.06723 primary and half gate (segment7);
- N224 t=.06765 (segment7), the same anchor used by the current continuation.

The other 17 metadata entries represent 15 distinct missing native hashes. Their scalar and full-mixed JSON diagnostics are available; those do not determine the Fourier states. The full current repository archive and recent Actions artifact inventory were searched for corresponding native data. Older separate rank3-N192 artifacts exist without verified hash equivalence to these missing causal snapshots; do not silently substitute them. The recent continuation's N224 verified-common-anchor artifact is another copy of a current parent checkpoint, not a missing old state. No additional matching native payload was located in the examined sources. Original exact hash/metadata inventory is archived in old-native-source-inventory.json. This is a provenance limitation, not a physical event. Resume only if the corresponding original native field is actually recovered; no unverified regeneration or interpolation.

All previous rigorous closed sectors and the single physical dissipation accounting remain unchanged; this workflow is numerical read-only reconstruction, not a universal O(1+L²) proof.