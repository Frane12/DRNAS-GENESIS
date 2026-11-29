# NS60 — experimental overlay 1.1

Pinned base: integration/full-runtime-0411 at 20594ecb145fb5af2201482b9eb1c1c54083614a. The stable runtime is unchanged. Default max_order=2 stays unchanged; max_order=3 opts into the vector Abel envelope and bounded third-order Duhamel candidates.

On a clean checkout with a complete hydrated runtime, from the repository root:

    python3 research/navier_stokes/ns60/apply.py --runtime runtime --check-only
    python3 research/navier_stokes/ns60/apply.py --runtime runtime
    python3 research/navier_stokes/ns60/test_ns60.py --core runtime/core
    python3 migration/check_navier_stokes.py -v
    python3 drnas.py --file research/navier_stokes/ns60/example.json --seconds 60

The installer checks pinned blobs and payload hash, verifies the existing release manifest, updates touched entries and repeats installation verification. Keep a backup. The updated manifest describes the experimental overlay, not an original release signature.

Vector Abel majorants group each complex Fourier vector in six real dimensions and use the triangle inequality on consecutive exponential differences, which are nonnegative at nonnegative time. Prefix norms and final integrals are rounded upward with exact rational arithmetic. The third correction is D(C(c,c)+C(w,d)+C(d,w)), with partial candidates as well. The auditor reconstructs the reference and directly computes the entire C(W,W)-HW defect; no Fourier modes are discarded. The pair budget is bounded.

Direct regression on locally reproduced, hash-checked NS modules plus NS60:
- j=16, legacy upper bound: 929629 ppm.
- j=16, new upper bound: 658563 ppm; second order selected.
- j=15, best vector second-order bound: 1189900 ppm; insufficient, short third-order trial budget exhausted.
- Small three-axis test: explicit full third correction, 282 reference terms, 12 ppm; auditor accepted.
- Forged ratio, wrong order/variant and unsupported coefficient rejected.

Full installer, dispatcher, NHC and CI execution on the complete runtime remain pending. Scope is sufficient regularity certificates for specified periodic unforced finite-mode initial data, not a general solution of 3D Navier–Stokes.
