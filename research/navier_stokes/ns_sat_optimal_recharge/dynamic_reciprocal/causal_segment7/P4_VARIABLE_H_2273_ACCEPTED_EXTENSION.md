# P4 — accepted separate variable-(h) extension from the immutable 2273-row fixed-grid prefix

## Status

**Accepted separate step, not an additional fixed-grid row.** The original fixed-grid certificate remains (t=2273/10000=0.2273), 73 centers and 2,273 signed fixed-grid microintervals. A tagged exact step (h=1/40000) succeeds under the SAME guard, carried errors, local increment budget, residual degree and arithmetic, extending the periodic-continuum validation to (t=9093/40000=0.227325). This does not certify a new original fixed-grid row or a signed Bessel audit for the tagged interval. It is not a result on \(\mathbb R^3\), and global regularity remains open.

## Immutable provenance

* Original accepted prefix artifact 18004236127 (native run 52175443874), SHA256 `eb9c9ff2134c40bcb243b0ad1432c14147af80896ba4898ae253163d7f27f0f4`.
* Original prefix canonical payload `182c90966c04b143e10f21c9169d5d25dac304a998130c9a6ff671a8cbe4a54d`, center `66f230a645fd7abd1b18614d5a8a6fe5934ba25b4b5643845b348509ce22bfd1`, (E=217885629/125000000000000), (X=12491046163/200000000000000).
* Original fixed-step STOP: run [52181044648](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52181044648), artifact 18007061144, SHA256 `f5ae634c3f64fe948a588d8bd17396feb7789cc78ec1262300d70f4d978d1fff`. No new centers or accepted rows; stop archived in `1ddeb7277d4d827c17319951c00578429a793ed4`, retained intact.
* New separate validator source/workflow `b72b379454f5f3885a0b56116c70c558fa97b44a`, run [52188753724](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52188753724), job 161383223138. It loaded the immutable original prefix directly through the unchanged checkpoint loader, checked parent canonical payload and moment metadata, built full exact degree-4 retained heat-tail polynomial once, then tested dyadic steps. The script asserts the original JSON is unchanged after acceptance.
* New [artifact 18009003004](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52188753724/artifacts/18009003004), `p4-variable-h-extension-2273-proof-and-state.zip`, 4,988,314 bytes, SHA256 `03dc047d5240c59f0abad48931ad0266bdebfe635fd8eb4593f0a5bc0903d223`, contains `extension-proof.json` and `extension-state.json`. Digest verified from both GitHub artifact metadata and upload log. Exact numerical details below are from the successful native job log and immutable code, not an independent replay of the full 36-minute residual calculation.

## Signed guard diagnosis

The same guard is (1/16000-1/10^9=62499/10^9), same local increment budget (1/10^6), degree four, threshold (1/10^9). Old exact headroom (8753837/200000000000000). The validator cross-checks each attempt against original `advance_tail` for one microinterval with the actual step. It separately checks denominator, increment budget, guard, reconstructed endpoint, recenter jump and final rounded X. Both rejected attempts fail the guard **before** recentering; their denominator and local increment budget pass.

| h | X before jump | X before jump minus guard | gate |
|---|---|---|---|
| 1/10000 | 12522747777/200000000000000 | +22947777/200000000000000 | reject |
| 1/20000 | 62534367563/1000000000000000 | +35367563/1000000000000000 | reject |
| 1/40000 | 15623692483/250000000000000 | -1057517/250000000000000 | accept candidate; full post-jump gate passes |

The accepted recenter keeps all 13,336 modes at (K=20), unretained zero and both tail squares zero; reported jump bounds (J_0=1/250000000000), (J_1=47/1000000000000) plus the exact heat-tail remainder. Both combined jumps satisfy the actual step-scaled rate. Exact post-jump carried bounds (E=435909203/250000000000000), (X=62494816933/1000000000000000) satisfy the unchanged guard; remaining headroom is (4183067/1000000000000000). No error is reset or global budget enlarged.

## Terminal extension pin and limits

* Time (9093/40000); local step (1/40000).
* New center hash `ba39c1796aba787e3272a964b2e3b439e79733cefb46490ee60fac53d90fa598`.
* New tagged canonical payload `2b886a06f785ffcc42bfc88a90e4609988ec1e4091465c67eefb2ee00471b2e8`.
* Schema `drnas-variable-h-single-extension-state-v1`; references original immutable count and prefix. It is deliberately incompatible with the fixed grid loader as a new original row.
* Source validates a single interval only. No new continuation has been launched. A next step would require a separately audited variable-step loader and a fresh exact residual from this tagged center, carrying the full post-jump bounds. The small remaining headroom makes another large run poor value; no assurance that any positive next step is admitted. Separate signed export of the new fractional interval is also required before adding it to any signed cumulative statistic.
* Scope: periodic exact continuum validation, not a proof of global regularity. Existing original signed audit through 2,273 fixed-grid intervals remains unchanged; reserve ¾D₃ untouched.
