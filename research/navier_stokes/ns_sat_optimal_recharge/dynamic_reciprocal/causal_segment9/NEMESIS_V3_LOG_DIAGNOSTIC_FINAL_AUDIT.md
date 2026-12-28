# V3 frozen generic profiles: completed independent logarithmic sign diagnostics

**Both strict magnitude tests remain ABSTAIN.** This note records actual existing calculations; no new run, threshold change, or promotion. Inputs are the authoritative frozen periodic rational fields, not evolving NS histories.

Use the identities in NEMESIS_V3_EXACT_RESIDUAL_MISMATCH_PROTOCOL.md. On the smooth torus,
`V3 = ν² v`, where the direct `v_A=4⟨d Δlog r⟩`, first-IBP `v_B=−4⟨∇d·∇ρ/r⟩`, and independent double-IBP `v_C=4⟨Δd log(r/ε)⟩` agree exactly. In particular ν=0 gives structural zero, without division by ν. Form the finite rational Fourier moment expressions before any numerical evaluation. The actual tests below independently evaluate C and B, not the resource-abstained direct A grid. The analytic tail bounds and arithmetic interval errors are stored separately; actual intervals remain conditional on the explicit outward IEEE assumptions in the protocol, not arbitrary-input proof or general ℝ³ claim.

## Actual receipts

| frozen field | run/job | selected diagnostic mesh and unscaled tail budget | artifact / ZIP SHA256 | final status |
|---|---|---|---|---|
| generic_rank3_37 | 52195826734 / 161405937579 | 241×241×241 = 13,997,521; budget 16 | 18009594745 / 7da3b20751552e6130111e4e5ed57d71c3fba1feb6b3be529995f13a6b5853e2 | ABSTAIN_STRICT_V3_LOG_DIAGNOSTIC_ONLY |
| generic_rank3_52 | 52195826734 / 161405938004 | no feasible plan through diagnostic 16; no mesh | 18009968231 / a75b5bf8dad32ed25c10e0893ab1af5678d8726f292962c3355fea9ef0b14c44 | resource abstention |
| generic_rank3_52 | 52196073799 / 161406721415 | 257×225×257 = 14,861,025; separate sign-only budget 128 | 18011590755 / 274761d4f2377e220e45479c73c3440f043211ebae45cdaffb09a501831b87f8 | ABSTAIN_STRICT_V3_LOG_DIAGNOSTIC_ONLY |

All jobs succeeded technically. The strict unscaled tail requirement is still 1/32000000, corresponding to ABS/32 at ν=10⁻². Even the least expensive strict log-route plan requires 531,586,780 points for _37 and 582,989,316 for _52; exceeds unchanged 256³=16,777,216 cap. The selected diagnostic budgets cannot constitute PASS regardless of any small-ν absolute difference guard.

Both shifts are actual field evaluations, not estimates from the planned grid alone. Arithmetic intervals for C (first entry) and B (second entry), separately from continuum tails, appear in the pinned companion JSON. For _37 the exact analytic tail upper bounds (rational fractions in JSON) preview as 0.49820094593049774 and 15.833505971284628; for _52 they preview as 4.640934914804623 and 121.14186608182176. For comparison the actual unscaled arithmetic interval widths are <2.0×10⁻¹⁰ and <3.55×10⁻¹¹ for _37, <3.8×10⁻¹⁰ and <1.31×10⁻¹⁰ for _52: the analytic quadrature error dominates the rigorous continuum enclosures. Hence no inference of strict accuracy from two nearly agreeing arithmetic centers.

Since the true periodic C and B coincide and both shifts enclose that same integral, intersect their actual continuum intervals. Conservative decimal *outer* presentations of the intersection (not a fresh rounding-tight proof) are:
- generic_rank3_37: v ∈ [−104.924191315, −103.927789422], strictly negative.
- generic_rank3_52: v ∈ [1276.307824010, 1285.589693841], strictly positive.

These signs apply to V3 at all four positive tested viscosities by multiplication by positive ν² after the unscaled result, and V3=0 exactly in Euler. The original eight positive-viscosity empirical magnitude mismatches remain archived and are not relabeled; the full strict magnitude test did not pass.

## Original unresolved roster ownership

Read the immutable published roster `CORE512_EXACT_ORIGINAL_SIGN_ROSTER_1.json` at main b59aa3237b167c225f0d6ef666eb13b2db1e8b90. Coordinate index 12 = `V.density_gradient_cross` (zero-based indexing). The original masks for _37 and _52 have `.` at this coordinate for every positive viscosity and explicit `0` at ν=0, i.e. none of the eight previous empirical discrepancies is an original unresolved-sign ID. These sign diagnostics add physical sign enclosures but **change zero of the 12,574 original unresolved-set classifications; remaining 1,076 unchanged**. This prevents double counting or promotion based on empirical signs.

All artifact IDs, full parsed machine-emitted plans and intervals (including exact analytic bound strings), final SHA256 and original roster snapshot are pinned in the companion JSON. No D₃ depletion or global regularity claim.