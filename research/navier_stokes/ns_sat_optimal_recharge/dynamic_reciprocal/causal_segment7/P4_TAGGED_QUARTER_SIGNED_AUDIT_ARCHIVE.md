# P4 — exact signed audit of the accepted tagged quarter interval

**PASS, periodic exact continuum only.** Original 2,273 fixed-grid intervals remain unchanged. The separate physical slab is \([2273/10000,9093/40000]\), with true local width \(1/40000\). It is a separately tagged signed interval, NOT fixed-grid row 2274.

* Original immutable accepted checkpoint artifact 18004236127 SHA256 `eb9c9ff2134c40bcb243b0ad1432c14147af80896ba4898ae253163d7f27f0f4`, payload `182c90966c04b143e10f21c9169d5d25dac304a998130c9a6ff671a8cbe4a54d`.
* Original signed 2273 artifact 18004013451 SHA256 `5d9aa2507613abc0c1d490af7b5705abe9357bef1e8d4fad88f06082343eef82`, fixed terminal hash `91d5bbf7cc37b156a0bef22fef68a9b5c46ea70e955779236cc3b2570a4a230f`.
* Accepted variable-h native proof/state artifact 18009003004 SHA256 `03dc047d5240c59f0abad48931ad0266bdebfe635fd8eb4593f0a5bc0903d223`, tagged state payload `2b886a06f785ffcc42bfc88a90e4609988ec1e4091465c67eefb2ee00471b2e8`. Fixed-step and half-step guard rejections, actual quarter acceptance and full carried E/X described in `d1cd1532794df4fdfdbdb490ed6590ec972a286a` and remain preserved.
* The first artifact-only signed audit, run [52195877853](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52195877853) source `31f02bcde6f640343b8eccbab43485995a51e738`, passed the exact prior row hashes, fresh H23 and signed reducer arithmetic, but failed final JSON serialization of a Fraction inside a tuple. **No artifact was admitted from that run.** Repair `bc682bd76971c70086d78129d1e66db3712a4e3d` modifies only tuple serialization and a workflow comment. No mathematical expression, parameter, threshold, or physical field changed.
* Actual successful artifact-only run [52196017252](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52196017252), job 161406542163, all three ZIP SHA pins verified. [Immutable exact output artifact](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52196017252/artifacts/18010013262), ID 18010013262 SHA256 `12a86acf9ec606d84d4282eb078b29c7042932a81bbbf4fdd016ea79b71f0092`, file `p4_tagged_quarter_signed_audit.json` (148,167 bytes zipped), canonical audit payload `bcb8b013a902dedbaeb31d685f384a1912e37303d0a0728e90019d8ab96210ed`. Digest was confirmed against upload log and API metadata. Exact directed rational intervals and dependency data are stored in the artifact.

## Audit chain

The tagged validator checks both saved canonical checkpoint payloads, the unchanged common params, both exact Fourier-center hashes, the tagged accepted proof record, the 73 prior segment proof hashes and each of the 2,273 old dependency row hashes and parent links. It checks all old Q and dynamic H23 row ownership and time endpoints. All three native attempts and the two earlier guard rejections are verified. No old artifact or row is overwritten, compressed into a fake step, or relabelled.

It replays only the exact H1 recurrence on the true fractional h and verifies identical pre/post E, X, guard, local increment and jump inequalities. H2/H3 barriers start at the genuine prior dynamic terminal bounds. The exact finite-time or strict stationary inequality, actual support, heat-tail remainder, recenter jump carry and signed moment/Gram source enclosure are proved for this interval. There is NO new convolution or PDE advance. Q/WJ/Bessel and weighted common Fourier transfer all use the same tagged dependency and h. Both K thresholds are alternative owners, not summed. J_E/A is kept on the prior left-hand cost side. Physical ¾D3 is not spent.

## Actual strict results

* H2 within radius 0.0085099008921, H3 within radius 2.2316251161149; post-jump H2 0.00850990465211, H3 2.23162541691491 (decimal previews, exact artifact).
* Gamma, G, V, P, GA, ellP, n and nu_c_3_minus_gamma all strictly positive; Gamma preview interval [190.35108209611835, 543.6621942088809].
* Both K gates active; entire tagged slab a true record by genuinely positive Z' and full positive prior history. Q logarithmic derivative, W and WJ all positive; constant-free Bessel fast0 margin strictly positive.
* Separate signed increment \(\int n/X\,dt\) preview [0.00002267945947, 0.00002320496248]. Prefix plus tagged interval [0.13546510320860, 0.13631256422852]. WJ prefix plus tagged [0.17314921613534, 0.17539658545838]. These are the display of exact rational enclosure, not independently rounded new bounds.

Actual successful log token:
```
bcb8b013a902dedbaeb31d685f384a1912e37303d0a0728e90019d8ab96210ed 2273/10000 9093/40000 fixed_grid_rows_unchanged 2273 signed {'G': 'positive', 'V': 'positive', 'P': 'positive', 'GA': 'positive', 'ellP': 'positive', 'Gamma': 'positive', 'n': 'positive', 'nu_c_3_minus_gamma': 'positive'} gates {'1/2': 'active', '1': 'active'} Q_WJ_Bessel {'logQsign': 'positive', 'Zprime_sign': 'positive', 'Wsign': 'positive', 'WJ_sign': 'positive', 'record': 'all'} bessel_fast0 positive
```

Full displayed integral preview, exact fractions in artifact:
```json
{
  "signed_n_over_X_add": [
    0.00002267945947,
    0.00002320496248
  ],
  "signed_n_over_X_combined": [
    0.1354651032086,
    0.13631256422852
  ],
  "QWJ": {
    "integral_logQ_direct": [
      0.17352622218128,
      0.17580653739748
    ],
    "integral_logQ": [
      0.17352622218128,
      0.17580653739748
    ],
    "integral_WJ_ds": [
      0.17314921613534,
      0.17539658545838
    ],
    "energy_clock_direct": [
      1.99841795799937,
      1.99850477443138
    ],
    "energy_clock": [
      1.99841795799937,
      1.99850477443138
    ],
    "record_cost": [
      1.02332501260137,
      1.02373294626941
    ],
    "integral_JE_cost": [
      0.0002393941923,
      0.00026576825455
    ],
    "integral_logUQ": [
      0.17288371497104,
      0.17515692417615
    ],
    "logQ_positive_variation": [
      0.17352622218128,
      0.17580653739748
    ],
    "logQ_negative_magnitude": [
      0,
      0
    ],
    "WJ_positive_variation": [
      0.17314921613534,
      0.17539658545838
    ],
    "WJ_negative_magnitude": [
      0,
      0
    ]
  }
}
```

## Limits

The original 2,273 fixed-grid signed history is intact and the separate tagged fractional interval now has its own exact signed certificate, through \(0.227325\). No fixed-grid row 2274, no assertion of \(W_s\) or \(WJ_s\) where higher signed derivatives are absent; their unsupported derivative statuses are explicitly retained in the artifact. No more large evolution has been started, and no global regularity claim. This finite periodic certificate does not resolve the continuous joint critical remainder on \(\mathbb R^3\).
