# Spectral-records manuscript: targeted audit, 16 December 2026

Scope: review of the unrefereed v1.0 manuscript and selected archived tables; no claim of independent peer review, full continuum certification, or global regularity. No original release files modified.

## Lemma 5: notation clarification, not a mathematical erratum
The PDF's typeset inequality and LaTeX source both read
`J_2(sqrt(8))^2 > (0.45)^2 = 81/400`, not `> 0.452`. The latter is an erroneous plain-text extraction of a superscript. Source `research/navier_stokes/spectral-records/DRNAS_Spectral_Transfer.tex` (blob 2c3b7d7150541e39d48176bc68e4179eefa9beb5) and `late.py` (blob 3ad90926176ef321357095f418b13a71a9f99e25) agree. In a future typesetting revision use explicit parentheses or 81/400.

Recomputed using Python Fraction and alternating sums through indices 12 and 13:
- T1 = 0.00287398180750513...; T2 = 0.0891020607736944...; T3 = 0.0363743958625515...; all specified rational intervals pass.
- J2(sqrt(8)) squared = 0.22994718157142646...; rational lower endpoint exceeds 81/400.
- Conservative tail bound (1-2(9/20)^2)/5 = 119/1000 < 12/100.
- Maximizer knot lower bound (8/5)(89/1000) = 0.1424 > 0.14.
- Sharp constant 81*pi^2/32 = 24.982436140257438; ramp epsilon=1/4 constant = 22.161057834171068.

## Direct read of archived CSV tables
Recomputed maxima and counts from six repository CSV files (not a rerun of the simulations).
| File | Rows | Recomputed check |
| --- | ---: | --- |
| data/late.csv | 62 | min M/m 0.14256329725053826; max gain-band difference 4.613531778829838e-13 |
| data/late_viscous.csv | 112 | 70 completed; max weighted residual 6.317169010117141e-14; narrow-band transfer zero in completed records |
| data/viscous.csv | 114 | max ordinary residual 1.1469047933587717e-11; weighted 1.137911986859308e-11 |
| data/space.csv | 16 | max normalized divergence 4.650268670509384e-17 |
| periodic/records.csv | 45 | max net residual 5.1122469105213675e-9; minimum reported lower-bound ratio 2.4447944053354185 |
| periodic/weighted.csv | 45 | max weighted residual and decomposition discrepancy 1.9328356082315423e-8 |

These are floating-point archived consistency checks; no interval error bound on continuum dynamics. The full verify.py suite was inspected but not executed in this audit.

## Release integrity
The supplied PDF copy hashed to d3ff250daa091fc667b50c5e11d35ddbcdcfe013d8dd1d470832eae455ac9aaa, whereas the repository SHA256SUMS lists 90f0fd0a81a97d27aacc080f6b70c65f522d18256458bbc31e3d1ae35c5cdb17 for DRNAS_Spectral_Transfer.pdf. Different bytes/builds; this alone does not establish a mathematical discrepancy. Before circulation use the release copy and run sha256sum -c SHA256SUMS. The existing release is unchanged.

## Related research and limits
- 20a2d2e957a63e3e170fb1e4240473da946f9f4d: P0 spectral escape and signed dissipative record clock. Complementary necessary low-frequency escape result under an infinite-record hypothesis; not a proof of a uniform transfer deficit.
- bd6f6f0f0880c331e69249ee79d7b210d042ef66: helical regression credit; exact signed identity, no uniform positive credit established.
- 47fa171c825760bf609e90dcde66584a4e0f9d37: IRS-05 exact spectral diagnostic audit; does not resolve UNKNOWN.

Keep Theorem 1's statement: smooth through the target record, not necessarily global smoothness. The 7/24 cubic diagnostic and the present ramp gain M_n are different observables; their constants must not be identified. No proof of a strict deficit on an infinite subsequence of one fixed trajectory is supplied. Review the localization stability proof and spectral estimates independently before submission; do not describe the archived tests as new full-space DNS or peer review.
