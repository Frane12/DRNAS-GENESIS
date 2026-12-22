# LOCAL–GLOBAL-MISMATCH28

Exact validation of the user-supplied GEOMETRIC-MISMATCH27 definitions (no separate 27 data assumed), one conditional joint continuation budget and a compact smooth ℝ³ obstruction. No new DNS.

Replay uses the actual initial and t≈2 Fourier fields from [GEOMETRY02 run 50482286837](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/50482286837), artifacts 17308616561 (128³) and 17314470683 (192³), seed17 and ν=.005. Archive SHA-256 and member CRCs are verified. Final fields are read at common 256³, with true occupied axis cutoff 42 and 63 and 256>4K for unaliased quadratic Fourier convolutions. Cutoff projection uses the [original strict componentwise mask](https://github.com/Frane12/DRNAS-GENESIS/blob/b8f455b22f2ebb8ab62d17f66ad097f6a79b5162/research/navier_stokes/teorija_polja/evidence/ADVERSARIAL-REFINEMENT/refine.py#L14). Initial fields use native readout; their true support reaches only 7.

Compute N=−Leray(u·∇u), c=Z/E, m=−Δu−cu−N/(2ν); use true untruncated frozen RHS and an independently restricted original Fourier-cutoff tangent. Check N orthogonal to u, the N–Laplacian pairing against archived production, and the completed square against c′. Also compute the original local mismatch ℓ=∇α₊−ξ(ξ·∇p)/(2ν), using the unprojected Poisson pressure and zeros on inactive alignments, weighted by |ω|²α₊ exactly as in #509. Local clipping is not band limited; its quadrature is sampled. All numerical quantities are periodic volume averages, not whole-space measurements.

| t≈2 | 128³ trajectory | 192³ trajectory |
|---|---:|---:|
| ||m||² full frozen | 214123.76 | 210037.06 |
| ||m||² Fourier cutoff | 208563.84 | 209359.03 |
| c′ (same for both tangents, in each column) | −1.3581943 | −1.0191636 |
| Weighted local ||ℓ||² | 14099850.03 | 13982098.46 |
| Weighted local transverse squared component | 482083.10 | 496642.33 |

The full/projected nonlinear injection and mismatch removal change together and leave c′ unchanged. The local pressure term does not share this projection cancellation or this norm. A four-snapshot co-movement cannot establish temporal or universal matching.

The scalar histories (201 samples each) permit the **net** global source S_g=P−ν(D−2Z²/E), not separate time integrals of m and ℓ. Integrating S_g/Z reproduces log(c/c₀) with max sampled defects ≈1.67×10⁻⁴. Initial H<0 and c′=+.1319907; the 128/192 traces have 87/89 saved H≤0,S_g>0 samples. c is 11.5881 initially and 81.5358 / 81.8037 terminally: a normalized scale can rise even whilst global enstrophy is falling. These are counts at saved samples, not verified measures of sign intervals.

The analytic note proves a conditional budget for K*+√c and exhibits true smooth compact initial data where local/global mismatch ratio diverges, **also with H>0**. It does not refute a signed space-time bound with per-full-data constants and does not prove regularity. Existing CORE/NEMESIS tests from #509 are not reused as a claim about this new compact witness: it is mathematical and has independent exact symbolic/rational controls.

```sh
python replay.py --zip G128=/path/to/17308616561.zip --zip G192=/path/to/17314470683.zip
python check_mismatch28.py
```
