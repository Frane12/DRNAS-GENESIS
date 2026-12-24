# N256 t=3.12 adaptive signed exchange: same-state readout

Artifact17758349099, run51536744375, exact native accepted anchor SHA 766db3f68b296e6e71e12f4a7f041beca78e1e1be6179425d9d9cba83b92cfc1, ZIP bcb994f3d955c01d4da45bdde3752d191f7dfd8fd9f5670ced77ed6befce1628, 227069076 bytes. All 17 manifest payload hashes independently verified. No integration. The full-Z convention is Z=||ω||²=9.970558151126115, E=.45711395827023615, ν=.00265. Sampled increasing product record evaluation takes N=Z; the true continuous running product maximum was not independently reconstructed from per-step data, so ell=.0003063491864533694 is conditional on N=Z, not fixed archive ell=4.985279075563057.

## Method and distinction

Initial simultaneous padded readout OOM exit137 (no numerical result). The memory-safe successful version calculates full quadratic pressure with padded338³ FFT, then folds all ±2K supported pressure-gradient modes exactly onto native256³ collocation rather than deleting high frequencies. Quadratic pressure is dealiased; all masked region integrals, higher polynomial products and divide-by-r geometric terms are *native-grid sampled quadrature*, not continuum certifications. Volume normalization uses spatial mean as in original archive. Gradient products computed componentwise from the same accepted full field, no pressure-off evolution. Qchi derived by the exact pointwise signed source rearrangement, not a second independent direct Qchi computation. No rigorous integral from a snapshot. All fields are coupled and no separate reserve spent.

## Signed readout

| region | volume fraction | Qeta | T(g²) | Qchi | pressure eta |
|---|---:|---:|---:|---:|---:|
|B|.9930897951|5.53176424596|1.83634298399|3.69542126197|.2064577980|
|C minus B|.0062649250|.03998571810|.04168971815|−.00170400005|.01841813567|
|C|.9993547201|5.57174996406|1.87803270214|3.69371726192|.22487593368|

S_B=.09458403465, S_parallel=.2726545938, S_C=.3672386285. B pressure transverse −7.40582206956 and parallel +7.61227986757 cancel largely in signed sum +.20645779801; tilt transverse +9.746455479 and parallel −9.746455479 cancel exactly before estimates. On C the pressure outside B adds +.01841813567; the pure aligned stretching +35.66464018 remains. Total eta viscosity −30.31776615; mixed amplitude-gradient term +1.227472831 is adverse, diagonal u gradient −3.794722226, omega magnitude −15.616704394, omega direction −12.133812358. Thus favorable directional exchange is an exact algebraic fact, not a universal bound, and the total amplitude diffusion still has an adverse mixed term. Reconstructed signed Qeta=Qchi+T(g²) defect at most8.2e−14 absolute.

For fixed θ=0,.25,.5,.75,1, inner sources 3.6954213,4.1645034,4.6335856,5.1026678,5.5717500 rise rather than fall. Increasing theta pays additional parallel amplitude and C-minus-B region; the mere cancellation does not improve the instantaneous upper bound. These are Q sources excluding favorable cutoff, normalization and boundary sinks, not total time derivatives. No claim of permanent closure, delayed compensation or global regularity. Existing fixed cutoff complement history is distinct from this adaptive evaluation.
