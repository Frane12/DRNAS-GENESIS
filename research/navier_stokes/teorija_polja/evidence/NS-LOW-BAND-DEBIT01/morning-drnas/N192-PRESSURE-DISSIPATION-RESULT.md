# N192 pressure–dissipation crossover: terminal audit (23 Dec 2026)

Source [run 51354132854](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51354132854), pinned e70639022f88791f945bbf866567e0fb2515bb7d. Same unforced periodic analytic m1 initial data, E=.5, nu=.00265; K=63, pad=254. Dealiased adaptive RK4. Individually eligible samples only: tail_D<=.05 and tail_Z<=.01. No continuum certificate.

## Reproducible evidence
Downloaded and verified each ZIP and every entry of its SHA256SUMS:
- N192 primary artifact 17692823841 sha256 2199fd2365652ff542028c9a403e8428450c5b7083205e335fb511e8b7c6fcd2, 14 payload checks.
- N192 half artifact 17698789090 sha256 7778fd30f1cee48b671ff8c8880cb80760a9d5b309d38c170dff04825f07b5fe, 14 payload checks.
- N128 primary 17666999591 sha256 1a96e630ebf0fd0715ab03c652475edd48fd03d2119be050079d4056b857e96b.
- N128 half 17669168249 sha256 81cc1911f10f69c86bf52226765f38e2af927be03c3c7537b33772cf28c839e3.
Pair scalar and signed rows at exact matching t, exclude any rejected row (including independently signed tail failures). N128 first rejected t=1.44 Dtail=5.7202%, Ztail=.07959%; last eligible t=1.36.

## Endpoints
|Quantity|N192 primary|N192 half|
|---|---:|---:|
|last eligible t|2.0|1.6|
|termination|horizon, code 0|310 minute timeout, code 124; partial|
|step at last sample|2390|3889|
|E|.4795849874427164|.4847879906149008|
|Z|2.710356330721437|2.232634236890917|
|P|2.070486971841996|1.274030841258615|
|D|.602909340684943|.323479613319363|
|H=P-D|1.467577631157053|.950551227939252|
|P/D|3.434159718756046|3.938519736020574|
|D tail|.0212531227617187|.0130459781232522|
|Z tail|.0002608161826218|.0001090034957648|
|W=<|B|^3>|136.049706980083|81.171267876834|
|K_B|1.152638044190155|1.297899522991789|
|pressure|.953016882457454|.600007096507699|
|mixed C|-.014508176862104|-.010930011994385|
|magnitude heat|-.195701862346950|-.140641599501747|
|direction heat|-.067180934025288|-.034957587599607|
|physical sum|.675625909223112|.413477897411959|
|direct pressure + heat|.690134086085216|.424407909406344|
|record normalization|-.936179013419884|-.828877362625896|
|Eulerian physical|.675638657566261|.413472331938336|
|projected physical|.676206142696053|.413477771474172|
|signed projection defect|.000567485129792|.000005439535836|
|quadrature defect|-.000012748343149|.000005565473623|
|sampled trapezoid J+|.086833163202590|.048546283575254|

No rejected scalar sample on either N192 lane. Primary Z rises 70.8504%, W rises 156.6634%, K_B falls 38.6901%; the log decomposition is +.3141984953 for raw W^(1/3), -.8034274384 for M^(-3/2), net -.4892289431. The normalized fall is not physical damping. Direct pressure at T=2 is 3.62525 times magnitude+direction dissipation in the B-stock rate. Both heat terms are negative, but physical total still positive.

## Matched numerical comparison
N192 time comparison: 21 eligible global samples t<=1.60, 7 signed samples. Max relative errors E 7.96e-14, Z 4.42e-12, P 1.74e-11, D 2.27e-10, H 5.54e-11; max abs signed physical difference 2.43e-11, raw W relative 3.52e-12. Sampled trapezoid J+ at common 1.6: .048546283574172205 vs .04854628357525443.
N128->N192: 18 eligible scalar times t<=1.36, 4 signed times. Primary max relative Z 1.989314e-7, P 2.028157e-4, D 9.814151e-4, H 1.675203e-5, physical sum 2.140859e-4, magnitude heat 5.320690e-3, direction heat 5.301075e-3; half matches these to displayed precision. No spatial comparison past t=1.36. Agreement of 2 time steps is not a certified spatial or continuum error.

Sampled signs (exact common signed times 0,.64,1.12,1.36,1.44,1.52,1.60): H is positive in every eligible scalar sample. Physical B sum and direct pressure+heat are negative at t=0 and positive at .64 and every later signed sample; no positive-to-nonpositive transition. Full Eulerian and projected rates subtracting record normalizer have same signs. Primary additionally sampled through t=2; no downcross in any of the three quantities. No confirmed late dissipative regime. Both intervals right-censored for future handover.

## Recovery
Half latest-anchor t=1.60. Half latest-step NPZ t=1.658964409028586, step 4020; native recomputation from h via FFT weights: E=.48408131234141044, Z=2.290581068729416, D=.35789646076854364, tail_D=.014983029941427806, tail_Z=.00013405156113252792. Saved steps log extends to 4028 t=1.6625786648, but restart must use checkpoint 4020, not log tail. This checkpoint is between sampled gates and is not a signed fully audited endpoint. Retain the CSV prefix, recompute checkpoint diagnostics and do not infer continuation of sustained H counters. No repeated run launched. Planning continuation on same grid is possible if requested/needed, stop at first new rejection. All claims finite periodic numerical, no mathematical closure or spending of reserves.
