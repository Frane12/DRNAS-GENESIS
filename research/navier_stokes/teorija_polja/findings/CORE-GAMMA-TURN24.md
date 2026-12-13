# GAMMA-TURN24 — exact rational unique local turning point
13 December 2026. Finite, unforced, normalized periodic 3D Fourier–Galerkin model only. Follow-up to GAMMA-INTERVAL23. General R³ regularity OPEN.

## Criterion
For B>0, q=F/B, use the full projected nonlinear NSE and the INTERVAL23 bound |q''''|<=Q4 on [0,h]. Taylor gives q'(s) in q'(0)+s q''(0)+s² q'''(0)/2 ± Q4 s³/6 and q''(s)<=q''(0)+max(0,q'''(0))h+Q4 h²/2. Strictly negative upper curvature and opposite strict endpoint signs give a unique zero of q' and a strict maximum on the certified interval. Dynamic gamma and threshold are not frozen. No future numerical trajectory used to certify signs.

## Executed case
124 nonzero Fourier modes, |k_i|<=2; K=2, V=I, W=clip((|k|²−4)/12,0,1). Initial odd imaginary Fourier coefficients i*v(k)/8, pairs in candidate.json, E0=119/64. Candidate from float search seed 20261213 index 50, then exact rational verification. At fixed initial field q'(0;nu)=a-d*nu with d>0. Critical nu0=119/15744, q'(0;nu0)=0, q''(0;nu0)=-552408209/9217797120. For each tested h choose nu=nu0+q''(0;nu0)*h/(2*d). This intentionally constructs a near-turn witness, not a forecast of an independent initial condition. Each h has different nu. The h=.001 and .0001 tests do not meet the strict curvature criterion. The h=.00001 test passes:
- nu=307194167423129/40651259904000000, q'(0)≈2.99642204e-7, q''(0)≈-.05992842314, q'''(0)≈-.20882292825.
- Bmin≈1.85933396917, Q4≈1.73976356117e7. Whole-window curvature in [-.060800394,-.059058541]; endpoint rate upper≈-2.96752863e-7.
- Exact bracket (3351371/671088640000, 1803611585394809/360287970189639680000), width≈1.2095824826355294e-8. Simpler outward bracket (4.9939e-6,5.0061e-6), verified separately: left rate lower≈1.92194593e-12, right rate upper≈-4.31283397e-12. Strict signs and all decisions in exact rational arithmetic; decimal displays approximate.

## Reproduction
python turn24.py; uses parent interval23.py (included locally, in sibling CORE-GAMMA-INTERVAL23 in repo), candidate.json. Optional local search.py reproduces float candidate selection (NumPy). turn24_results.json SHA256 925f506761b3ea219484684487c16358aa78a376834bb662d1d12c3157c84312. Script Git blob bbff9e7bbb3e7ddcf37ed60a5c62c22191bb0c84; candidate blob 5cc41f7c459e365b2528dc6e7aca6a8198b57c85; parent blob 4461a10695b371f5adcb5688fcce353dee63cd99.

## Limits and next step
No new native Core run, continuum DNS or interval error control for modes outside the cube. One selected witness, not arbitrary fields, no proof-memory admission. Need residual-driven state propagation for an earlier initial condition and resolution-uniform tail bounds before any continuum/R³ extrapolation. Local cumulative PDF 427 pages, base 425 pages preserved (all text identical, three sampled renders identical, both new pages visually inspected). PDF SHA256 eceb46db95b335d77e7c2c6011ebe0d9fe389c2ebf8484dfe84b1bee927850b2. Binary not uploaded to GitHub; local successor not a merge of all parallel PDFs.
