# Interval moment bridge — 11 Dec 2026

Same unforced three-Gaussian initial datum on R3, A=1/5, nu=2/25, kappa=1/2. For the first source B(p0,p0), use radial cell weight integral r^(j+3) dr because the interval evaluator returns |Bhat|/r; add complete high-frequency tail min over analytic moments k>j of K^(j-k) chi^k. Inherited signed Gaussian identity and IEEE754 outward interval implementation remain subject to independent review. Exact binary rational conversion of each upper enclosure.

Executed 32x32x64 and 64x64x128 grids for panels [0,.2] and [1.4,1.6], K=4. Coarse grid improves none of the five tested moments j=-1,0,1,2,3. Fine grid improves chi^-1 on both panels (10.64%,20.97%), chi^0 on late panel (9.84%), but no higher moments. In p2 replay, take minimum with old bounds only on time steps wholly contained in a covered panel. Gaussian-specific history decay applies only to original analytic Gaussian pair envelopes, not interval bounds. Reference and error history unchanged. This propagates tighter first-source bounds through full norm residual recurrence; it does not directly enclose signed higher-order convolution.

Four matched local rational replays, target 2.4:
- h=.02: old and new both reach 1.90; X=.13994037794108 vs .13372368256062, 4.4424% improvement.
- h=.01: old and new both reach 1.93; X=.15598431074974 vs .1423408596007, 8.7467% improvement.
- All 576 accepted rows independently pass rational scalar audit with 12 log terms.

No extension of best horizon, native Core, new DNS, or independent PDE premise verification. No main/runtime/workflow change. Reproduction archive DRNAS_interval_moment_bridge.zip SHA256 c3ce83d16cfd750f1c473c30a68a33ede053989747515fd493e7c1d23e9f88a6, CRC pass; includes scripts, JSON and audit, not uploaded as binary to repo. Next improve chi^1 and chi^2 with adaptive quadrature and tails, extend useful interval panels. Universal R3 UNKNOWN.