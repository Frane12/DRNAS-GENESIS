# H12 FOCUS47 — targeted residual reduction
14 December 2026. Research only; H12 seed 417150, K=6, ν=1/200, amplitude 2/25, T=50/9, h=25/576 unchanged. No error resets. T³ only; R³ and H12 full donor scores OPEN.

## Prior evidence
The parallel [SELF45 research note](https://github.com/Frane12/DRNAS-GENESIS/blob/c3e88bca205c0c3c7b9591c45c0d557815d2e33b/research/navier_stokes/teorija_polja/evidence/RAW-H12-SELF45/README.md) reports negative Z' through 46.3203125/128 and H1 comparison through 47.0390625/128. This is a separate branch's reported result, with inherited mathematical premises and independent review still needed. It exceeds the previous local SELF46 result. Do not equate any prefix with full H12.

## Independent local scalar test
On the same verified early SELF45 rows (3200 modes), use the new projected cubic bound C_P=√(4(22/7)^2/135) and k(R)=min(old shift,27(C_P R)^4/(256ν³)+ν).
For e=u-v, a=||e||, b=||grad e||, W_lambda=√(b²+lambda a²):
(W_lambda²)'/2 <= B b²+A a²+sqrt(r1²+lambda r0²) W_lambda,
B=ell+k(R)-lambda ν, A=m+lambda g, whenever b<R.
Since b²>=a², the linear rate is at most max(B,(B+A)/(1+lambda)).
An optional tangent uses D²>=2L b²-L²a² with the remaining H2 dissipation. Fixed lambda=16,64,256,1024,4096 carried without reset. Every accepted route has a strict bootstrap cap. The weighted route did not improve the archived-reference comparison.

16 substeps, local rational outward arithmetic, exact exponential integral upper enclosure. Both the unweighted and weighted runs reached error prefix 749/16=46.8125 and negative Z' prefix 739/16=46.1875, stopping at (47,14). No weighted route selected. This is not a new record against SELF45 refined and not an independent replay of full PDE residuals.

## Counterfactual sensitivity (not a certificate)
Only for diagnostic purposes, scale all residual modal envelopes by q in cells 35..46 with other archived reference data fixed: r0,r1 and residual pairing bound multiply by q; quadratic dual costs multiply by q².
|q|error prefix|negative Z' prefix|
|---:|---:|---:|
|1|749/16|739/16|
|3/4|773/16|763/16|
|1/2|50|395/8|
No assertion that these residual decreases have actually been achieved. Local code/trace files exist in the research session; this note does not reproduce those complete files.

## Actual CI campaign
[FOCUS47 code](https://github.com/Frane12/DRNAS-GENESIS/blob/research/core-h12-focus47-20261214/research/navier_stokes/teorija_polja/evidence/RAW-H12-FOCUS47/focus47.py). Rank omitted conjugate pairs by sum of squared grad-residual envelopes in cells 35–46 on the original early3200 reference; recompute full references and all residual outputs from the original initial field, with 3840/4096 modes activated at cell 1 and 4096 at cell 35. Fixed 16 scalar substeps; retain SELF45 projected comparison, no reset, no changed donor criterion. First run [49249162653](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49249162653) failed during setup because the conjugate-field kernel was enabled before a general convolution control. Reordered controls before enabling it; [corrected run 49249283688](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49249283688) launched, outcomes pending. Do not count execution as a certificate. No new blind benchmark. Frozen 2/12; complete targeted 6/12 unchanged.
