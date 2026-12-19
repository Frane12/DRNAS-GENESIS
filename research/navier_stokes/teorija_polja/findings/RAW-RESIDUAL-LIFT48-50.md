# RESIDUAL-LIFT48–50 — signed forward correction and the full-output obstruction
14 Dec 2026. Research only; H12 full certificate and R³ regularity OPEN.

## Exact mechanism
Let A=-Δ, N the projected quadratic NS nonlinearity, f(v)=v_t+νAv-N(v). For a solenoidal correction w, put d=w_t+νAw-DN(v)[w]+f(v). Then f(v+w)=d-N(w), exactly. The exact forced linearized solve w_t+νAw=DN(v)[w]-f(v) leaves only -N(w). Repeat on V=v+w; the next exact linearized correction z leaves -N(z). For an approximate polynomial or projected solve the full defect d must be retained, including all modes outside the correction support. No claim of unconditional convergence of this Newton-type iteration.

For a heat-only correction q_t+νAq=F_out, F_out=P_out N(V) outside the current support, f(V+q)=f(V)+F_out-DN(V)[q]-N(q). The residual outside the original support cancels at the source, but new cross interactions need not decrease the norm.

## Executed independent periodic Galerkin tests
Frozen H12 initial data reproduced by exact rational lattice rounding, seed 417150, K=6, five pairs, amplitude 2/25, ν=1/200. SHA-256 of sorted integer coefficient pairs: 1519b11ea71239940b371530d73e72601a846a18bf633481e99b7b9d30598198, matching SELF46. Fixed independent reference cube max|k_i|≤6 (2196 nonzero modes), not the identical 3200-mode SELF45 polynomial. Full retained Galerkin spaces n=24 (3374 modes) and n=30 (6858 modes); strict 3|k_i|<n. Corrections use the larger retained space, without hidden solution u; full retained nonlinear NS trajectory is validation only. No equal-cost comparison with an enriched nonlinear reference.

Single lift: n24 dt=.01 and .005, n30 dt=.01, T=.2. At n30 endpoint t=.2, L2 error .009836348783509231→.000016162056965163478; gradient error .08634258639948049→.0001418836974185783. Sampled time integral of the actual Hermite path H1 residual .09026811852741107→.000145334625393912. Max composition identity defect 4.54342e-17. These improvements are inside the retained space. Spatial and time variation recorded, not certified continuum convergence.

Long single lift n30 dt=.02 T=2 also executed. Double lift n30 dt=.04 T=2 executed; attempted dt=.02 timed out, no result. Double lift endpoint t=2:
|quantity|base|one lift|two lifts|
|---|---:|---:|---:|
|L2 error|.04054517000549186|.0038216839599154503|.000013227922711094846|
|grad error|.34252078581986306|.0322619531032735|.00012272991206353778|
|sampled integral H1 residual|.5713407953632719|.042550273076073855|.00014698903222566215|
|Q=P−νJ|−.12226853108279775|−.12608176442259986|−.12456426891212102|

Validation full retained Q=-.1245593972008485. Max Hermite composition defects 4.49e-17, 4.67e-17. No independent long double-lift convergence test.

## Essential full-output negative control
Zero-padding n=38 represents all quadratic output modes through |k|∞=18 from the retained support |k|∞≤9; all L2 matches inside original support to <5.1e-17. At t=2 the full H1 residual is .2127134182149089→.18280789249254026→.17649113196648336. After the second lift inside=.0003227188308397203 and outside=.17649083691616085. Thus full endpoint residual improves only 17.03%, not 2791x (the latter is finite-dimensional gradient error improvement). At t=1 full H1 residual .3795161453477002→.3000482499507576→.2982069446805053. These are endpoint diagnostics, not continuous bounds.

Heat-only tail lift, same n30 dt=.04 T=2: forced linear heat integration on |k|∞≤18 with exact exponential weights for linearly interpolated source, all output modes through |k|∞=36 represented on 74³ padded mesh. Full H1 residual t=1: .2982069446805053→.26573431043561174 (10.89% decrease); t=2: .17649113196648336→.21098490496082334 (19.54% increase). Negative control. Endpoint composition defect <8.1e-17. No claim of full time residual enclosure for the heat path or a true solution error for this tail step.

## Reproduction status
Interactive local ZIP DRNAS_RESIDUAL_LIFT48_50.zip SHA256 bec7e320932a69bff9555998871e185a1af2532a351abc547d673d50a97933d4. Code, JSON results and checksum manifest included in local ZIP; ZIP itself is not uploaded to this repository. Source hashes:
lift48.py ab9b25b02255e37c1df2d5d53a8bbb7e21f60e253dd3c6b1374f78721d282f98
lift49.py eb789e74e61077d2b7dd437973e0a5fc7ca807b843f6b4688b628f5a28359c0a
full_tail49.py f21f884c25bd92fc2282e849417739d6809d4abfb66423ee8006151fd6e82297
tail50.py db099a5e07b7967aa92707d8d64e54efff07fae5a1ea734f83a5f9e63eb79027
Executed JSON hashes for double lift, full-tail check, heat-only tail:
9b739c8a12ecc8534c58e6570333cd0c42a0ed5608c33424ec27c53a9d51ce4a
f0a0ab4bb784e6cdcc5a2f19eeae010fe07b3169e262d35a6d2114ec549aa68f
a5ff98dd1a7acec68177179403a89cdf46c921c147a2816b22ed1b612ed4ac53
No native CORE dispatch, no new interval arithmetic certificate or claim of improved H12 prefix.

## Next matched comparison
Retain SELF45/FOCUS47 frozen rational initial data, time horizon and donor thresholds. Use the actual signed polynomial residual instead of mode norm boxes to build a continuous forced linearized correction. Include DN(V)[q] for exterior modes; propagate carried error, no reset. In polynomial construction for a base cubic v and corrected path V, coefficients may be generated from V_t+νAV=N(v)+DN(v)[V-v], using exact convolution and solenoidal rounding, then compute the full residual of V directly, not the ideal -N(V-v) alone. Compare ordinary and corrected references on identical total support, with full modal output and continuous Bernstein enclosure; log CPU time, negative Z' prefix, error prefix and failure controls. New numerical gains in finite Galerkin space cannot be admitted as H12 results before this test.
