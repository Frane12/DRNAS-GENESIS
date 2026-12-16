# CORE — lifetime on one actual material trajectory: RECHARGE-ANGLE08 replay
16 Dec 2026. Additive continuation at actual HEAD f12e5684c0ad9aa97b60e7eeffd65a4eba741a1b. This is a new local diagnostic of an already authenticated archive, not a new independent solver run or a repeat of the spectral record audit. It specifically checks the proposed universal local self-damping mechanism against a growing material trajectory, rather than selecting only a decaying vortex.

## Archive and execution
Run 49495633293, artifact 16858375545, hold72/states.npy: retrieved ZIP, extracted actual array (161,3,47,47,24), complex128, recomputed SHA256 37429d436ebacbe3ae735b41b2fbcd2980d0eb4393b4f1844b20eddc8fde6db3, matches metadata. Original T3 evolution: grid 72, strict retained cube M=23, nu=.0025, solver dt=.0125, snapshots .025, time 0..4. No new evolution. Computed sampled maxima at all 161 stored times at N72. Independently computed full local alpha, direction-gradient loss, complete material viscous loss and retained-tangent projection residual at 35 N72 panels and 7 same-state padded N96 panels. One sampled threshold doubling occurs between 2.325 and 2.350 using m=1.4282766058198153 (initial N72 sampled maximum). This is not a certified continuum first hit. N72 maximum grows from 1.42828 to 5.45748; sampled maximum is largest at the final time. N96 sampled endpoint max 5.459423033389909. Max relative difference of sampled peaks on the seven matched same-state panels .000815; not actual evolved-N convergence.

## Material trajectory, not merely maximum handoff
Starting at the N96 sampled final maximum x=(31,83,57)*2pi/96, integrate the material characteristic backward across all 160 saved intervals. Spatial evaluation of the retained real Fourier polynomial is direct, using exp(i k.x) and conjugate symmetry of the rFFT half space (weight 1 for kz=0, 2 otherwise). Interpolate velocity linearly between adjacent snapshots and use explicit midpoint integration, one and two substeps per .025 interval. No interpolation of the vorticity in space; evaluate curl from retained coefficients at each traced point. Max wrapped position difference between the two tracers .000223765; max absolute w difference .000048677. This tests tracer step sensitivity, not NS dt convergence, and both share the same temporal interpolation and stored trajectory.

On the refined tracer compute w=|omega|, xi=omega/w, alpha=xi.(grad u).xi, d=-nu xi.Delta omega/w, angular=nu (|grad omega|²-|xi.grad omega|²)/w². Here |xi.grad omega|² denotes sum_j (xi dot partial_j omega)², not the directional derivative of omega along xi. Thus angular=nu|grad xi|². All derivatives by direct Fourier evaluation. The full PDE material log slope is alpha-d. At the 161 stored times compute the actual retained tangent via N72 FFT of u cross omega, curl, extraction to original retained cube and subtraction of nu |k|² omega_hat. Since 3M<N, the retained quadratic convolution is alias-free. Add u.grad omega when forming the material derivative; define r_N=omega.(omega_t^N+u.grad omega)/w² - (alpha-d).

| t | w on tracer | alpha | d | angular | full alpha-d |
|---:|---:|---:|---:|---:|---:|
|0|1.340553|.148452|.002500|.000207|.145952|
|.5|1.501006|.290935|.003284|.000171|.287651|
|1|1.762484|.349423|.005073|.000163|.344350|
|1.5|2.101294|.360966|.007514|.000184|.353452|
|2|2.502789|.355925|.010042|.000217|.345883|
|2.35|2.824289|.358090|.011796|.000244|.346294|
|3|3.567111|.398544|.018549|.000481|.379995|
|3.5|4.406696|.466199|.067775|.000556|.398424|
|4|5.459423|.557975|.158689|.000181|.399286|

All 161 stored tracer samples have alpha-d>0, min .145952339. All adjacent sampled w increments positive, min .00506812. The two sampled material doublings relative to w(0) lie in [2.175,2.2] and [3.95,3.975]; linear interpolation gives 2.19937 and 3.95677. These are not the global maximum record intervals and not certified continuous monotonicity. The trajectory was chosen retrospectively from a final high point; no population frequency inferred. The right edge is censored, not a completed vortex lifetime.

Simpson quadrature over the 161 samples:
int alpha =1.47448578; int d=.097177607; int angular=.001140847; int(alpha-d)=1.37730818; int r_N=.026938407; measured log(w(4)/w(0))=1.404261186. Unexplained log balance remainder after including projection .00001460074. Max |r_N|=.04756861. Ratios int d/int alpha=.0659061, int angular/int alpha=.000773725. These are integrals of rates, not energy fractions. Projection term is appreciable and must not be interpreted as physical growth. This is a numerical trajectory of retained/interpolated fields, not a certified trajectory of the continuum NS equations.

## Consequence for the local lifetime hypothesis
The exact full-PDE amplitude identity D_t log w=alpha-d holds at w>0. The archive is evidence that local stretching can stay positive and overcome viscous loss for the entire observed time even while d itself grows. Direction-gradient damping is especially weak in this selected case. This contrasts with DECAY02, where local d overtook alpha, and does not support a universal automatic angular-decoherence explanation or a fixed short lifetime. Neither indefinite growth nor a singularity is shown: the archive stops during growth, and the truncation and time-interpolation errors are not certified. The stopped-diffusion occupation criterion in 8d3056dc is still open; a deterministic tracer cannot be identified with the stopped stochastic path. The sampled threshold maxima are not the continuum maxima and no R3 heat-kernel constant was applied to T3.

Next single priority: extract the pressure-Hessian and viscous acceleration terms on this same tracer, testing which terms sustain alpha and what (if any) causes the later first stall. Extend the existing evolution only if its archived continuation is absent and a matched evolved-grid and dt plan is available; do not duplicate finished campaigns. Compare to the DECAY02 material trajectory using the same signed local quantities, not total energy.

## Operational
Fresh scoped run/job/artifact lists: 49648202110/49648784770/49649696068/49654108754/49660793690 14/10/17/12/1 successes, same IDs as prior ledger. The retrieved existing RECHARGE08 artifact is not a newly created artifact; new information is the local tracer and amplitude replay. No new dispatch or DNS, no independent evolved N/dt convergence, no interval certificate. All analytic identities are local smooth-prefix identities; all numbers above T3. Global R3 OPEN.
