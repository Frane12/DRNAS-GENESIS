# DRNAS YOYO — independent mobile MIX, Taylor–Green and 12-vortex archived-field panel

24 Dec 2026. User requested testing their existing GitHub ZIP/CSV artifacts in addition to the ongoing N192/N256 trajectory. No new integrations. All six available simulation ZIPs in release tags zadt, zadotsona and zadom were downloaded, matched to the published SHA-256 digests, and history.csv inside each ZIP matched the separately listed original CSV SHA-256 (verified_assets.json and native.json). All 30 full snapshots are the user's own FP32 mobile MAC states, including event fields and final state. Do not equate this discrete solver to Fourier Galerkin DNS. No inference of global regularity. Domain [0,2π)^3 normalized spatial mean. This report uses the **old convention Z=||ω||²/2**, so D=ν||Δu||² and H=P−D=Z′. New temporal work uses Znew=2Z.

## Exact MAC heat control on actual exported fields

The README declares [component,z,y,x], positive MAC faces, FP32 little-endian, p cell-centered. Read all four components, reconstruct velocity Fourier energy with native MAC eigenvalue Λ_h = Σ 4 sin²(k_i h/2)/h². At every selected step:
 E=1/2 Σ|û|², Z=1/2 ΣΛ_h|û|², D=νΣΛ_h²|û|².
Validate against the exact logged k,t and lab/events.csv. Maximum relative error in E,Z,D across 30 fields <1.90e−7. Relative energy balance error for most runs is small; 64³/12-vortex has resolution flag 2 in early fields. The semidiscrete heat evolution of the identical MAC snapshot over actual time lag τ is û_heat=exp(−ν Λ_h τ)û_start. This is a linear exact comparator, not a new unforced DNS or a claim that the actual SSPRK3 integration is exact. Actual energy difference vs heat is signed, with phase interference:
    N=E_start−E_end−(E_start−E_heat)=−<a,b>−||b||²/2,
where a=heat reference, b=u_end−a. D and Z same derivative-weighted expansion. No positive flux inserted by hand.

All 24 adjacent captured **computed** windows have positive N; smallest extra ≈2.80e−7 and not all signs are numerically decisive. Different windows in one trajectory are not statistically independent. In 64³, the direct long-span comparison gives a tiny negative difference (≈−0.00054% relative, comparable to integrated energy-balance residual); summing reset heat comparisons is not the same as the full-span comparator. No universal sign inferred. The large enhancements in the matched cases are substantially larger than reported numerical energy residuals.

| Scene | N | ν | J+ recomputed from logged Y | last positive sample t | final t |
|---|---:|---:|---:|---:|---:|
|12 vortices|64|.004|.00376783|1.1669|315.2499|
|MIX/asymmetric|96|.02|.01181642|1.01257|16.52294|
|MIX/asymmetric|128|.02|.01194396|1.01464|6.45398|
|MIX/asymmetric|160|.004|.16318193|2.90976|6.04043|
|Taylor–Green ε=.02|48|.01|.17010687|4.89517|30.71028|
|Taylor–Green ε=.02|96|.01|.17798869|4.87405|15.78180|

Trapezoid J+ from Y=P_mac−D is recomputed independently. Last positive logged sample is not an interval-certified crossing. No later activation in these recorded intervals; not a universal conclusion. Matched ν=.02 MIX seed1601 perturb1 uses different resolution and different dt divisor (96=1,128=2): paired physical agreement, not independent spatial/temporal convergence. TG 48/96 same seed1601, perturb.02, ν=.01, divisor4, still different actual CFL steps. 160 ν=.004 is a different physical experiment. 64 early flagged, no reliable continuum claim.

### Matched causal comparison
- MIX 96³ from t=.04228→1.0204 (near enstrophy peak): +22.56% energy loss relative to heat, D_end / D_heat=4.8280. 1.0204→1.3646: +11.97%, D ratio 2.006.
- MIX 128³ from t=.03761→1.0172: +22.49%, D ratio 4.8596. 1.0172→1.3593: +11.98%, D ratio 2.0134.
- MIX 160³ t=.00281→1.08197: +39.11% extra actual loss, D ratio14.8415; 1.082→1.632: +31.99%, D ratio5.294; 1.635→6.040: +101.01%, D ratio14.326; entire saved span +201.17% actual vs heat. This different viscosity is not a refinement comparison.
- TG48³ t=.12153→4.90636: +55.79%, D ratio16.18; near-peak→later field +23.75%, D ratio3.126.
- TG96³ t=.12146→4.87848: +56.87%, D ratio17.761; near-peak→later field +22.52%, D ratio3.119.
- Some late windows have D_end/D_heat<1 even when cumulative extra loss is positive (96 MIX long late window .51, TG48 late .77). Enhanced dissipation need not persist instantaneously. These are resolved stored states with time/space limitations, not monotonicity.

## Full 3D geometry and local energy (independent continuum interpolant diagnostic)

reconstruct.py conservatively keeps |k_component|≤floor(N/3)-1, phases each MAC face Fourier coefficient back by h/2 to common center, then Leray-projects to continuous divergence-free velocity. Padded grid >4K avoids aliasing polynomial moments. This is explicitly an instantaneous full NS tangent on a bandlimited reconstruction, not the actual discrete mobile tangent. For each of 30 states, calculate q=|u×ω|²/(Z|ω|²), χ=|L|²−Z|ω|², S_B=∫χ_+/Z², w_old=curlω−(Z/E)u, H_B=∫_B(L·w_old−ν|w_old|²), complement C_B=H_B−2νZ²/E, local E_B, diss_B=ν∫_B|∇u|², q material derivative from full pressure/strain/viscosity, S_B′, smoothed local energy transport, and historical/recent signed stock/production split with previous reconstructed field evolved by heat. Compare centered MAC-q on same fields. Note phase projection relative E correction <3.46e−6; truncation removes most at 48 TG near peak: 2.41% native D; 160 worst .1725%; other cases smaller. q mask discontinuous, sampled results not certified integrals. Reconstruction can flip H sign near zero (notably peak snapshots): use logged actual discrete Y for timing, not PDE tangent.

At λ=1, MIX 96 and 128 full captured growing/peak/early-decay snapshots have B empty; early initial B tiny; late B can reappear while H<0. MIX160 λ=1: early S_B≈5.85e−7; at t1.08197,1.63208,1.63469 and6.04043: S_B=0 on the padded reconstruction and centered finite differences, despite H positive at first three of those. λ=.5 sensitivity gives small S_B≈1.25e−5 at t1.08 and zero at later snapshots. This is geometric classification with growth normalization; **not** absence of true nonlinear feeding.

TG48/96 start with S_B≈.1913, at near-matched t=.1215 S_B≈.18822/.18817 and derivative about −.05118/−.05142, while total H still negative. At enstrophy peaks and following snapshots S_B=0 in both. The early B region contains ~.078 of total kinetic energy (E≈.125), with material discharge already observed. At late time TG48 S_B=.00579 rising with H<0; 96 MIX late S_B=.03393 rising with H<0, and H_B negative. 64 twelve-vortex final S_B=.40487 positive despite total E=.000065 and H<0; normalized geometric stock is not a standalone monotone regularity indicator. The 64 early fields are underresolved by log flags. For local energy flux, both pressure and moving-mask terms retained in each per-field JSON; a zero-volume selector trivially has zero local flux, not proof of continuum extinction. No claim that H_B sign on projected fields proves discrete solver sign.

## Time-series sufficient amplitude criterion (no assumption of uniform bound)

For prior fixed λ=1, q≤|u|²/Z. Exported u_max matches the maximum magnitude of face-averaged cell-center velocity on all saved fields to about 1.51e−7 absolute or better; naive raw staggered same-index vector is not the logged maximum. In original logged MAC normalization consider u_max²/Z≤λ, a sufficient condition for all centered sample points to satisfy q≤λ (not necessary, because orientation matters). Interpolate the crossing of the ratio and the J+ rate linearly on sampled steps; integrate only that time fraction, not claim in-between PDE truth. For λ=1, fraction of recorded J+ assigned to that criterion:
| scene | N | share |
|---|---:|---:|
|12 vortices|64|42.05%|
|MIX|96|95.49%|
|MIX|128|95.34%|
|MIX|160|96.35%|
|TG|48|7.12%|
|TG|96|5.87%|

Threshold.py includes λ=.25,.5,1,2. A larger fixed cutoff covers more by definition; do not make a posteriori choice look like general boundedness. TG is a good test because the amplitude-only screen fails for most growth, yet full field geometry has q≤1 at the few captured peaks. Thus velocity/vorticity direction, not scalar speed alone, matters. These results identify where the previously PROVED continuum A-sector lemma would be applicable if its premises hold in the true solution; they do not prove every spatial continuum point or intermediate time qualifies.

## Status
User requested existing MIX and similar full fields. All 30 checked, 24 actual lag pairs, 6 CSV histories; no repeat runs. Native MAC byte/hash provenance and reconstructed phase/geometry diagnostics recorded separately. Strong replicated finite-trajectory support for enhanced later dissipation; no universal cumulative bound or singularity result. Further temporal-derivative and signed spectral-flux research continues on the same archives and the ongoing N256 run 51536744375.
