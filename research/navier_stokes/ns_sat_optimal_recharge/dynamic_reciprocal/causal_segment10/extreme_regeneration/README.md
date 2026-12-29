# Extreme regeneration • partial closure audit

**Global regularity and the requested upper bound remain open.** Starting revision `fcde459ebeb2e6fe052e738b058f61de3d758d9a`. The original attachment has since been supplied. [Page 235 replay, seed 35 and source comparison](page235/README.md) contains the reproduction and the extended 22-wave search. The earlier search below uses a separate family. The integer 35 in that earlier family has no evidentiary connection to the supplied test.

## Signed work across completed doublings

[CORE, GENESIS and NEMESIS at one cut](doubling_cut/README.md) · [Signed velocity increments](doubling_cut/INCREMENTS.md) · [First passage and controls](doubling_cut/NEMESIS.md). A rapid record doubling needs positive transfer over a bounded range of earlier times and spatial separations in record units. The [clock gap](doubling_cut/CLOCK_GAP.md) excludes a range of fast stages. The [short-scale correlation loss](doubling_cut/REPETITION.md) still allows later returns. The [signed activation sum](doubling_cut/SWITCHES.md) remains uncontrolled at logarithmic order for arbitrary fixed K.

## Combined moving threshold

[Direct estimate of I with the original mask](combined_audit/direct/README.md) · [CORE and reproducible checks](combined_audit/direct/CORE.md). The high-amplitude remainder has the same normalized limsup and liminf at records. The signed compensation needed in (21) remains open.

[Signed acceleration tails and a larger range of paid troughs](signed_tail/README.md) · [Threshold audit](CORE_GENESIS_SIGNED_EXCESS_12_5.md). The new comparison keeps the return cost and tests a signed integral over levels. The log-log upper remains open.

[Matched quadratures and return search](combined_audit/README.md) · [Signed upper on a restricted set of times](combined_audit/ANALYSIS.md) · [CORE checks](combined_audit/CORE.md). The native residual at 0.03 still fails the original gate. No return was sampled. The restricted signed integral remains uncontrolled at the required scale.

## New continuation criterion on ℝ³

[Record growth and the angular cost](record_price/README.md) strengthens the necessary lower for the original signed residual. Along hypothetical unbounded records in finite time, $R_e/(\nu^2\log X)\to+\infty$. Thus a finite upper ratio on one unbounded subsequence would suffice, with no smallness requirement. If J itself has at most logarithmic growth along a subsequence, the residual there must grow at least quadratically in $\log X$. The proof uses a record-scale analyticity argument specific to the whole space. The requisite uniform upper is still missing.

[Signed and weighted transfer](record_price/SIGNED.md) · [Proof checks and periodic obstruction](record_price/CHECKS.md) · [Matched field diagnostics](record_price/NUMERICS.md) · [Interband and heat-tail route](JOINT_INTERBAND_MATERIAL_HEAT_TAIL_CLOSURE.md)

## Earlier analytic results on ℝ³

1. [Logarithmic necessary price](LOG_PRICE.md). The projected heat gradient has an integrable-in-time spatial rearrangement bound. Hardy's inequality pays it from radial G dissipation. On hypothetical unbounded records in finite time the lower price grows at least as $c\nu^2\log X$ for a fixed explicit positive c. This strengthens the necessary lower, leaving the upper problem intact.
2. [Material evolution, renewal, storage and failed candidates](DYNAMICS.md). The causal nonnegative storage controls the two temporal boundaries. The remaining term is the signed time integral of $\mathcal R_\eta$, including the derivative of the positive full flux divided by actual enstrophy, its negative episodes and the angular loss. Its upper is unproved. The signed split cost is exactly threshold invariant **when added to the retained rate**.
3. [Alternative adaptive thresholds](ADAPTIVE.md). Higher acceleration and speed thresholds are payable with one joint absorption. The bounded-gradient intermediate donor threshold can grow like $z^{3/2}$ by orthogonality. The two other growing thresholds can approach $z^{1/2}$ up to logarithms. A kinetic factor is also affordable. No one-sided ordering of residuals follows.
4. [Localized necessary price](LOCAL_PRICE.md). A heat storage charges each interval for the actual inherited velocity. Even the radial dissipation restricted to $g>F_*z^{5/4}(U_0/U)^{1/4}$ must pay a logarithmic price. The corresponding entropy includes the signed moving-level term. This is a separate necessary condition.

Each note contains algebraic or alternative analytic checks and a Tao comparison. See the [independent repository review](INDEPENDENT_MAIN_AUDIT_2026-12-28.md) of revision `0f231c1`. No external peer review or proof assistant certification is claimed.

[Reproduction commands and controls](REPRODUCE.md) · [Machine-readable results](summary.json)

## Numerical conventions

All calculations below are finite periodic diagnostics with volume means on the $2\pi$ torus. No continuum conclusion, rigorous quadrature certification or new acceptance of a trajectory is implied. Put $b=\sqrt{\langle |G(0)|^2\rangle}$, $H_0=\sqrt{U_0}$, $F_0=b$, $K_*=\sqrt{Z_0}$, $\Lambda_*=K_*/H_0$. These are chosen reference scales. The common multiplier varies the four gate bases together and leaves entropy b fixed. The default exponents are $1/5,1/2,3/8$ for $F_1,F_2,H_c$. Adaptive comparisons use the new formulas with $\delta=1/4$. The previous reports' pressure-memory quantities are separate.

Each row records the rate, the signed cost $c=\ell+m-D/4$ and the conservative price $C_{1/4}$ from DYNAMICS. The numeric integral of r is called R. The total is R plus the integral of c. Thus total equals the integral of $J'-D_r/4$, not J itself. The square uses the combined low tensor, with both cross terms. No absolute upper is subtracted as a credit. The main rule is trapezoidal. Simpson on the same samples is a sensitivity check. Durations and regenerated positive area use the piecewise linear interpolant of the sampled rate. A subsequent episode requires an intervening nonpositive node. Rise denotes the positive variation of the sampled positive part. An episode touching a boundary is clipped to the observed window.

### Independent search at viscosity 0.001

Search seeds 0 through 999 generate independent real solenoidal trigonometric polynomials using NumPy default_rng, one Gaussian complex three-vector per conjugate pair in the nonzero unit cube, projected transverse to its wave vector and normalized to U=1. The same polynomial is used at every N. The integrator uses RK4, rotational form and a spherical Galerkin cutoff $\lfloor(N-1)/3\rfloor$. Solver products are dealiased in retained modes. Diagnostic clips, gradients of G and projections of clipped vectors are collocated, with the real derivative zero on the corresponding Nyquist frequency. They can alias. This motivates separate field and spatial checks. At each completed step reject when the fraction of $\sum |k|^4|\hat u|^2$ at radii at least 80% of cutoff exceeds $10^{-4}$. This exploratory guard does not certify resolution.

[All 5000 rows](ensemble.csv) cover N18, dt 0.005 and T 0.02. Single-worker and two-worker repeats were byte-identical. Maxima are sampled search results. The longest positive episode fills 0.02 for each of the first four multipliers. No positive episode was sampled for 4.

| Factor | Positive R count | Largest R | Seed | N48 replay R at dt 0.0025 |
|---:|---:|---:|---:|---:|
|0.25|507|0.0013988513|537|0.001398978|
|0.5|504|0.0010809017|537|0.001080461|
|1|456|0.0005710757|290|0.000571174|
|2|5|0.0000124596|119|0.000014707|
|4|0|−0.0000148202|258|unreplayed|

Only seed 306 at multiplier 1 showed a second sampled episode on N18, with regenerated area $1.515\times10^{-9}$. [N48 at dt 0.0025](run_306_48_0.0025.json) has no positive node and R = −0.00000281946. Reject this apparent regeneration. A persistent positive episode and a regenerated episode are different measurements.

**Threshold audit.** For seed 290 on N48 at dt 0.0025, factor 1, replacing the default gates by the adaptive gates lowers R from 0.000571174 to 0.000473841. The total remains 0.001617244 and the upper cost grows from 11.07971 to 12.29269. See [290](compare_290.json), [537](compare_537.json) and [119](compare_119.json) for all multipliers. No time-dependent rate storage is used in this comparison.

**Unit multiplier winner 290.** T = 0.02, varying the integrator step. N48 and N64 sample every two steps in this table, N96 and N128 every step. Thus time differences include quadrature variation.

| N | dt 0.01 | dt 0.005 |
|---:|---:|---:|
|48|0.000571234|0.000571101|
|64|0.000570362|0.000570371|
|96|0.000570415|0.000570530|
|128|0.000570494|0.000570483|

An independent full-complex conservative solver using $\operatorname{div}(u\otimes u)$, explicit matrix products and shifted grid N40, dt 0.0025 gives 0.000569935. It shares the initial polynomial. On the same N24 mesh with zero shift, the largest discrepancy across all five gates is $1.56\times10^{-15}$ or less (absolute for signed quantities and relative for price). The t=0 strong material identity was checked against direct product differentiation and the tensor divergence to $1.6\times10^{-14}$. Finite difference entropy discrepancies decreased from $5.03\times10^{-6}$ or less on N24 to below $7.87\times10^{-7}$ on N48.

### Longer exploratory continuation of 290

At dt 0.005 the N48, N64 and N96 values at 0.1 are 0.00292204, 0.00291777 and 0.00291312. At 0.5 they are 0.01325441, 0.01324704 and 0.01323136. N48 and N64 diagnose every two steps, longer N96 and N128 runs every 0.05. The first rejected times on N48 are 0.73 and 0.725 at dt 0.01 and 0.005. N64 rejected at 0.86 and N96 at 1.0 at both steps. No integral is reported through a rejected endpoint.

[N128 primary](long_290_128_0.01.json) and [N128 half step](long_290_128_0.005.json) reached 1.10 before both rejected 1.11. At 1.0, R is 0.02324247652 and 0.02324247658 respectively. The N96 tail guard failed at 1.0, so no matched spatial control at this time is claimed. At 1.10 the half-step R is 0.025910573, the signed cost is 0.043221963 and the price is 673.50436. The sampled rate remains positive throughout that prefix. No run supported 2 or 5. All these continuations use exploratory seed 290.

### Accepted native fields at viscosity 1e−8

[Source and pins](../NEMESIS_REFINED_FIRST_DOUBLING_PUBLIC_RELEASE.md). The three ZIP digests and 45 individual Fourier hashes, times and mode tables were checked. Each sample uses the prior extended lattice with spacings 3, 4, 2 and length in physical frequency units greater than four times the cutoff per axis. Smooth quadratic G is resolved there, but sharp thresholds still have quadrature error. The largest deviation of the unmasked J rate from [the prior calculation](../material_G_matched_full.json) is below $5.0\times10^{-14}$. The following are sparse trapezoids over 15 times per lane through 0.06079715863.

| Factor | N320 R | N320 half R | N352 R | N320 signed cost | N320 upper cost |
|---:|---:|---:|---:|---:|---:|
|0.25|6.195306|6.195306|6.195293|−4.102906|1.04535e10|
|0.5|9.112252|9.112252|9.112040|−7.019852|3.87065e10|
|1|2.438486|2.438486|2.437509|−0.346086|9.52220e10|
|2|−1.22761e−6|−1.22761e−6|−1.22709e−6|2.092401|1.14731e11|
|4|−1.27223e−6|−1.27223e−6|−1.27223e−6|2.092401|1.14731e11|

N320 total is 2.09239940837 for every threshold. For factor 1 the N320 Simpson result is 2.44503737, compared with N352 Simpson 2.44460304. The quadrature change exceeds the spatial difference. The 15 samples cannot rule out intervening sign changes. No accepted N384 path was found at the pinned revision. [The incomplete N384 reference runs](../NEMESIS_HIGHER_REFERENCE_52344814150_PARTIAL_RECOVERY.md) failed the trajectory gate. Their pressure samples cannot reconstruct this tensor.

## Regeneration after a loss of sign

A second [1000-seed pass](renewal.csv) at N24, dt 0.025 sampled every 0.05 through 0.30. Of the 1000 fields, 984 reached the horizon before the guard and 16 were excluded from horizon rankings. Two apparent repeat episodes survived the initial screen. Seed 575 at factor 2 lost its second episode on N64. Seed 895 at factor 1 had two episodes on N48 and N64, including dt/2 on N64, but [N96](replay_895_96_0.005.json) had only one. At t = 0.09 the N48 state evaluated on 112, 144 and 176 points per axis gives **positive** rates 1.09445e−5, 1.14850e−5 and 8.97172e−6. Thus a coarse apparent dip is not reliable even when time refinement agrees.

The follow-up used $u_0=(u_{895}+\epsilon u_1)/\|u_{895}+\epsilon u_1\|_{2,\mathrm{mean}}$ in the same polynomial family. Pilot values were −0.02, −0.01, 0, 0.01, 0.02 on N32. The choice +0.01 retained positive initial production and deepened the negative dip. This is a selected adversarial example. No out-of-sample statistics are claimed.

![Original and perturbed rates and accumulated perturbed residual](episodes.png)

| Perturbed 895, factor 1 | dt | R at 0.3 | Positive area after return | Longest positive duration |
|---|---:|---:|---:|---:|
| N48 |0.005|9.60301e−5|1.09903e−4|0.14890|
| N64 |0.005|9.62179e−5|1.10431e−4|0.15093|
| N64 |0.0025|9.62179e−5|1.10431e−4|0.15093|
| N96 |0.005|9.57807e−5|1.08201e−4|0.15204|

The sampled rate has two positive episodes separated by a negative one on each of these runs. Independent [padded diagnostics](padded_blend.json) of the same N48 polynomials at 144 points per axis give +1.00994e−4, −1.67267e−4 and +2.37747e−4 at t = 0, 0.09, 0.18. This checks quadrature at three states, not evolution on N144. At N96 the signed cost integral is 0.0064299854, the total is 0.0065257661 and the conservative price integral is 181.20269. The late positive area can exceed R because the intervening negative area enters R. There is no inference of infinitely many renewals, a singular history or continuum sign certification.
