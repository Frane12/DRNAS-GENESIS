# Page 235 • original seed 35 reproduced

**The supplied local test has positive cumulative residual.** On the supplied N36 / M96 run with viscosity 0.001, dt 0.00125, T 0.02 and c = 1, the Simpson integral is **0.00001928398760813563**. All three original seed-35 CSVs were reproduced byte for byte. [Hashes, summary rows and original search](replay.json) · [Results and controls](report.json) · [Reproduction commands](REPRODUCE.md) · [Transfer proof](TRANSFER.md).

The selected field is one of 22-wave random polynomials in the supplied test family. The [earlier ensemble](../README.md) has different initial data, cutoff and partition. Its seed numbers do not identify the same fields. The supplied archive is identified by its SHA-256 in the replay record. Its original files are not redistributed here.

![Rate of the original residual on matched samples and the signed split cost](seed35.png)

## Two different residuals on the same state

Use volume means on the periodic cube. The attachment clips G at $F=c b (1+Z/Z_0)^{1/5}$ and restricts only the low mixed tensor to $|A|\le c\sqrt{Z_0}$. Here $b=\sqrt{\langle |G(0)|^2\rangle}$. Write $L=T_{low}$ and $\ell=\langle L:B\rangle$. In this directory **R** always integrates the supplied rate $q-\ell-3D_a/4$. The parent directory subtracts the additional signed middle contraction m. The field `joint` integrates that further partitioned rate. At the original N36 / M96 nodes, c = 1,

* the independent conservative calculation gives R = 1.92839876081361e−5,
* the additional middle integral is 2.33924188951e−6,
* the remaining joint integral is 1.69447457186e−5.

Both are positive. Their difference equals the complete signed change in the partition. The [transfer estimate](TRANSFER.md) bounds its effect over arbitrary disjoint selections of episodes, including incomplete ones. It does not bound the production of the underlying entropy.

## Original and independent checks

The replay used the supplied rotational RK4 code and `audit.py`. The independent solver constructs Fourier coefficients directly from the 22 waves, evolves the conservative divergence of the Reynolds tensor with full complex transforms and evaluates the diagnostic using FFTW. It agrees with the rotational Fourier states to relative error 5.02e−16 or better. Across the nine matched times, maximum absolute discrepancy for the checked scalar diagnostics is below 8.27e−14, maximum relative price discrepancy below 1.82e−13. A separate quadrature control with the N48 half-step states evaluated on a shifted M96 lattice gives R = 1.92825387134e−5. See [conservative](conservative.json) and [shifted](shifted.json).

| Evolution N | Diagnostic M | R at 0.02 | R at 0.02, half dt |
|---:|---:|---:|---:|
|48|64|1.93217594606e−5|1.93217594607e−5|
|64|90|1.92875234071e−5|1.92875234071e−5|
|96|128|1.92886428482e−5|1.92886428483e−5|
|128|180|1.92902749064e−5|1.92902749065e−5|

For all four resolutions the initial step is 0.0025 or 0.00125, with diagnostic nodes 0.0025 apart. M is a quadrature grid with $M>4K$ for $K=\lfloor(N-1)/3\rfloor$. The solver retains a cube of modes. The nonpolynomial clips and masks remain mesh dependent. The N128 half-step discrepancy from the original N36 / M96 value is about 0.033%. The corresponding J endpoint defect on N128 at 0.02 is about −8.82e−11. This is a finite numerical check.

## Cost across thresholds

N128 / M180 half dt, T = 0.02. The signed cost integrates $\ell-(D_r+D_a)/4$ and the conservative price integrates $\langle |L|^2\rangle/(\nu b)$. The price includes the cross term of both parts of L. The latter is an upper estimate, never a credit. The sum of R and the signed cost is $J-\int D_r/4$, equal to 1.77737718e−5 at every multiplier. The full bound in the archive also includes the initial entropy quarter.

| c | R | Signed cost | Conservative price |
|---:|---:|---:|---:|
|0.25|3.63543366e−5|−1.85805649e−5|0.144901|
|0.5|3.74807119e−5|−1.97069401e−5|0.519848|
|1|1.92902749e−5|−1.51650311e−6|1.503018|
|2|−1.50078716e−5|3.27816434e−5|2.927400|
|4|−3.60411057e−5|5.38148775e−5|3.339193|

## Adversarial search

The original 50-seed initial-rate search selects 35. The extended search ranks seeds 1 through 1000 by cumulative R, longest positive episode, subsequent positive area and upward variation of the sampled positive rate. The [N18 / M24 preliminary pass](screen.csv) exceeds our spectral tail cutoff in 992 cases by the end. Consequently the entire search was repeated at [N24 / M32](refined.csv). All 1000 remained below the cutoff there, with maximum tail 3.39e−7. Each field uses five thresholds, a single evolution with dt 0.0025 and diagnostic spacing 0.005. Counts are across fields at fixed c.

| c | Positive R count | Longest duration | Maximizing seed | Largest R | Same seed on N48 / M72 |
|---:|---:|---:|---:|---:|---:|
|0.25|264|0.02|490|1.68388402e−4|1.68434556e−4|
|0.5|218|0.02|490|1.30219580e−4|1.29833911e−4|
|1|87|0.02|490|6.48523401e−5|6.53336992e−5|
|2|1|0.02|248|1.02822529e−5|1.05051232e−5|
|4|0|0|125|−1.69072004e−5|−1.69174161e−5|

At c = 1, 79 inputs stayed positive over the sampled window. None of the 5000 factor-field pairs generated a second positive episode in that window. [Longer targeted checks](followup.json) on 16 inputs through 0.2, including declining positive starts and the selected maxima, also had no sampled second episode. The N48 controls use dt 0.00125 with spacing 0.0025. The maxima are empirical over this set. A positive area after the first return is counted only if an intervening sample was nonpositive. Signs between observations remain unresolved.

## Continuation and its limits

N128 / M180 at c = 1 gives R = 0.0002223753 at 0.1 and **0.0034111348** at 0.5 on the half-step lane. For comparison, N64 and N96 half steps give 0.0034109999 and 0.0034111406 at 0.5. The N128 half-step trapezoid there is 0.0034060994, so temporal sampling matters despite close agreement between the two integrator steps. Both integrator steps share diagnostic times. The sampled positive episode persists, without a sampled intervening loss at c = 1.

Through 0.02 the steps exactly follow the short runs. From 0.02 to 0.1 the steps are 0.01 and 0.005. Thereafter use 0.02, 0.02, 0.01 per 0.05 block and bisect each substep in the half lane. This is a separate continuation protocol. At every completed step stop when the fraction of $\sum |k|^4 |\hat u|^2$ in $|k|_\infty\ge0.8 K$ exceeds $10^{-4}$. It is a chosen exploratory cutoff, without a rigorous error guarantee.

| N | First rejection | Half-step first rejection | Last common diagnostic |
|---:|---:|---:|---:|
|48|0.45|0.445|0.40|
|64|0.59|0.58|0.55|
|96|0.70|0.70|0.65|
|128|0.80|0.795|0.75|

At 0.75 the primary N128 R is 0.0061521494 and the N128 half-step native record ratio is 1.16984. No lower grid supplied a matched check at that time. The requested 1, 2 and 5 endpoints failed the resolution requirement. The stored histories include the first rejection, and no diagnostic integral uses its value. This does not imply a physical singularity.

## Existing accepted trajectories

For the **different** archived field with viscosity 1e−8, the exact page-235 contraction is reconstructed at all 45 accepted states from the archived full flux, low contraction and angular dissipation. This was also checked as `rate + mid`. The two independent step sizes share only 15 diagnostic samples per lane. At c = 1 the sparse Simpson integrals are 3.23956742 on N320, 3.23956742 on N320 half dt and 3.23957659 on N352. The primary trapezoid is 3.22426588. The earlier more selective primary joint Simpson value of 2.44503737 omits a middle integral of 0.79453005. The [incomplete N384 lanes](../../NEMESIS_HIGHER_REFERENCE_52344814150_PARTIAL_RECOVERY.md) remain outside the accepted set.

### Separate moving receiving test

Following the [independent review](../INDEPENDENT_MAIN_AUDIT_2026-12-28.md), the 45 full Fourier samples were reloaded with verified archive and state hashes for the [localized entropy](../LOCAL_PRICE.md). This exploratory test chooses $F_*=b/4$ independently of the page-235 donor cap, keeps c = 1, and uses
$$
 F=F_*(1+Z/Z_0)^{5/4}(U_0/U)^{1/4},\quad
 F'/F=5Z'/(4(Z_0+Z))+\nu Z/(2U),\quad
 v_F=\frac{F'}{F+b}\langle(g-F)_+\rangle.
$$
The archived native Z tangent and kinetic energy law supply the threshold velocity. The diagnostic recomputes G, its derivatives, $B_F$, the two dissipations and the low and full flux contractions. The negative moving term is retained. The price uses the same low tensor square as the unlocalized test, once. This separates threshold motion from the effect of replacing B by $B_F$.

| Lane | Simpson $\int D_{r,F}$ | Simpson $\int r_F$ | Simpson $\int v_F$ | Simpson $\int(r_F-v_F)$ | Trapezoid $\int(r_F-v_F)$ |
|---|---:|---:|---:|---:|---:|
|[N320](moving_N320-primary.json)|4.94537e−7|1.22847|11.50264|−10.27417|−10.25553|
|[N320 half](moving_N320-half.json)|4.94537e−7|1.22847|11.50264|−10.27417|−10.25553|
|[N352](moving_N352-spatial.json)|4.93348e−7|1.22473|11.50265|−10.27792|−10.25938|

The localized full entropy Simpson defect $\int(q_F-D_{r,F}-D_{a,F}-v_F)-\Delta E_F$ is −0.000293 on N320 and −0.01086 on N352. The trapezoid defects are +0.01763 and +0.01260. These checks include collocation, projection and quadrature effects. The negative corrected integral reflects the selected moving threshold and a declining entropy store, with $\Delta E_F$ about −9.04. It gives no uniform control of future regeneration. The conservative price remains very large, around 9.52e10. No new dissipation budget or continuum proof follows.

**Open problem.** A bound on the signed growth of the common entropy store or on the remaining regeneration integral over unbounded record prefixes is still missing. No global regularity claim is made.
