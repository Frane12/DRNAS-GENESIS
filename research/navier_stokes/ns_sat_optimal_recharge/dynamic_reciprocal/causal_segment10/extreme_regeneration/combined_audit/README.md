# Combined threshold • signed upper, spatial audit and excursion search

[Follow-up on the signed integral I](direct/README.md) · [CORE checks of (10)–(23)](direct/CORE.md). This uses the same restricted set in (9) and avoids the quadratic enstrophy majorant.

**The universal upper remains open.** [Derivation, equations (1)–(9)](ANALYSIS.md) · [CORE checks](CORE.md) · [Original anchor calculation](../COMBINED_THRESHOLD_SIGNED_FALL_RISE_ANCHOR.md) · [Original numerical baseline](../NEMESIS_COMBINED_THRESHOLD_FALL_RISE_REPORT.md). Base revision `a5350eb7a52cab2751250dc68ba34ecd273b1129`.

On ℝ³, the new reduction removes high normalized palinstrophy and sufficiently deep troughs from a sufficient signed upper, without spending the protected $3D_3/4$. The outstanding quantity is $\int_{[0,t]\cap\mathcal O}\mathcal K$ in (8)–(9). For dyadic first hits $\tau_n$ the argument gives $\sum 2^{-n}|J_F(\tau_n)|<\infty$ on a hypothetical finite-time unbounded path. This falls short of a subsequence upper below $c_\eta\nu^2\log(1+\log X)$. Global regularity is unresolved.

## 1. Periodic fields at t = 0.03

Read the original [public release](../../NEMESIS_REFINED_FIRST_DOUBLING_PUBLIC_RELEASE.md) with ZIP and field SHA-256 verification. All numbers below use volume means on the periodic box. The two archived levels agree exactly at displayed double precision, $F_{320}=F_{352}=264.75876421414864$. The N320 half-step level is $264.75876421415035$. We first froze the primary value, then reconstructed each own F using that field's U and Z and its own native record. [All 18 tests](spatial.json) include both passes and mask counts.

| Field | Physical quadrature n | Frozen $r_F$ | Own $r_F$ |
|---|---:|---:|---:|
| N320 | 432 | 0.014689491161526 | 0.014689491161526 |
| N352 | 480 | 0.052254386737100 | 0.052254386737100 |
| N320 half-step | 432 | 0.014689491161536 | 0.014689491161536 |

No receiving node crossed the threshold between the two passes, including on the shifted grids. The largest absolute change in r over the 18 tests was $6.94\times10^{-18}$. Both passes give the following decomposition at the original grids, with raw differences directed from primary to spatial.

| Term | N320 | N352 | N352 minus N320 |
|---|---:|---:|---:|
| $q_F$ | 13.466930643082 | 14.539846080069 | +1.072915436987 |
| $\ell_F$ | 6.105452498505 | 7.013874139653 | +0.908421641148 |
| $m_F$ | 7.346788456437 | 7.473717356680 | +0.126928900243 |
| $D_{a,F}$ | 2.62637242234e−7 | 2.62664996929e−7 | +2.77546944e−11 |
| $q_F-\ell_F-m_F-3D_{a,F}/4$ | 0.014689491162 | 0.052254386737 | **+0.037564895576** |

The largest raw change is in q. Most cancels against the low and middle terms. Computing the extreme contribution directly locates the remainder in the intersection of the unlocalized high-B mask with $g>F$. There are **192 / 3,359,232** such nodes on the primary grid and **960 / 4,608,000** on the spatial grid. The bounded-B fast branch has zero active nodes on both grids.

| Extreme term before the angular debit | N320 | N352 | Difference |
|---|---:|---:|---:|
| Radial, high B | 0.014690248240 | 0.052258655830 | +0.037568407590 |
| Angular, high B | −0.000000560101 | −0.000004072094 | −0.000003511994 |

This isolates the sensitivity in radial work on a sparsely sampled intersection. The radial coefficient jumps from zero to $1/(g+b)$ across the receiving boundary. The angular coefficient goes continuously to zero at F. Both contractions are also masked by the original sharp split.

### Normalization, projection and spatial controls

Use $\nu=10^{-8}$, $U_0=100.010016$, full $Z_0=1348.250064$, $b=206.47816435042228$ (initial RMS g), $b_1=b_2=b/4$, $z=1+Z/Z_0$, $X=M/Z_0$. The half convention halves Z, M and their reference, preserving both ratios. The derivative uses $Z'=2(P-\nu A_2)$ and $U'=-2\nu Z$. [spatial.py](spatial.py) rebuilds the contractions by splitting each $\partial_jG$ along and transverse to e before adding the fluxes. The original implementation forms the whole $B_F$ first. Both share the mesh FFT and Helmholtz projector.

* Fourier coefficients use forward normalization. With lattice spacings $(3,4,2)$, shape is $(n/3,n/4,n/2)$ and a cell shift $\delta$ uses phase $2\pi k\cdot\delta/n$. The collocation derivative is zero on its Nyquist plane. $n>4\,\mathrm{cut}$ resolves the retained velocity products for G. Sharp masks, clipping and logarithms have no such bandwidth guarantee.
* Recompute full and capped Helmholtz projections before masking. Donor magnitudes are capped at $bz^{1/5}$ and $bz^{1/2}$. The receiver uses $|B|^2>Z_0/U_0$ with **unlocalized** B, fast speed $|u|^2>U_0 z^{3/4}$, small gradient $|A|^2\le Z_0$ and strict $g>F$. The mixed term is split by that gradient test. No renormalization by active measure is used.
* The [matched field test](../../NEMESIS_REFINED_FIRST_DOUBLING_STRICT_MATCHED.json) at 0.03 gives $H^2$ differences $2.491\times10^{-13}$ for the half step and $1.414\times10^{-14}$ for N352, below $10^{-6}$. The separate signed tolerance is $|x-y|/\max(1,|y|)<5\times10^{-7}$, absolute here. **The original spatial residual fails.** No code or normalization defect explaining that failure was found.

| Same quadrature for both fields | N320 own $r_F$ | N352 own $r_F$ | High-B active count per field |
|---|---:|---:|---:|
| 480 | 0.052254386737100 | 0.052254386737100 | 960 |
| 576 | 0.025938166575370 | 0.025938166575370 | 800 |
| 672 | 0.013624132816354 | 0.013624132816354 | 672 |
| 480 shifted by (¼, ⅜, ⅛) cells | 0.013235827947513 | 0.013235827947513 | 240 |

On N352 alone the eight offsets in $\{0,1/2\}^3$ at n = 480 give a range of 0.011472734353 to 0.052254386737 and a mean of 0.033746595790. Each has its own projected clipped donors, so the mean is not a single 960-grid evaluation. Changing only the evaluation grid of N320 reproduces the original discrepancy up to roundoff. Spatial quadrature of the discontinuous masks and the grid-dependent clipped projection remain unresolved. Agreement at fixed quadrature does not certify the integral or change the original gate.

## 2. First doubling and separate sensitivities

The [archived readback](../combined_threshold_fall_rise_readback.json) was replayed on the 15 primary and six control fields. [common.py](common.py) then recomputed **all 15 times on all three lanes** at n = 480 with the original split and own F. See [45 full rows](common.json). Times run by 0.005 through 0.06, then 0.06045 and the lane's first hit near 0.06079715863. Quadratic panels use their actual node spacing.

| Field and quadrature | $\int wr_F$ | $-\int wv_F$ | $J_F$ |
|---|---:|---:|---:|
| Original N320 Simpson | **+0.002307823242** | **−1.690638829730** | **−1.688331006489** |
| Original N320 trapezoid | +0.002268185165 | −1.683923553107 | −1.681655367942 |
| Common N320 Simpson | +0.002629599113 | −1.690575601594 | −1.687946002482 |
| Common N320 trapezoid | +0.002579564879 | −1.683883754212 | −1.681304189333 |
| Common N320 half-step Simpson | +0.002629599113 | −1.690575601594 | −1.687946002482 |
| Common N352 Simpson | +0.002629599113 | −1.690575601593 | −1.687946002480 |

* **Temporal quadrature** gives Simpson minus trapezoid totals of −0.006675638547 on the original grid and −0.006641813149 on the common grid. These are sensitivities of the sampled integral, without a rigorous error bar.
* **Spatial quadrature** changes the primary Simpson total by +0.000385004007 at fixed trajectory and times. The control grid is not asserted converged.
* **Trajectory controls** on the common grid give maximum pointwise differences in r of $5.50\times10^{-14}$ or less for the half step and $6.53\times10^{-16}$ or less for N352. The largest algebraic split defect across the 45 rows is below $5\times10^{-15}$. These controls leave the quadrature uncertainty intact.

## 3. Search for a complete fall and return

No sampled drop of F occurs on the original 15+6 fields or the 1,740 / 3,479 / 1,740 accepted native records. The extended search below uses the same initial physical datum and viscosity, maintaining separate computation histories. [history.json](history.json) reports every range, maximum time step, minimum increment, minimum available derivative and candidate index pair per lane. The [compressed scalar inputs](samples.csv.gz) preserve times, U, Z, M and available full $Z'$ separately. Blanks are unobserved derivatives.

| Status and fields | Actual interval, rounded | Rows in order | Tangents in order |
|---|---|---:|---:|
| Accepted N320, half, N352 | 0–0.06079715863 | 1740 / 3479 / 1740 | 438 / 438 / 438 |
| Rejected pilot, same lanes | 0.06079715863–0.065 | 242 / 482 / 242 | 2 / 2 / 2 |
| Incomplete N384 | 0–0.05404 | 3089 | 387 |
| Incomplete N384 half | 0–0.037555 | 4293 | 270 |
| Incomplete N416 | 0–0.03892 | 2225 | 279 |
| Historical mixed resolutions, sparse | 0–0.08595 | 174 | 174 |
| Historical N384, half, N448 | 0.08595–0.08895 | 151 / 301 / 151 | 151 / 301 / 151 |
| Local N448, local half, N512 lift | 0.08895–0.08935 | 21 / 41 / 41 | 21 / 41 / 41 |

[history.py](history.py) checks the stored record against the running native maximum and matches dense derivative rows to their field hashes where archived. The [pilot failed](../../LOGARITHMIC_RSHARP_FIRST_RECORD_REPORT.md) spatial $H^2$ at $1.8690\times10^{-6}>10^{-6}$. The higher-resolution histories are incomplete. Historical controls use the [older inventory](../../../causal_segment9/EXTREME-RECORD-LINEAGE-COMPLETE-INVENTORY.json) and separate local continuations. For these histories M is a sampled proxy, with gaps up to 0.0066 on the sparse part. The sparse tangent is $2H=2(P-\nu A_2)$, checked against the first dense endpoint. No splicing into a single accepted trajectory through 0.08935 is justified.

The scan includes **18,412 lane rows** counting overlapping histories and shared endpoints, with **3,136** tangent evaluations. Every successive sampled F increment was positive and every available $F'$ was positive (minimum 30.44035411). Contact uses $|M-Z|\le10^{-12}\max(1,M)$. There was no sampled $Z<M$ beyond tolerance, and the maximum computed $|\bar F-F|$ was below $2.3\times10^{-13}$. No sign guarantee between nodes follows.

Consequently there is no candidate separation, minimum or return time to reconstruct. No sampled incomplete trough was left either. At sampled contacts $\Delta E=0$ by definition. For an unfinished episode the correct terminal contribution remains $+w(t)\Delta E(t)$. The three episode integrals and their time and space discrepancies are **unavailable**, not measured zeros. [Equation (1) and the two angular regions](ANALYSIS.md) specify the quantities and [split_gap](audit.py) implements the three instantaneous means. Both branches are required before attributing a complete episode cost.


## 4. Replay

Run from this directory. The checks use Python assertions, so leave optimization off. Tested with Python 3.12.14, NumPy 2.3.5 and SciPy 1.17.0, four CPUs and 16 GiB RAM. The offline check recomputes the scan from the included scalar inputs, checks the two formulations of the gaps on synthetic arrays, the original strict failure, fixed and individual threshold splits, all 45 control outputs and the irregular time quadratures.

```bash
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python audit.py
```

To reconstruct the tables from the released fields and check the archived 21 evaluations, use the commands below. The two field scripts overwrite their corresponding JSON tables. The parent summarizer skips the unrelated combined readback schema so that it can still process the earlier ensemble.

```bash
cache="$(mktemp -d)"
mkdir -p "$cache/combined"
python - "$cache" <<'PY'
import hashlib, sys, urllib.request
from pathlib import Path
from spatial import BOOK
from accepted import d
for lane, expected in BOOK["source_zip_SHA256"].items():
    path = Path(sys.argv[1]) / (lane + ".zip")
    urllib.request.urlretrieve(d.ROOTURL + path.name, path)
    assert hashlib.sha256(path.read_bytes()).hexdigest() == expected
PY
tool=../combined_threshold_fall_rise_readback.py
ledger=../../nemesis_common_pressure_first_record.json
python "$tool" "$cache/N320-primary.zip" "$ledger" Primary > "$cache/combined/replay_Primary.json"
python "$tool" "$cache/N320-half.zip" "$ledger" half --controls > "$cache/combined/replay_half.json"
python "$tool" "$cache/N352-spatial.zip" "$ledger" spatial --controls > "$cache/combined/replay_spatial.json"
python common.py "$cache"
python spatial.py "$cache"
python audit.py "$cache/combined"
```

For the additional historical extraction, [pins.json](pins.json) contains 45 Actions artifact IDs and SHA-256 digests. With the three release ZIPs still in the parent cache, place the pinned archives at `$cache/combined/<key>.zip` or use an authenticated GitHub CLI with read access while the artifacts remain available. Extraction also writes a human-readable `scanned.csv` in the cache. The compressed inputs in this directory allow the threshold search to be repeated after expiration.

```bash
python history.py "$cache/combined"
python audit.py "$cache/combined"
```
