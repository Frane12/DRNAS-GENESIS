# NEMESIS: combined receiving threshold, fall/rise signed audit

Reference interband commit 4a1b0a7b7c87a9778702ea93b7c7f5994ef1b0f2. Independently reprocessed 15 primary N320 Fourier fields plus three matching N320-half and three N352-spatial fields, with all ZIP and field SHA256 pins verified. No evolution. Full nonlinear projected enstrophy derivative from each field, independently against unprojected and archived tangent. All fields are periodic volume means (not R³). The diagnostic uses the original full T_e split from LOCAL_PRICE/DYNAMICS, including the signed middle contraction; this is **not the page235-only low split**.

## Frozen choices and normalization

ν=1e−8; U0=100.010016, Z0_full=1348.250064, Z0_half=674.125032. b=206.47816435042228 from the actual initial RMS G; F_*=F̃_*=b/4=51.61954108760557; K0=8, exponent s=.4; same choices on all three lanes. Set X=M_full/Z0_full, z=1+Z_full/Z0_full. These ratios are identical in the half convention. U′=−2νZ_full, Z_full′=2(P−D). M′ uses sampled contact Z≈M with 1e−12 relative floating comparison and positive true tangent; all chosen contacts are confirmed by the native history. Fnew and Fold derivatives are evaluated separately, and total F′ determines sign. Use original unlocalized B mask |B|²≤Z0_full/U0, speed cutoff √U0 z^.375, low mixed cutoff |A|²≤Z0_full, donor caps b z^.2 and b z^.5. Use padded original lattice 4cut (3,4,2) and full projected pressure in the clipped donors. No thresholds changed across controls.

## Sign sectors and complete primary prefix

At the 15 primary samples F′ ranges +30.4403541105 to +7396.51226037. All six control points are positive. All 6959 native discrete states also have increasing F, minimum discrete increments (primary,half,spatial) 0.00111554435,0.00054523918,0.00111554435. Thus **no sampled falling sector**. This is not a continuous sign certification: no opposite-sign bracket exists, but all 14 consecutive primary intervals remain unresolved with respect to possible hidden downward/upward excursions. Interval list in JSON. No assumption of monotone F for a general fluid.

| Sampled sector and quadrature | ∫w r_F | −∫w v_F | J_F |
|---|---:|---:|---:|
| F′<0, Simpson | 0 | 0 | 0 |
| F′≥0, Simpson | +0.002307823241695 | −1.690638829730422 | −1.688331006488727 |
| Full Simpson | +0.002307823241695 | −1.690638829730422 | −1.688331006488727 |
| F′<0, trapezoid | 0 | 0 | 0 |
| F′≥0, trapezoid | +0.002268185164878 | −1.683923553106928 | −1.68165536794205 |
| Full trapezoid | +0.002268185164878 | −1.683923553106928 | −1.68165536794205 |

Sampled sector sum equals full integral exactly at nodes; no interval sign bound. No numerical judgment on compensation of the positive −v_F contribution on falling episodes is possible from this dataset. The rising threshold's negative motion term overwhelmingly dominates the small positive physical extreme integral, so net negativity alone is not proof of intrinsic braking. Active fraction .33471 at t0, zero on quadrature grid by .06: F=402.3232, sampled gmax=400.7950. Terminal F=408.1425894, sampled gmax=402.7081532. These are grid maxima and empty sampled masks, not spatial supremum certificates.

## Common controls

| t | r_F N320 primary | r_F N320 half | r_F N352 | w(r_F−v_F) primary | N352 |
|---:|---:|---:|---:|---:|---:|
|.03|.01468949116|.01468949116|.05225438674|−48.16062580|−48.13107325|
|.04|−7.90948066e−8|−7.90948066e−8|−7.90903538e−8|−30.23001235|−30.22916860|
|.06079715863|0|0|0|0|0|

The matched Z′ and F′ agree extremely well (maximum full-field Z′-archive discrepancy ≤2e−11, common F′ spatial differences ≤1.1e−11), but the individual r_F split at .03 differs by .03756489558 spatially, far beyond strict 5e−7. **No strict spatial promotion** for this residual. The six controls are point diagnostics, not full-interval integrated controls. The algebraic flux/low/mid/high split residual ≤4e−15; good algebra is not spatial convergence. Original accepted native trajectory gate remains unchanged.

## Quadrature defection, separate from sample sign

Exact weighted total entropy identity, before low and middle subtraction:
∫ w(q_F−D_r−D_a−v_F)+∫w′ E_F=Δ(w E_F).
Simpson: weighted full flux .5736153961137144; weighted radial 6.74008144260164e−8, angular 2.052555900823957e−8; weighted v=1.6906388297304218; memory −∫w′E=.22018828162993606; Δ(wE)=−1.3367177072976453. Measured residual −.00049409587537208.
Trapezoid residual +.00171824194664727. Difference between Simpson/trapezoid J_F = −.00667563854668. Unweighted raw entropy residual +.00050054962329593 (Simpson), +.00086102084603668 (trapezoid). These are combined spatial/collocation/time-sampling/trajectory defects; no independent direct time tangent for this run, no decomposition into rigorous isolated bounds. The previously archived record_price calculation uses page235 split, do not mix it into these signed residuals. The primary numerical rows were independently re-integrated with elementary irregular Simpson and trapezoid in a separate implementation, reproducing all six numbers.

## Reproduce

Read `combined_threshold_fall_rise_readback.json` for all 21 rows, constants, pinned files, exact sampled interval list and balances. `combined_threshold_fall_rise_readback.py` wraps the executed core diagnostic function to reproduce from immutable local release ZIP and prior `../nemesis_common_pressure_first_record.json`. Run with lane Primary, then half or spatial --controls; retain original artifacts. No new evolution required. The exact executed measurement function was used on all states; the CLI wrapper was assembled for reproduction.

**Verdict:** no sampled fall, no certified sign between nodes, individual spatial residual gate not satisfied, complete weighted upper on arbitrary R³ evolution unproved. ¾D₃ untouched. Global regularity OPEN.
