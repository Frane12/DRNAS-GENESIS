# NEMESIS: common full pressure-memory observable, accepted first record (45 actual raw Fourier fields)

Scope: **numerical sampled diagnostic on the same accepted periodic/Galerkin trajectory**, not an R^3 continuum certificate and not the final P_remaining partition. No new evolution. Raw exact ZIP source https://github.com/Frane12/DRNAS-GENESIS/releases/tag/drnas-accepted-first-doubling-52281715495 ; every original ZIP and all 45 coefficient SHA-256 verified against the source status/history. All three native controls retain identical accepted initial fields and history. See FRESH_PRESSURE_DUHAMEL_COMMON_OBJECT_AND_MEMORY.md for the common analytic functional Rsharp and its bounded paid difference from R_N on R^3.

Spatial measure: periodic normalized volume mean, actual native mode lattice (3,4,2) and full untruncated Fourier pressure evaluated by dealiased product FFT on compatible grids; no pressure fitted from the scalar ledger. Existing frozen earlier diagnostic h0=2, R0=S0=3, h=2(M/Z0)^(1/4) and w=1/(1+log(M/Z0)). Low output and low donor/high output are the two disjoint earlier spectral pressure sectors, with all remaining high-output high-high stress (HH-high). The later full 8a1c8e partition with ultra-high, old/fresh, dyadic and far physical-space R^3 kernel requires its own frozen constants/periodic adaptation; HH-high is NOT the final P_remaining.

### Same observable and separate diagnostic

| lane | ∫w P_h | ∫w D_h | B_mem Stieltjes trap | Rsharp direct pressure-memory trap | HH-high−B_mem diagnostic | endpoint+D_h expected Rsharp, before tiny Galerkin correction | closure defect |
|---|---:|---:|---:|---:|---:|---:|---:|
| Primary | 19.196886985193803 | 0.000006776157448268932 | 100.94960653698514 | -81.75271955179134 | -102.15460273927015 | -81.57519644486226 | -0.17752310693115148 |
| half | 19.19688698519288 | 0.000006776157448268934 | 100.94960653699927 | -81.7527195518064 | -102.15460273928436 | -81.575196444874 | -0.17752310693446058 |
| spatial | 19.196886985187483 | 0.000006776157331481157 | 100.94960653073699 | -81.7527195455495 | -102.15460273365002 | -81.57519643360487 | -0.17752311194468925 |

Both direct pressure-minus-record memory and endpoint-plus-selective D3 are the SAME mathematical observable Rsharp, subject to the actual signed native Galerkin correction, and should agree in a certified continuous time evaluation. The 15-node sampled Stieltjes quadratures have about -.1775 closure defect; the conditional rate quadrature gives +.19233. Neither is certified and the rate assumes active-record behavior on the sampled points. No inference of continuum/cumulative sign from temporal quadrature alone. Source rows retain all actual derivative and pressure signs, scalar endpoints, sampled actual record M, three-term partition defect, independent spatial IBP difference, and native truncation correction. The primary HH-high turns positive at short initial samples and is negative on later samples, illustrating why the signed terms must remain. Direct spatial three-term partition max absolute defect <=2.28e-13; independent non-polynomial IBP discrepancy up to ~9.93e-4. These are separate from physical/time quadrature and the finite-periodic model limitation.

Run (for lanes N320-primary, N320-half, N352-spatial) with Python 3, numpy, scipy:

    python3 nemesis_common_pressure_first_record.py N320-primary

Outputs all 15 direct signed rows with the exact archived field hashes. The accompanying JSON includes all 45 rows, source/workflow scope, three trapezoid summaries, 8-node comparisons and max deviations. No new NS evolution. 3/4 D3 untouched. Global regularity OPEN.
