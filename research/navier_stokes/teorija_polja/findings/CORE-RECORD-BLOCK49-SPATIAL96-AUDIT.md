# RECORD-BLOCK49 — completed 96 spatial audit
16 Dec 2026. New job 153350979147 run 49777187164 success, artifact 16996529649 (135279 bytes; service SHA256 14d2cc688cd9ad3e389f4f9a17c76f06635859fcf70d224444dd20eac062cdd4). Parsed actual RECORD_BLOCK49_FINAL log; archive not independently downloaded/rehashed. This job completed after initial check in this cycle. Prior 64 jobs 153350979170/153350979184 already audited, used for comparison only. Canonical identical input SHA 605d4c80fca1b409a3d4ea5c7be4c412b466ab30e448cd8e936f1d868b297874, source SHA 6ec4e500a120dfb632b808d3e527feaa713d0874e10f02d4da88870adc201635. 2105 accepted steps, Re960, ν=.015, τ_end=12, physical integrals on T³ side 2π. All 3 main jobs successful; not proof of hypothesis.

| first-record block | τ end 64 / 96 | D_j 64 / 96 | B_j(2) 64 / 96 | B_j(4) 64 / 96 | B_j(8) 64 / 96 |
|---|---|---|---|---|---|
| 1→2 | 4.959948 / 4.941721 | 263.009304 / 261.820741 | .03232811 / .03133524 | -.00587502 / -.00682115 | -.01289491 / -.01406517 |
| 2→4 | 7.728762 / 7.688358 | 319.002150 / 316.290154 | .12358763 / .12239283 | .01325721 / .00968569 | -.03149002 / -.03876103 |
| 4→8 | 10.401380 / 10.310352 | 628.755991 / 616.571993 | .18991197 / .19278912 | .05672667 / .05364161 | -.05073476 / -.06738019 |

Spatial signs agree on these panels. |B(8)| increases relative to base64 by 9.075%,23.090%,32.809%. D_j decreases 0.452%,0.850%,1.938%. 96 max |net_growth-.25|=5.013e-8, max |D_j-ΔE|=5.034e-5, max relative energy residual ~1.592e-7. Final Y/Y0 11.59048611 vs 11.35077875, final E/E0 .904090259 vs .905459674. Excellent time quadrature and balance agreement but spatial convergence not established; magnitudes of B8 move substantially. First crossings are endpoint-bracketed with linear interpolation, no proof of absence of within-step missed records.

## Exact diagnostic split (new arithmetic on existing recorded integrals)
For each block denote g=(∫(P-νX))/Y_j (actual numerical g, not rounded .25), I=ν∫X/Y_j, p_m=∫P_M(m)/Y_j. With full band m=0, B_0=g+.1 I and B_m=p_m-.9 I. Hence I=10(B_0-g), p_m=B_m+9(B_0-g), and removed signed production=(P-P_M) integrated/Y_j=B_0-B_m. All are dimensionless. Use exact logged g for each grid, no extra simulation.

| block | I 64 / 96 | p8 64 / 96 | removed signed production 64 / 96 |
|---|---|---|---|
|1| .01458252662 / .01606838125 | .00022936743 / .00039637141 | .26435305879 / .26567196303 |
|2| .03954356621 / .04981274872 | .00409918841 / .00607044500 | .28544454350 / .29374225359 |
|3| .09233145282 / .12796611429 | .03236354346 / .04778931048 | .30996789061 / .33017683032 |

The net B8 becomes more negative, but raw integrated production p8 is positive and rises on both grids; at 96 the ratio p8/(.9 I) grows .0274 → .1354 → .4149. Thus negative B8 does NOT imply decreasing raw nonlinear production or local high-band energy flux. It reflects the full weighted viscous term exceeding p8 in these panels; the relative production-to-loss ratio actually increases through the three records. The full X is not an exclusively high-band loss. No extrapolation to infinitely many records. All these differences are directly reconstructible from the same ledger, not independent measurements. This is a more precise target for full operator decomposition than claiming kinematic attenuation.

Formal R3 cut m_j=.00539083,.00679202,.00855741 on T³ includes all nonzero modes; upper formal cut above numerical support. B_formal=.2516067913,.2549812247,.2627966379. Formal deficits .25-B_formal negative, no R³ test, as warned in user PDF. Fixed m=8 does not approach this cut. Do not equate this band determinant P_M with RECORD-WINDOW projected-force H. Same physical TG branch, not independent validation across geometries.

Operational: verified 3/3 record jobs, no new dispatch. 128 archive already audited in orchestrator 5f477fc, no re-count; two intermediate Qdot sign reversals preclude claim of converged Qdot. Earlier in cycle b9bb366 documented fixed-energy instantaneous shear-coherence obstruction, distinct from these numerical diagnostics. No exhaustive workflow list, archive rehash, new RAW08, interval certificate, or R³ proof. Next priority: time-integrate true signed production and physical loss with commutator/pressure split on comparable record windows (including available 128 archive where possible), focusing on why production-to-loss ratio grows; avoid a duplicate campaign or claims from fixed cut alone. Global R³ OPEN.
