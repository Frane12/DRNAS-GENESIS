# Physics first — temporal order of preturn responses

Continuation of 3f3824ff. No new simulation. No regularity or singularity criterion; only signed mechanisms and existing physical records.

## 1. Exact relationship and limits of a precursor

On a smooth full Navier–Stokes path use Z=∫|ω|²/2, F=∫ω·Sω, D=ν∫|∇ω|², Y=Z'=F−D, R=F/D.
On a positive growth excursion D>0, F>D and

    R'/R = F'/F − D'/D
          = (log(F/(2Z)))' − (log(D/(2νZ)))',
    Y' = D R' + D'(R−1).

Thus the relative advantage of production can start falling while absolute growth still accelerates. The equality R'=0 marks balance of **relative rates**. The equality Y'=0 marks balance of **absolute rates**. Only Y=0 marks instantaneous enstrophy stationarity.

If D'>0 on a complete positive-growth excursion, at any interior R crest Y'=D'(R−1)>0; at any interior Y crest R'=−D'(R−1)/D<0. Moreover the last global R maximum on the excursion precedes every global Y maximum (D strictly increasing), and the Y maximum precedes the final zero. This ordering is conditional, not universal; for nonmonotone D it can fail. The signals do not guarantee a later zero or provide a universal time horizon.

The earlier geometry balance N'=2(G−ν∥Δω∥²), G=∫S:(BBᵀ−BᵀB), B=∇ω, controls the future D. The two pressure contractions in F' and G' sample different directions. In particular neither sign alone determines R' or Y'. At a genuine turn the entire signed balance is still required.

## 2. Existing native 3D histories

Read 11,690 archived rows across three trajectory exports (one Taylor 96³, one scene-2 64³ multi-vortex, one shear 64³), not counting the other Taylor export which shares the same earlier trajectory. SHA256 of each history.csv is in results.json. No smoothing, fitted thresholds or selection by amplitude: every maximal run of sampled Y>0 is included. Two adjacent sampled nodes bracket each sign crossing; a run truncated by the last sample is censored, not a completed turn. Maxima are sampled, not exact continuous times.

Native diagnostic checks:
    Y=P_mac−D
    Ydot=Pdot_mac−Ddot
    Pdot_center=stretch2+pressure_signed+visc_omega+visc_strain+R_center
    Pdot_mac=Pdot_center+R_mac.

The first two close exactly on the archived rows and the full Pdot decomposition closes within 2.23e−16. This is number-by-number reconstruction of the **stored diagnostic**, not an independent time-step/PDE certificate. R_center and R_mac are kept, not relabeled as pressure or omitted. The previous spectral Taylor controls use different data and ν=.02, so are not merged as same trajectories.

| Trajectory / excursion | sampled R crest | sampled Y crest | Y positive→nonpositive bracket | fraction of positive Ddot nodes |
|---|---:|---:|---:|---:|
| Taylor96 first | 1.330437 | 4.763163 | [7.053426, 7.071707] | .900929 |
| Taylor96 second | 8.439476 | 8.477407 | [8.868911, 8.888068] | 1 |
| scene2_64 first | .537692 | .865462 | [2.398178, 2.413164] | 1 |
| shear64 censored | .905496 | no completed event | Y=+.690316 at t=4 | not applicable |

Observed R crest → Y crest → Z crest on all three completed excursions; the sampled R and Y maxima are respectively 5.741/2.309, .429/.392, 1.875/1.548 time units before the sampled Z maximum. First Taylor Ddot sometimes negative, so its order is observed, not a consequence of the strict monotone-D theorem. Relative slope was measured directly from Pdot*D−P*Ddot, not inferred from future peak positions; the first Taylor has two negative-going R' crossings before the first exit, not just one. In the censored shear the ratio starts falling by t=.91615, but no Z turn by t=4; this rules out interpreting a falling ratio as an immediate reversal. Censoring does not establish that it never turns.

The decisive common **sampled balance** is that Ddot>0 around each Y crest. At those sampled crests F'/F versus D'/D are:

- Taylor96 first: .56859 vs 1.13208.
- Taylor96 second: .41014 vs .47289.
- scene2_64: .74579 vs 1.77353.

D consumes relative advantage faster even when F itself grows. On the scene2 first excursion Pdot has no positive-to-negative crossing at all, including at the Z turn: Pdot=.26131, Ddot=.39819 on its last positive Y row. This is not a shutdown of production but a loss of its margin over cost.

## 3. Timing of pressure and actual full fields

Taylor96 first complete excursion: early R crest 1.330–1.359 (pressure contribution still positive); signed pressure contribution to Pdot changes positive→negative at [4.518796,4.536713], **before** Ydot positive→negative at [4.763163,4.780192], while Pdot does not turn negative until [5.048066,5.064693]. The pressure flip does not precede the earliest relative signal. On the second excursion and on scene2_64 pressure is already negative at entry with no such crossing in the run. There is no common pressure-sign-flip rule.

The full saved fields needed around the first Taylor pressure flip were found independently of the scalar table: at 4.3535038 and 4.9649106, with earlier full snapshots at .0285507 and 2.8217370. Eight total full fields from Taylor96 and scene2_64 were read directly, SHA256 recorded in native_geometry.json. Native pressure p is retained. The centered velocity is the mean of adjoining positive MAC faces; diagonal A uses native face differences, off-diagonal centered differences. Hessian H has nearest-neighbor second derivatives on its diagonal and mixed centered first differences off-diagonal. These choices reproduce the archived −⟨ω,Hω⟩ at all eight nodes with maximum absolute mismatch 5.71e−7 (float32 stored fields). They do not reconstruct an unavailable continuum trajectory.

The following five columns evaluate the literal contractions from the prior **continuum** G' formula using those discrete tensors (centered B, J, and finite-difference Laplacians). They are native spatial diagnostics, not a discrete derivative identity: finite differences do not obey the exact continuum product rule. No summation of these five is claimed to give the actual discrete G' or its onset time. Centered Z differs from native MAC Z; this difference is recorded as well.

| t | deformation | rotation | pressure geometry | heterogeneity | viscosity | actual stored pressure contribution to Pdot |
|---:|---:|---:|---:|---:|---:|---:|
| Taylor 2.821737 | 78.473 | −10.770 | −21.473 | −2.465 | −6.692 | +.039060 |
| Taylor 4.353504 | 2455.135 | −509.810 | −271.105 | −185.365 | −292.129 | +.142160 |
| Taylor 4.964911 | 5463.983 | −955.363 | −1026.783 | −471.439 | −641.575 | −1.486466 |
| scene2 .017278 | 1084.263 | −196.140 | −469.360 | +61.538 | −2.162 | −2.565055 |
| scene2 .203761 | 1214.337 | −225.997 | −479.666 | +22.590 | −26.261 | −2.783586 |
| scene2 .379184 | 1686.423 | −288.791 | −560.115 | −51.450 | −59.680 | −3.450715 |
| scene2 .585824 | 2645.488 | −401.497 | −712.249 | −117.823 | −138.694 | −4.434760 |

No numerical comparison of magnitudes across unlike physical units; the last column belongs to Pdot not G'. Pressure geometry is negative on all eight sampled full fields. In Taylor it is already negative at the earliest available field while the pressure contraction in Pdot is positive, up to 4.3535. Both are negative at 4.9649. In scene2 the two signs are negative in all sampled fields; the sign of spatial heterogeneity changes before its R crest, which is not the Taylor chronology. No assertion about unseen times, independence of repeated fields, spatial/time convergence of these native diagnostic magnitudes or universal sign.

## 4. Conclusion

Observed common signal is a **loss of relative growth margin** before loss of absolute growth, not a universal pressure reversal or loss of production. It is an upstream kinetic balance diagnostic. For these histories, pressure, rotation, local redistribution and viscosity contribute different feedback sequences behind it. The scene2 trajectory is the useful contrasting case: no pressure sign flip and production still increasing at the final turning point.

Next mechanism discriminator: along completed and censored intervals track actual spatial zones, weighted neither by a new regularity gauge nor by an invented receiver, and distinguish migration of the B principal directions from redistribution of the pressure Hessian source. Existing snapshot chronology brackets only specific events; for the remaining intervals we have scalar traces but not enough full fields for all tensor onset times. Missing values remain missing. No global proof is claimed.
