# The receiving material zone B: growth, inherited direction, fresh curvature and boundary exchange

FIZIKA FIRST. Global regularity OPEN. ¾D₃ untouched. Main baseline 0ce8923db51ecd0a4b33dff3343be175aeb58c5f, verified archive SHA-256 c977cac2ac4f4d32c59a4213a91e9a6f84447fcf91cc492acd556fff1d793e3f. This is a follow-up to the K5 chronology, specifically on the zone that actually gains enstrophy, not only the old core A.

## CORE — exact three-axis and temporal identity

On a smooth NS prefix use a fixed material region Ω(t), exact incompressible flow map, G=½∫Ω ω⊗ω, B=G′. Integrals can all be divided by the same full box volume in a periodic experiment. Let a=D_tω and b=D_t²ω, so B=∫sym(ω⊗a), B′=∫[aaᵀ+sym(ω⊗b)]. Full continuum b=−H_pω+ν[(ΔS)ω+SΔω+D_tΔω]. Thus partition B′ into acceleration square, pressure, viscosity; include a Galerkin and interpolation repair in a projected numerical state.

For any material record [s,t], τ=t−s:
```
G(t)−G(s)=τ B(s)+∫_s^t (t−r)B′(r)dr.
B(t)−B(s)=∫_s^t B′(r)dr.
```
The first is the exact temporal endpoint accounting, obtained by changing integration order. The second is a different observable. **The unweighted integral of pressure curvature is a change-of-slope contribution, not a direct change in G.** A growth matrix can be positive definite while the time-weighted pressure contribution is negative definite. This is not a contradiction.

Fix any unit e in physical Cartesian space (or a full symmetric test matrix). Apply the same linear test to every term and the endpoint tensor. This accounts for diagonal and mixed contributions once. If using a moving eigenframe for ordinary eigenvalue curvature, include rotation mixing; no eigenbasis rotation is needed for the fixed-frame matrix endpoint identity. A weighted pressure matrix negative definite means it decreases the calculated endpoint contribution along every **fixed** e, not every instantaneous rotating e, nor pressure alone determines growth.

For an exact material region the first-derivative enstrophy Gram budget is
```
B = ∫Ω sym(ω⊗Sω) − ν∑_j ∫Ω ∂_jω⊗∂_jω
    + ν∫∂Ω sym(ω⊗∂_nω).
```
Trace gives vortex stretching, molecular dissipation and signed viscous exchange, respectively. Proof: D_t(ω⊗ω)/2=sym(ω⊗Sω)+νΔ(ω⊗ω)/2−νΣ∂ω⊗∂ω. Reynolds transport for the material boundary and ∇·u=0 yields the equation. No advective crossing of an exact material boundary; a reselected spatial zone would need relative boundary transport. Internal signed viscous flux cancels exactly on the whole partition with common opposite orientations. This is not an additional dissipation withdrawal.

For each advected surface element N which initially includes quadrature area, the cofactor evolution D_tN=−(∇u)^TN. Thus the independent moving-face tensor quadrature uses ν sym(ω⊗(∇ω N)). For B shell inner face orientation is inward toward A; outer face points toward C. C has minus the outer face. Periodic outer domain faces cancel. These are enstrophy fluxes, not pressure work or kinetic fluxes.

## Archive-first finding

At the second record on all four previous grids, sharp B gains (6.632,8.540,8.540,9.561) enstrophy vs global gain 9.785; the apparent share 68%,87%,87%,98% changes with spatial refinement. On 64³ the sharp B receiver level goes 2.575→8.216→17.777; A continues to lose level over endpoints. The principal eigenlevels of B increase from record 1 to 2 on all four controls. No monotonicity throughout an interval is asserted.

Archived Simpson weighted second-record B pressure tensors on 48³ dt/2 and 64³ have eigenvalues (−15.1735,−13.7511,−13.3714) and (−12.9932,−11.7733,−11.3748). Their traces by birth cohort: 48³ (+5.7863,−6.0710,−42.0112), 64³ (+5.2625,−6.3300,−35.0738). The initial-source contribution helps the B receiver; the source born during the second record is dominantly braking on that same receiver. This is the opposite physical perspective from a positive late pressure trace on old A. Distinguish source location from receiver.

The archived 64³ second-record endpoint trace change +9.560736 splits into inherited starting slope +6.340135, acceleration-square +41.867987, pressure −36.141278, viscous curvature −.039372, projection/interpolation −2.462999, residual −.003736 (Simpson). On 48³ dt/2 the sparse Simpson residual +1.031119 is too large to certify a quantitative attribution; trapezoid residual +.506288. The sparse-node agreement at 64³ can be accidental, hence the dense accepted-step replay below. Both quadratures, every signed matrix, and the original source cohorts are retained in temporal_ledger.json.

## NEMESIS — dense replay without new physics or reinitialization

Replay the identical archived accepted RK4 velocity steps and material Sobol labels, with all original sample and hitting-event boundaries, and add diagnostic samples on every accepted step. No pressure-source cohort reintegration is needed for this check (total projected pressure from q_N independently reconstructed at every node). Reconstruct actual full material velocity/vorticity jet, compare every original archive node G/B/B′/pressure to prior values, separate signed first and second derivative terms. Use original 7168 weighted markers. Independent advected material surfaces: initial sharp nested cubes around original marker with half-widths .4 and 1.2, 12×12 and 20×20 Gauss quadratures on every face, carrying oriented area vectors on identical stages. Both surface estimates and volume-derived viscous flux are computed, and no reset at records.

Finite numerical defects remain explicit: first-derivative projection/interpolation correction B−Bstretch−Bvisc; curvature projection/interpolation correction B′−aaᵀ−pressure−visc. These represent discrete/continuum and interpolation mismatches, not new physical forcing. The volume-derived boundary term is Bvisc−Bdiss by identity on the sampled volume and is not an independent closure on its own; compare with direct moving-face quadrature. Source cohorts still use archive node quadrature (not densified). No assertion of continuum convergence from this replay.

## Dense results — 171 native diagnostic nodes (108+63)

Exact replay of original archived G, B, B′, total pressure, and Z at all 47 original nodes; maximum matrix difference 1.66e−11 (48³ half) and 5.23e−12 (64³). Both accepted record clocks unchanged. Maximum original-field Z difference 7.11e−15. This is a replay check, not a continuum certificate.

The second-record B endpoint gain is positive definite in fixed Cartesian directions: eigenvalues (+1.97050,+2.24625,+4.32368) at 48³ dt/2; (+1.92234,+2.13663,+5.50176) at 64³. Dense Simpson **time-weighted** pressure matrix eigenvalues are (−15.11929,−13.69251,−13.43564) and (−12.94209,−11.72124,−11.41996), respectively. Hence the same receiving material zone gains in every fixed direction despite braking pressure contribution in every fixed direction, at the temporal level of the endpoint identity itself. These are finite-grid results and the pressure contribution is not energy work.

### Second record: temporal endpoint traces
| control | gain | inherited slope | acceleration square | weighted pressure | weighted viscosity | weighted projection | measured residual |
|--|--:|--:|--:|--:|--:|--:|--:|
|48³ dt/2|8.54043|6.46298|49.79103|−42.24744|−.03090|−6.07718|+.64194|
|64³|9.56074|6.34013|41.91207|−36.08330|−.03912|−2.48666|−.08239|

Trapezoid weighted pressure −42.24216, −36.06567; residual +.64323, −.05513. Sparse-node integration error and finite projected/interpolated derivative mismatch must be separated. Dense slope-level unweighted residuals remain larger (+10.387 and +3.252), hence not claiming a resolved terminal slope. A large inherited positive slope accounts *kinematically* for 75.7% and 66.3% of the measured trace growth; this is not an independent source of energy. The exact endpoint increment minus inherited linear increment gives eigenvalues (−.10528,+.77862,+1.40410) and (+.76188,+1.03137,+1.42735). Thus the incremental fresh curvature effect is not spatially converged in every direction. Full gain and weighted pressure have robust opposite definite signs. The remaining matrix contribution is signed, not obtained from a sum of separate eigenvalue maxima.

### Second record: material enstrophy trace budget (no pressure term directly in G′)
| control | zone | measured gain | local stretch | internal viscous loss | volume-derived viscous exchange | projection/interpolation | closure residual | independent 20² face exchange |
|--|--|--:|--:|--:|--:|--:|--:|--:|
|48³ dt/2|A|−.18210|−.36418|−.00093|−.000206|+.17135|+.01186|−.000191|
|48³ dt/2|B|+8.54043|+9.89293|−.04263|−.003399|−1.11825|−.18823|−.002206|
|48³ dt/2|C|+1.14115|+.44029|−.00797|+.002828|+.69646|+.00954|+.002397|
|64³|A|−.19121|−.26671|−.00055|−.000189|+.07275|+.00349|−.000191|
|64³|B|+9.56074|+9.91323|−.05106|−.004003|−.18706|−.11037|−.002266|
|64³|C|+.50756|+.23664|−.00557|+.002606|+.27471|−.00083|+.002457|

On B, direct moving-face 12²/20² integrated flux agrees in sign and small magnitude (48³ −.002251/−.002206; 64³ −.002208/−.002266); volume-derived closure gives a slightly larger negative value. The latter is not an independently exact face measurement. Face orientation cancels across A/B/C by construction. The implicit volume quadrature residual and interpolation cannot establish exact flux amplitude; **REFINE**. The strong contrast between local stretch (~9.9) and the tiny *net outward* viscous exchange (~−.0023 to −.0040) is present on both controls. B does not grow through direct material import of enstrophy in this example. It grows through local stretching of its existing material particles, with pressure and velocity field jointly determining the strain. This says nothing against nonlocal pressure/velocity influence or energy transport. C has an appreciable projection correction relative to its gain; no universal mechanism inferred for C.

On B, the integrated stretching tensor itself is positive definite: 48³ eigenvalues (+2.12121,+2.41834,+5.35338); 64³ (+1.92656,+2.18015,+5.80652). The independent F and temporal checks preserve cross terms. No term is credited twice: the face flux is a competing estimate of the volume-derived exchange, and the first-derivative and curvature ledgers are two representations of the same endpoint change. Neither is added to the other.

**PASS (finite calculations):** replay matches, signs of fixed-direction endpoint gain, weighted pressure braking and local stretching, source-age signs at sparse archive nodes, and negative net B face/volume enstrophy exchange. **REFINE:** late spatial resolution (prior projected source/tail defects), quantitative sharp-volume quadrature, exact timing of core recovery, 64³ dt/2, terminal slope and all numerical residuals. Global regularity OPEN; no universal inference from two successful records.

Reproduce from baseline archive: extract original K5 opt09/labels and k5_history.py with these scripts, run python temporal_ledger.py, then python dense_material_budget.py k48half.json dense48half.json and python dense_material_budget.py k64.json dense64.json, python summarize_dense.py, python plot_B_ledger.py. All original and dense accepted node times retained. 
