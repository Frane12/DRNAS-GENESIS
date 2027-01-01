# Temporal NEMESIS: one material particle, full three-direction handoffs
2027-01-01. Same nonplanar periodic four-mode initial field, ν=.01, and particle (0,π/2,0) from bf32d630, 349b5f57, 7855a73a. Actual periodic Fourier Galerkin evolution; NUMERIČKI, not continuum certification or global R³ result. ¾D₃ untouched. No forcing, no reset.

## Reproduction
`material_three_direction_run/trajectory.py` integrates u_t=Π(u×ω)−νL u, simultaneous particle x'=u(x,t), RK4. Exact rectangular 2/3 spectral dealias. Canonical full pressure Hessian for each finite field is independently reconstructed by padding to grid PN≥4K+1, Fourier stress p=−kᵀ T̂ k/|k|² with all product frequencies up to 2K; no discarded pressure modes in diagnostic. The Galerkin RHS itself has its retained cutoff, so actual discrete component rates are evaluated independently via D_tA and D_tω of the same field and compared to PDE rates. All three eigendirections of S simple along sampled path (minimum gap .792893), full pressure trace retained. Each J matrix antisymmetric before any absolute value.
Commands:
```
OPENBLAS_NUM_THREADS=1 python trajectory.py --N 32 --dt .005 --output N32_signed.json
OPENBLAS_NUM_THREADS=1 python trajectory.py --N 32 --dt .0025 --output N32_half_signed.json
OPENBLAS_NUM_THREADS=1 python trajectory.py --N 48 --dt .005 --output N48_signed.json
```
All 51 diagnostic values per trajectory archived. Initial exact signs independently reproduce bf32d630. Rejected coarse direct convolution K=3,4 controls at t=.5 had projection residual .445/.524 and are NOT used as physical evidence. Independent dealiased FFT controls improve that substantially.

## Result: initial weakening is real, but growth can recover
At N48, t=0,.1,.2,.3,.33,.4,.5 the actual material local growth Y=D_t(|ω|²/2) is:
 .9, .7140432153, .5509712232, .4631991825, .4570998255, .4836340772, .6213451047.
All sampled values positive. Early weakening and then recovery, contrary to an asserted inevitable reversal from just Y'<0. Effective stretching a drops from .2 to .100669 at .33, recovers to .121189 at .5. W goes 5→5.5882941391. Global Z goes 3.5→3.9339700637 (and initially dips near t=.1). The strongest eigenvalue increases 1→1.339367; its vortex share decreases .20→.0855568 (all sampled intermediate shares decrease). Middle eigenvalue .207107→.242218, its share .682843→.796614. Compressive share .117157→.132417 at .3, then .117829 at .5. Thus no need for the strongest orientation to be restored in this finite example: other directions and true relative alignment evolve.

## Full cumulative signed component ledger
Order: compressive, middle, strongest stretching. J_ij positive means transfer into i from j in the moving strain basis, not spatial mass flow. Integrated on same particle t∈[0,.5] via trapezoid on 51 diagnostic nodes, N48.
| Signed source | compressive | middle | strongest |
|---|---:|---:|---:|
| Actual energy change w_i²/2 | +.03633911 | +.51874968 | −.26094171 |
| Own stretching | −.46203304 | +.43232450 | +.36904748 |
| Direct viscosity | −.00014350 | −.03573405 | −.00928343 |
| Full pressure frame exchange | +.26614098 | −.01224574 | −.25389524 |
| Intrinsic rotation frame exchange | +.23530032 | +.13973125 | −.37503157 |
| Viscous frame exchange | −.00294366 | −.00526875 | +.00821241 |
| Integral physical rate | +.03632110 | +.51880721 | −.26095036 |

Pressure J_12=+.33695001 (middle→compression), J_23=+.32470427 (strongest→middle), J_13=−.07080903 (compression→strongest). Hence middle is effectively a pressure pass-through, with *negative* net pressure transfer, despite its large gain. Rotation J_12=+.21315377, J_23=+.35288502, J_13=+.02214655. The middle grows principally from own stretching and net intrinsic rotation transfer, not a net pressure subsidy. Pressure redistributes but is not a new scalar enstrophy source. Strongest direction loses because its combined handoffs exceed its positive own stretching. This is a material-direction mechanism; no inference that the whole spatial fluid obeys the same order.

## Controls
N32 dt/2 vs N32: max Y actual difference 1.04e−9; N32→N48 max Y actual difference .001034 (includes coarse projection residual), max W diff .000121 and max a diff 1.80e−6. N48 actual vs full PDE total Y projection residual ≤3.29e−6, max three-direction rate residual ≤1.70e−6; N32 corresponding directional max .001132. Integrated actual-rate quadrature closure at N48 max 5.76e−5 using .01 sampling (not a certified bound); no exact continuum claim. All cumulative signs stable across the three controls. Data shows direct viscosity of a single directional component can be temporarily positive even though the full physical dissipation law is unchanged.

NUMERIČKI: actual finite periodic reorganization, local Y falls and reaccelerates with rotating component handoffs. DOKAZANO only the analytic identities and exact t=0 signs. OPEN: long-time same-fluid regeneration, universal physical mechanism, A/B upper bounds, global regularity. Next examine multi-zone handoff and full material history with the same signed distribution, including reversal examples and counterexamples. No ¾D₃.
