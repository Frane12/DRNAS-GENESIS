# DRNAS POWER-CLOSURE13 — 2026-12-13

## Scope and reproducibility
Unforced incompressible 3D Navier–Stokes on periodic [0,2pi]^3, volume-normalized L2 norm. Full nonlinear rotational form with Leray projection, strict 2/3 componentwise dealiasing, RK4, random smooth divergence-free mean-zero initial field, seed 13, initial E=0.5. Run `python research/power_closure13/power_closure13.py` (NumPy and SciPy). T=0.1 in all cases. Cutoffs K=2,4,6. The random initial conditions differ between resolutions; this is not a spatial convergence study.

## Analytical result
Let l=P_<K u, h=P_>=K u, H=||h||2, F=H²/2, A=||P_>=K Leray[(l·grad)l]||2. The exact split energy identity for smooth periodic solutions (and the corresponding Fourier Galerkin dynamics) is
```
F' = -<h,(l·grad)l> - <h,S(l)h> - nu ||grad h||2².
F' <= A H + (sigma - nu K²) H²,
sigma = sum_k |k| |l_hat(k)| >= sup_x ||grad l(x)||op.
```
Pressure vanishes in the energy pairing. Low-on-high and high-on-high advection cancel by incompressibility and periodicity. The bound also holds for smooth decaying R³ solutions using a suitable bound on the strain. This is not a global regularity theorem.
The integral occupation bound is int_0^T F dt <= E0/(2 nu K²). For threshold F>=c nu²/K, the time measure is <= E0/(2 c nu³ K). The high-frequency dissipation tail tends to zero by integrability, strengthening this to o(1/K) for a fixed finite-energy trajectory; it does not exclude short intermittent bursts.
The amplitude inequality H' <= A - (nu K²-sigma) H holds for H>0. A sufficient conditional barrier at H*=c nu/sqrt(K) requires both sigma<=theta nu K² and A<c(1-theta)nu² K^(3/2), 0<=theta<1. Not established uniformly.

## Executed numerical results
| N | nu | dt | states (time x cutoff) | E(T) | total energy balance defect | max split identity residual | min inequality margin | violations | sigma<nu K² |
|---|---|---|---|---|---|---|---|---|---|
|24|0.02|0.005|63|0.4841252527064211|8.224967947348394e-8|1.682681771697503e-16|0.22217259911228232|0|0|
|32|0.02|0.0025|123|0.484443433839096|2.142940461191678e-8|2.2898349882893854e-16|0.1909540176608211|0|0|
|32|0.005|0.0025|123|0.4960367666476336|5.390513398498276e-9|2.203098814490545e-16|0.19553736619921344|0|0|

Violation threshold: margin < -1e-10. Energy balance defect uses trapezoidal integration. Differential diagnostics use the semidiscrete RHS, not finite differences. No interval certification.
| N | nu | K | F(0) | F(T) | max sigma/(nu K²) | positive J samples | integral F | bound |
|---|---|---|---|---|---|---|---|---|
|24|.02|2|.3888309362|.3746455806|38.6535|21|.03817098425|3.125|
|24|.02|4|.05982107736|.05760744476|108.3569|21|.005844793587|.78125|
|24|.02|6|.001494607276|.002031529397|95.0973|21|.000165056054|.3472222222|
|32|.02|2|.3691746433|.3532356096|44.1680|0|.03611060921|3.125|
|32|.02|4|.05185358568|.04818121215|111.0070|27|.004968138245|.78125|
|32|.02|6|.001306178612|.001822800804|93.4698|40|.000145313503|.3472222222|
|32|.005|2|.3691746433|.3639814050|177.2622|0|.03665336006|12.5|
|32|.005|4|.05185358568|.05136642408|444.0279|27|.005128251408|3.125|
|32|.005|6|.001306178612|.002058958273|373.8791|40|.000155176475|1.388888889|

## Interpretation and open blocker
309 sampled inequalities, zero violations, but **zero certified viscous-dominance samples under this conservative sigma bound**. This failure is failure to establish a sufficient condition, not proof that the actual strain always dominates viscosity. The large positive margins show that the inequality is loose. The high-band energy increases even while total energy decreases. This is a small periodic Galerkin/DNS-style experiment, not a resolved turbulence study, no R³ approximation, no spatial/temporal convergence certificate, no proof of regularity. Next candidate: measure the signed, h-weighted deformation -<h,S(l)h>/H² and direct transfer <h,-(l·grad)l>/H², along with the exact dissipation quotient, then develop noncircular bounds. Do not equate finite-energy decay or short occupation with exclusion of finite-time concentration.
