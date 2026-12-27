# Configuration-time reconstruction on an active branch

Elementary consequence of the exact energy/enstrophy law, not a new continuum bound or forecast from a single initial field. For a smooth unforced periodic incompressible solution with U,Z>0, U'=-2νZ, Z'=2Y, c=Z/U, χ=UY/(νZ²), let L=log(ZU). Then L'=2ν c(χ−1). On a connected branch which satisfies χ>1 throughout, L is a strictly increasing configuration coordinate. Thus the exact change of physical time along the actual configuration path is

`t_b−t_a = ∫_[L_a,L_b] [2ν c(L)(χ(L)−1)]^(-1) dL`.

This does not determine the path c(L), χ(L) from a single starting state, does not work as a nondegenerate global clock across χ=1, and is not a uniform-in-ν estimate. One can split the trajectory into active branches or use the energy clock s=∫Z dt when Z>0. On a continuous active branch the sign of the physical-time derivative of the signed aug ledger agrees with the sign of d(aug)/dL. Locating a turn requires the actual signed derivative from the full equations and a bracket on the path (with separately validated spatial/time errors). A sampled turn is not a certified derivative-zero.

## Numerical reconstruction on the existing N192 samples

Using only U,Z,χ at the stored configurations t=2.78 through 3.50 in `N192_history_350.csv`, ν=0.0002, trapezoid quadrature in L of 1/[2νc(χ−1)] yields the following elapsed times. The known start time 2.78 is used to set the time origin. Sample times are used to order the fields and assess the error, not in the integrand. This is post hoc reconstruction, not an independent time prediction. All values are ordinary floating point, no interval control. The trajectory was not spatially converged.

| Stored t | Reconstructed t | L | f=L' |
|---:|---:|---:|---:|
| 2.78 | 2.780000000 | 2.525061025 | 0.744289185 |
| 2.84 | 2.839998175 | 2.569725583 | 0.744574733 |
| 2.90 | 2.899993416 | 2.614411876 | 0.745086711 |
| 2.96 | 2.959985582 | 2.659141088 | 0.746082382 |
| 3.02 | 3.019977379 | 2.703956014 | 0.747955101 |
| 3.08 | 3.079964611 | 2.748912826 | 0.750930175 |
| 3.14 | 3.139948536 | 2.794102645 | 0.755816651 |
| 3.20 | 3.199932874 | 2.839634100 | 0.762322662 |
| 3.26 | 3.259914027 | 2.885619443 | 0.771053448 |
| 3.32 | 3.319895868 | 2.932197654 | 0.782102238 |
| 3.38 | 3.379885502 | 2.979486089 | 0.794549574 |
| 3.44 | 3.439876797 | 3.027531069 | 0.807283362 |
| 3.50 | 3.499861839 | 3.076354339 | 0.820674967 |

Total stored elapsed time 0.720000000000, reconstructed 0.719861838887, difference -0.000138161113; relative absolute difference 0.019189%. This is a useful time-coordinate consistency check, **not** a deterministic time-to-turn predictor. A serious prospective experiment freezes a definition of events, derives local derivatives from the full projected NS vector field, generates paths across multiple predefined configurations, predicts event bracket in a chosen monotonic clock, and tests blind against future time and spatial controls. No reset of history or post hoc fitting. The near-zero-viscosity limit especially cannot be inferred by dividing through ν or from this one seed.
