# CAPTURE01 — passive synchronized flags

RESEARCH_ONLY. Standalone periodic T³ Fourier-Galerkin reference implementation of the full unforced incompressible nonlinear velocity equation (rotational form, Leray projection, 2/3 mask, RK4). Does not change the dynamics; not yet wired into drnas.py or NHC/NEMESIS. Normalized spatial means, domain [0,2π]^3, E(0)=0.5. All times and quantities are nondimensional.

C=(P-D)/(2Z), F=∫C, F_log=0.5 log(Z/Z0), F_positive=∫max(C,0). Pdot is the directional derivative of P along the actual truncated RHS. pressure, stretch2, visc_Pdot and Pdot_residual compare to the continuum identity; the residual is NOT assumed negligible, and includes truncation and diagnostic quadrature/alias effects. geom_D uses a floor at zeros of |ω|; omega_max is grid-sampled, not a certified supremum. Shell E,J,D are disjoint, J signed. E_error, Z_error are instantaneous semidiscrete balance residuals, not global numerical error. Near-zero sign transitions are susceptible to roundoff (especially Beltrami). No bound on continuum regularity is claimed.

Run from repository root:
```sh
python research/navier_stokes/teorija_polja/capture/capture.py --case beltrami --n 16 --T .2 --out capture-out/beltrami
python research/navier_stokes/teorija_polja/capture/capture.py --case tg --n 24 --T 4 --dt .02 --out capture-out/tg24
python research/navier_stokes/teorija_polja/capture/capture.py --case tg --n 32 --T 4 --dt .02 --out capture-out/tg32
python research/navier_stokes/teorija_polja/capture/capture.py --case random --n 24 --T 1 --out capture-out/random24
```

Local first runs, 2026-12-18, ν=.02:
| case | N | T | dt | C min | C max | max Z | F(T) | sampled C +→− | sampled Pdot +→− |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Beltrami | 16 | .2 | .01 | -.02 | -.02 | .5 | -.004 | none | roundoff |
| TG | 24 | 1 | .01 | -.06 | .205306 | 1.851618 | .105294 | none | none |
| TG | 24 | 4 | .02 | -.250891 | .205427 | 2.606875 | .073209 | 2.54 | 2.62 |
| TG | 32 | 4 | .02 | -.227201 | .207876 | 2.589021 | .073274 | 2.44 | 2.60 |
| random 17 | 24 | 1 | .01 | -.279854 | .020988 | 5.794059 | -.107217 | .41 | .46 |

Largest instantaneous energy residual 6.94e-17, enstrophy residual 1.78e-15, F versus log discrepancy 2.15e-5. Beltrami analytic relative enstrophy discrepancy 4.45e-16. TG and random Pdot continuum residuals up to 2.31 and 9.08; not a validated pressure-term decomposition on these grids. Three nontrivial observed C reversals precede Pdot reversals, contrary to a universal earlier-Pdot precursor. These are sampled Galerkin trajectories and not spatial convergence, universal YOYO, or proof. Next: matched refinement and separate Galerkin truncation versus quadrature effects, track Ddot and Cdot, compare with existing solver. The signed cumulative flag is exactly the log norm ratio for smooth solutions; obtaining an a priori upper bound independent of resolution remains open.
