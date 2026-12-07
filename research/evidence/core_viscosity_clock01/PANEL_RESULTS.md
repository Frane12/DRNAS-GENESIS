# Completed viscosity panel — 2026-12-07
54 completed periodic 3D runs, each to t=0.8, 41 samples each, 2214 samples total. Source SHA256 6bd6df2122c4baea2771721dbcc284586de27c9e234ec1be206cf6298e8f2bf4 (Git blob 98acef58719d96d8379fcbcdcafea9acd696a1a8), same as executed local sweep.py. Run panel_runner.py for the full panel, with NumPy 2.3.5 and SciPy 1.17.0. This source is adapted from #296, exact original source commit 6e67c7c54f9d12b87a824ffcf93231e2b15e77a0. All cases are periodic, not a whole-space evolution. No continuum error bounds.

- Base #296 and asymmetric displaced mixed vortex: 24^3,32^3,48^3 for all six viscosities 1,1/2,1/4,1/8,.08,1/16. Targeted 96^3 for 1/8,.08,1/16, both families, dt=.005.
- Independent fully 3D trigonometric family in README: 32^3 dt=.005 and 48^3 dt=.0025, all six viscosities.
- Samples every .02. Strict sampled maximum brackets are adjacent samples on either side of the sampled maximum, not certified continuum event intervals. Sign crossings are adjacent samples of a rate, not certified sign for an entire interval.
- Full spectral pressure Hessian from the same Galerkin field, global P and nu Q, vorticity peak material rate, axial strain source, viscous strain and vorticity terms separately, rotation and pressure at the sampled maximum of lambda_max(S), threshold radius/height and grid index changes recorded. Grid maxima need not be continuous maxima. No circulation measurement or numerical near/far pressure split. The latter is the separate whole-space analytic lemma in README.

| viscosity | base sampled M maximum (96^3 if available, else 48^3) | asym sampled M maximum (same) | trig global Z' crossing (48^3) |
|---|---|---|---|
| 1 | decreasing | decreasing | decreasing |
| 1/2 | decreasing | decreasing | .08–.10, after negative-to-positive at 0–.02 |
| 1/4 | decreasing | decreasing | .38–.40 |
| 1/8 | .16–.20 | .24–.28 | .62–.64 |
| .08 | .38–.42 | .46–.50 | no crossing by .8 |
| 1/16 | .52–.56 | .64–.68 | no crossing by .8 |

Global Z decreases at all sampled rates for base and asym; local vortex turnover must not be identified with global enstrophy turnover. For trig nu=.5 the signed global Z' values on 32^3/48^3 are:
| t | 32^3 | 48^3 |
|---|---:|---:|
| 0 | -0.125 | -0.125 |
| .02 | +0.2887092050 | +0.2886863199 |
| .08 | +0.1362304058 | +0.1362379612 |
| .10 | -0.3108420105 | -0.3108008150 |

At base 96^3, nu=.08, t=.4, pressure contribution to axial sigma at grid peak = -.445135, whereas pressure contribution to growth of global sampled maximal strain eigenvalue at a different grid point = +1.322630. The local sign does not control the global supremum. At asym 96^3, nu=.08, t=.52, material peak rate -.046577 with pressure contribution to sigma +.929034 and viscous strain contribution +.064033. At the grid point this is decay despite positive pressure assistance. No causal ablation claim. Asym peak bracket at nu=.08 changes from .54–.58 on 48^3 to .46–.50 on 96^3; exact peak tracking unresolved. At trig nu=.25 48^3 gives two sampled maxima, 32^3 one, not robust evidence for two physical peaks. At trig nu=1/16, 32^3 sampled M peaks near horizon but 48^3 does not; censored/underresolved.

| grid | runs | max relative energy endpoint quadrature residual | max relative Z endpoint quadrature residual | max high-mode enstrophy fraction |
|---|---:|---:|---:|---:|
| 24^3 | 12 | 0.0013683744 | 0.0016495443 | 0.0030382708 |
| 32^3 | 18 | 0.0013697423 | 0.0016510810 | 0.0016484197 |
| 48^3 | 18 | 0.0013697423 | 0.0016510810 | 0.0000580380 |
| 96^3 | 6 | 0.0000089329 | 0.0000727394 | 0.00000000009666 |

Residual is endpoint difference using trapezoidal sample integration, not a certified discretization error. No new 128^3 runs. The high-resolution trig sweep remains open. Independent exact Fourier computation gives the initial refeeding mechanism and the analytic R^3 localization argument in README.

Native original CORE verified source binary hashes and independent model/DRUP certificates:
- https://github.com/Frane12/DRNAS-GENESIS/actions/runs/47880331027 — 10/10 (6 SAT, 4 UNSAT), 645 rational log identity checks, 129 energy controls, 150 finite combinations, artifact 16086843412.
- https://github.com/Frane12/DRNAS-GENESIS/actions/runs/47881182322 — 6/6 (3 SAT,3 UNSAT), exact rational Fourier derivative classifications, artifact 16085909346.
No CDCL fallback observed in reported methods. These are finite formulas, not continuous integrability certificates. All traces and the executed source were also archived separately as DRNAS_CORE_viscosity_clock01.zip (local research bundle).

Global regularity UNKNOWN. No registry or main changes.