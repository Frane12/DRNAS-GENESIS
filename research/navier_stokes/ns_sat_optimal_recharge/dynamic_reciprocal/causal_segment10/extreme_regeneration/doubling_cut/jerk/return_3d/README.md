# JF2 / R5: 3D periodic pressure and two real sampled record returns — FAIL gate retained

Reference e0df980b, JERK_FEEDBACK.md and jerk/RECHARGE.md. This is a new adverse numerical witness, not continuation of the accepted N320 fields, not a certified continuum solution on R³, and not a global regularity result. It is an unforced incompressible Fourier-Galerkin trajectory on [0,2π]³ with spatial means, zero mean velocity and genuine z dependence. The initial analytic field and the horizon were frozen before the pilot (protocol.txt); the underlying known shear/passive-scalar example is perturbed once at initial time, not during the trajectory. ν=0.001, ε=0.005, initial u=(sin y+ε sin z, ε sin x cos z, 0.48 cos(6x−0.8 sin y)+cos(x+4 sin y)); b=.03, c1=.045, c2=.035. No physical D3 budget is used.

Three evolutions from t=0 to T=12.8:
- pilot 24×120×12, Δt=.04;
- half 24×120×12, Δt=.02;
- spatial 32×192×16, Δt=.02.
Strict two-thirds projection and full rotational Leray RHS, RK4. Native full spectra saved at .08 (pilot) or .04 (controls); no reset. Time contacts located by Hermite interpolation of sampled Z,Z′; at nonnative event nodes interpolate the velocity coefficients with native evolution tangents. Event times are numerical, not interval-certified.

On the frozen half path: initial Z=9.184089, first return to initial record 0.882224632; first nontrivial peak t=2.842168981, Z=13.25173607; trough t=6.583164752; second return t=11.702143563; at T=12.8, Z≈16.245653, X≈1.7689. Pressure rms ≈0.078031 at second return, ≈0.13281 at T. On the spatial path return t=11.697459249 and X(12.8)≈1.7631; nonzero pressure also present.

## Frozen same-trajectory quadrature

The table uses identical half trajectory and T=12.8; Δt_q denotes the maximum quadrature node separation before event splitting. Grid translations are fractions of a cell. In every case integrate the *same* original signed observable with full d_F, paid m, threshold F(t), w, and all prior returns; no consumption of 3D3/4. The jerk formula uses the temporal jet of the Galerkin trajectory. R5 includes both F′ traces and the signed Stieltjes atom. The independent direct, entropy, and original K-m balances all use the full G of the field. The derivative of pressure is independently obtained from Poisson and the longitudinal Leray component.

| Spatial quadrature | Δt_q | direct Γ | JF2 | R5 | storage |
|---|---:|---:|---:|---:|---:|
| 36×168×16, unshifted | .08 | .18938803 | .49255491 | .49189132 | .16927500 |
| 48×256×24, unshifted | .08 | .16611154 | .06110405 | .06012510 | .17051467 |
| 48×256×24, unshifted | .04 | .17279975 | .25364102 | .25271870 | .17069746 |
| 48×256×24, shift (.37,.19,.53) | .08 | .16909810 | -.00538805 | -.00522982 | .17092608 |
| 96×192×16, shift (.25,.37,.19) | .08 | .17085054 | .13320925 | .13253993 | .17112611 |
| 96×192×16, same shift | .04 | .17050823 | .08547763 | .08505384 | .17115808 |

On the last lane direct minus storage ≈−0.00064985; JF2 minus direct ≈−0.08503060, R5 minus direct ≈−0.08545439. **No convincing monotone convergence of the independently integrated jerk expression.** Dense and shifted control of the temporal sharp-mask Hessian is needed. It would be false to report the approximate sign of the individual temporal quadrature as a physical contradiction or claim closure. The independent direct and storage estimates agree far better than JF2, but still are not a strict absolute 1e-6 PASS.

At the second return F′ jump ≈+0.0097302, actual atom W0 h_F ΔF′ ≈+0.13964754 on the last lane. The left/right trace algebra with that atom agrees to absolute ~2.3e-15 across lanes. Omitting it moves the R5 answer by precisely that atom. At the return itself on the finest same-path lane Γ_direct≈−0.01411847, Γ_R5≈−0.10306544. Final T has Γ_direct>0. Boundary algebra is correct, integrated quadrature is not certified.

## Actual evolution controls — FAIL

At T=12.8 relative H² discrepancy between pilot and half =0.0010141571; half vs spatial =1.31902288. In particular neither meets the original 1e-6 gate. Full pressure Poisson/Leray check is separate; in the spatial lane at T=12.8 the relative gradient discrepancy is ~1.01e-15, but the projected time-force leakage relative to full G_t is ~0.28263. That is a Galerkin high-mode residual, not an omitted pressure term. Do not equate the Galerkin jet to the unrestricted PDE jet. On the spatial lane (48×256×24, .08) Γ_direct≈+.32515619 and Γ_R5≈+.16389794 at same T. This differs substantially from frozen half and does not certify continuum convergence. Keep the failed witness and all negative results; do not lower resolution gates or change perturbation to fit.

## Reproduce

Python 3, NumPy/SciPy. Commands and parameters:
```sh
python run.py pilot 24 120 12 .04 12.8 .08
python run.py half 24 120 12 .02 12.8 .04
python run.py spatial 32 192 16 .02 12.8 .04
python audit.py half half_q 36 168 16 0 0 0 2
python audit.py half half_dense 48 256 24 0 0 0 1
python audit.py half half_shift 48 256 24 .37 .19 .53 2
python audit.py half half_xdense 96 192 16 .25 .37 .19 2
python refine.py half half_xdense2 half_xdense 96 192 16 .25 .37 .19
python audit.py spatial spatial_q 48 256 24 0 0 0 2
python controls.py
python pressure_check.py
```
For common-grid temporal comparison subset half_dense by (panel,t) from half_shift before calling report.py; data archive includes that subset. Each diagnostics JSON records all values used, including full G_t, quadratic terms, jerk, pressure, flux, jumps and spatial leakage. Native state arrays can be regenerated from the scripts (not committed; large binary outputs). The early pilot Z history, dt/2 and higher spatial history are archived. Subsequent refinement must resolve *both* dynamics and the correlated space/time mask error before a strict conclusion.
