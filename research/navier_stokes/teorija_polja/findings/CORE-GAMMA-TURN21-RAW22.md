# CORE-GAMMA-TURN21 / RAW22 — moving threshold and direct NSE derivatives

2026-12-13. GAMMA-TURN21 PR #421, run 49128346449: the three archive jobs completed successfully. Native job was still in progress at the time of this note; the PR is not merged. The results are descriptive and conditional, not a regularity proof.

For q=F/B, B>0, the full projected nonlinear NSE identity is q'=A_b+A_a-D=C_b(gamma_b-gamma_*) when C_b>0. Here gamma_*=(D-A_a)/C_b. At a zero of C_b, use the undivided rate. Archived diagnostics from LIFETIME19 were reanalysed without a new integration. The reported aggregate adaptive sign count is 3684/3711 (99.27%) on overlapping, related windows, not a blind validation or a certified future remainder. Maximum reported identity defect 1.6653345369377348e-16. The threshold did not exceed 1 in the analysed samples. A secondary K=16 renewal on N64 appears at about 2.972, but not on N96; it is not spatially converged.

## RAW22 — new local direct operator check

Use the existing dealiased projected periodic Galerkin solver, seed17 adverse initial field. Let f=u_t=R(u), g=R'(u)f, j=R'(u)g+R''(u)[f,f]. Compute these directly by Fourier–Leray projection of the differentiated rotational nonlinear operator and viscosity, rather than finite differences in time. For a fixed spectral weight P, E_P= <u,Pu>/2 and its derivatives are <u,Pf>, <f,Pf>+<u,Pg>, and 3<f,Pg>+<u,Pj>. Differentiate F=qB to obtain q', q'', q''' by quotient recursion. Compare acceleration and jerk with the independently written advection form of the differentiated nonlinearity at the same states (common f and g used in the operator comparisons). The exact identities apply to smooth solutions and the Galerkin ODE; the tests below are finite-dimensional floating point checks.

Three local runs: N32, nu=.005; N32, nu=.2; N48, nu=.005. dt=.01, T=.1. Sample t=0 and .1, K=4 and 8: 12 related state-scale pairs. Compare Taylor increments with new RK4 short evolutions using four substeps from each sampled field.

| h | Max absolute quadratic prediction error | Max absolute cubic prediction error | Correct signs, quadratic/cubic |
|---:|---:|---:|---:|
| .02 | 2.7770640465797896e-5 | 5.779090214988718e-6 | 12/12, 12/12 |
| .01 | 3.8138785449235227e-6 | 3.7983779017491254e-7 | 12/12, 12/12 |
| .005 | 4.99858102712635e-7 | 2.4356439174669405e-8 | 12/12, 12/12 |

Max absolute rotational/advection discrepancy for q'' = 4.440892098500626e-16; for q''' = 3.552713678800501e-15. These are operator-form discrepancies, not continuum solution errors. No interval Taylor-remainder bound, no independent initial-condition family, no general high-frequency convergence and no R3 certificate. The finite-step comparison also has RK4 error. The cubic predictor is not uniformly more accurate on every individual sample. No claims concerning global regularity. Reproduction: [raw22.py](../evidence/CORE-GAMMA-RAW22/raw22.py), Git blob 5a7994a5e81decfeaee1fd4604d6f67c083af9a0. Run with --n 32 or 48 --dt .01 --T .1 --nu .005 or .2 --out result.json as specified above. Local raw files were not yet uploaded; SHA256 of script f559c27db7bc8cc867e0ae75b57e8ac042adff09f8365d57f0b153f554bb3cc0. The independent Gamma PDF companion ZIP could not be located; its reported 942/944 prediction count is not independently reproduced here.

Next: certify an interval bound on q''' or q'''' with B bounded away from zero and a full spectral tail/continuum error budget; retain near-zero-reservoir and failed renewal controls.
