# NS-SAT Optimal Recharge: exact finite-panel certificate

## Scope and reproducibility

This is an exploratory periodic (\mathbb T^3=(\mathbb R/2\pi\mathbb Z)^3) Fourier-polynomial initial-data panel, not a proof of global regularity, not a dynamic counterexample, and not a continuum certificate over variable fields. Fourier norms use the spatial average (Parseval). All input frequencies include their conjugate partners; 6, 8, 12 representatives mean 12, 16, 24 signed nonzero modes. Every generated quadratic output is evaluated, including outputs outside the initial support (no Galerkin removal).

The 32-field panel includes variation of geometry (integer shears), amplitudes, phases and both transverse polarizations. Its seed fields were chosen by exploratory floating-point search and rounded to rational values; the floating-point search is **not** the verifier. `optimal_recharge.py` recomputes every result using exact Python fractions, independent projected Lamb and projected advection convolutions, verifies incompressibility, conjugacy, zero nonlinear mean, triad connectivity and nonlinear energy conservation. It independently evaluates the Boolean CNFs and checks every RUP step in the UNSAT traces. Run:

```sh
python3 optimal_recharge.py > panel-replay.json
cmp panel-replay.json panel.json
```

The previous reported 64, 729 and 6561 cases could be located in the original conversation, but exact support and polarization data are absent from its visible text. The linked source scripts were named ns_sat_test.py, ns_recharge_sat.py and ns_fourmode_sat.py; the originals were not found in the repository or Library search. Therefore prior counts and minima (H>0 counts 184 and 1224; reported minima 320680231/331152000 and 1050121987/1092038400) were **not independently reproduced**. The report itself says SymPy DPLL2 on enumeration-derived CNFs, with no independent UNSAT certificate; not DRNAS CORE.

## Exact viscosity optimization

Write U=2E, A=||Δu||², C=||c||²=A−Z²/U, P=<a,b>. Nonlinear energy conservation gives <u,b>=0, so <c,b>=P.

δ(ν)=1−4νP/B+4ν²C/B; H=P−νA. For a fixed field with P>0, B,C>0, strict positive H requires 0<ν<P/A. The infimum is obtained by evaluating δ at min(P/(2C),P/A). If P/(2C) is greater than or equal to P/A, that boundary infimum is unattained; the checker respects strict H>0 and emits a rational viscosity strictly below the boundary for each qualifying threshold. This analytic quadratic minimization covers **all positive real viscosities** for each of the 32 fixed fields, rather than a viscosity grid. It does not cover intervals of amplitudes/phase/geometry.

The exact energy identity H=B/(4ν)−νZ²/U−δB/(4ν) is checked for each extracted witness. No extra dissipation budget is assumed.

## Results

| Threshold δ≤ε | Number of qualifying fields (existence of some ν with H>0) | verdict for this finite panel |
|---|---:|---|
| 9/10 | 23 | SAT |
| 3/4 | 22 | SAT |
| 1/2 | 22 | SAT |
| 1/4 | 11 | SAT |
| 1/10 | 0 | UNSAT |
| 1/100 | 0 | UNSAT |
| 0 | 0 | UNSAT |

Strongest case, finite panel id 14: δ=402453349282914623043689271971428224431/2773563263615447183584948580226241405196 ≈ 0.14510336; ν=106575163925552545393557/123046204851807526036000 ≈ 0.86613938; H/P=8681291476250378021/61523102425903763018 ≈ 0.14110620. This is a genuine smooth solenoidal periodic initial field with strict instantaneous H>0. Local existence yields a true NS solution locally; it demonstrates that an instantaneous universal δ>1/4 is false in the periodic setting, but says nothing about indefinite recharging or the proposed cumulative estimate. No claim is made for localization to R³ here.

## CNF and certificate protocol

Five binary variables select one of 32 exact rational fields. For each threshold the CNF blocks each index for which no ν satisfying both conditions exists (rational algebra above). SAT models are checked against each clause and physical scalar identity. UNSAT cases contain all 32 blocking clauses and 31 RUP derivations to the empty clause, checked by ordinary unit propagation. This is a table encoding and deliberately keeps the arithmetic verifier independent from the Boolean proof. It must not be interpreted as a complete polynomial encoding of nonlinear PDEs.

The initial exact enumeration and RUP proof use no CDCL or external solver. Native DRNAS CORE replay was subsequently completed for both panels, as detailed below. The independent enumeration/RUP proof remains reproducible without CORE.

## Open

A continuum box proof for amplitude/phase parameters, exact δ=0 exclusion outside the panel, and the time-integrated feedback/regularity problem remain open. No static ε lower bound alone gives the required cumulative estimate.

## Independent ID14 recheck and exact temporal derivative

`check_id14.py` is separate from the generator (SymPy literal raw vectors, direct projected advection, exact triple Fourier vorticity stretching). It confirms the strict H>0 and δ<1/4 using direct residual norms, independently of the primary Fraction implementation. `id14-check.json` records output.

`tangent_id14.py` evaluates exact full NS tangent w=b−νa; differentiated Lamb b_t=P(w×ω+u×curl w) agrees exactly with differentiated projected advection. No output clipping. w has 62 nonzero signed modes, b_t has 190 nonzero signed modes (191 output frequencies including zero). δ′(0)=−4.663396524176299, H′(0)=−427988.3915471627, B′/B=−13.897684671582791. At this witness alignment improves while absolute enstrophy production excess starts decreasing. This is a true instantaneous NS tangent, not an integration or cumulative bound. Exact fractions are in `id14-tangent.json`.

## Adversarial support expansion and native CORE 0.1.2 replay

Four optimized rational candidates with 8/12/16/32 positive representatives were obtained by adding dominant nonlinear output modes to the previous 8-mode witness, then optimizing amplitudes and complex phases via an analytic gradient and exact viscosity optimization. Floating exploratory code is `adversarial_search.py`; exact replay is `expanded_exact.py`, which uses the original exact dual-convolution verifier. The initial gradient is compared with a directional finite difference. No floating-point result is the certificate.

```sh
python3 expanded_exact.py > expansion-replay.json
cmp expansion-replay.json expansion.json
```

| Signed mode count | δ at strict H>0 | H/P | all generated outputs | outside-input nonlinear B fraction |
|---:|---:|---:|---:|---:|
| 16 | 4.1145345317e-2 | 0.00100000 | 75 | 3.80119223e-2 |
| 24 | 2.4937903042e-3 | 0.02120192 | 131 | 2.36516644e-3 |
| 32 | 4.8562839957e-5 | 0.02293988 | 189 | 3.73329478e-5 |
| 64 | 2.8694441911e-5 | 0.02295443 | 411 | 4.11707321e-6 |

All input coefficients are specified in `expanded_exact.py` as Gaussian-rational coefficients in the original integer transverse bases, x/1000. Supports are triad-connected modulo conjugacy, all modes are nonzero and both projected advection and Lamb calculations agree identically. Some modes are very small compared with the dominant wave, so this is not evidence that all modes have substantial energy. The exact minimized δ for the fixed 32-representative field is strictly positive and below 0.00003 with H/P≈2.30%. This refutes any blanket instantaneous loss floor of 0.01 in the stated periodic setting. It does NOT prove that losses can approach zero arbitrarily or remain small dynamically.

Expanded table (all real ν, four fixed exact fields):
| threshold | qualifying fields | table status |
|---|---:|---|
| 17/20 | 4 | SAT |
| 3/4 | 4 | SAT |
| 1/2 | 4 | SAT |
| 1/4 | 4 | SAT |
| 1/10 | 4 | SAT |
| 1/100 | 3 | SAT |
| 0 | 0 | UNSAT |

The original 7 and expanded 7 CNFs were replayed on native DRNAS CORE version 0.1.2 from source commit `012315d0a62443667aad69fe0dd42c72dd375630` of Frane12/DRNAS-SAT, with its documented `bash core/build.sh`, `python3 core/run.py CNF CERT --seconds 5 --audit-seconds 5`. All 14/14 returned the expected status. 10 SAT models (constant_model or fusion_elimination) and 4 UNSAT certificates (structural_GF2) were independently accepted by CORE's `verify.py` (second separate replay). Native evidence and SHA-256 manifests are under `native_core/`. The standalone table proof/RUP remains included as a separate independent route. No CDCL fallback was invoked. These are tiny table formulas, so this is validation of exact arithmetic + Boolean evidence, not solver performance evidence.

The earlier separate 108-witness report was found in the prior conversation: it claimed 4096 three-mode complex-coefficient configurations, 1240 H>0 and δ′<0, and 108 also δ″<0; it used numerical evaluation and SymPy DPLL2, linked sandbox-only ns_signed_dynamic.py and ns_dynamic_test.py. The exact mode/basis parameters and source files were not retrieved by repository/Library searches, so those results are not independently reproduced. New exact temporal tests should not be called a reproduction of those 108.
