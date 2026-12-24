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

No CDCL fallback or external SAT solver is used in this audit. The CNFs are ready for a separate DRNAS CORE replay (`python3 core/run.py formula.cnf proof.cert --seconds 5` from DRNAS-SAT after `bash core/build.sh`). No native CORE replay is claimed unless its log is supplied separately. The independent enumeration/RUP proof remains reproducible without CORE.

## Open

A continuum box proof for amplitude/phase parameters, exact δ=0 exclusion outside the panel, and the time-integrated feedback/regularity problem remain open. No static ε lower bound alone gives the required cumulative estimate.

## Independent ID14 recheck and exact temporal derivative

`check_id14.py` is separate from the generator (SymPy literal raw vectors, direct projected advection, exact triple Fourier vorticity stretching). It confirms the strict H>0 and δ<1/4 using direct residual norms, independently of the primary Fraction implementation. `id14-check.json` records output.

`tangent_id14.py` evaluates exact full NS tangent w=b−νa; differentiated Lamb b_t=P(w×ω+u×curl w) agrees exactly with differentiated projected advection. No output clipping. w has 62 nonzero signed modes, b_t has 190 nonzero signed modes (191 output frequencies including zero). δ′(0)=−4.663396524176299, H′(0)=−427988.3915471627, B′/B=−13.897684671582791. At this witness alignment improves while absolute enstrophy production excess starts decreasing. This is a true instantaneous NS tangent, not an integration or cumulative bound. Exact fractions are in `id14-tangent.json`.
