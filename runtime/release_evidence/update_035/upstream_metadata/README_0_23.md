# GENESIS 0.23 — typed Perturbation Engine

Cumulative offline release; preserves 0.22 engines. A typed registry of ten known methods, not unrestricted scientific reasoning. Each input is routed to all applicable implemented methods, others are marked NOT_APPLICABLE. New methods do not automatically apply to every historical task type. Unsupported types return UNKNOWN_UNSUPPORTED; insufficient method budget returns UNKNOWN_BUDGET. The dispatcher supplies an external wall timeout. Methods and model families selected by the assistant.

## Reproduce
From DRNAS_GENESIS_0_13, Python 3 with SymPy, NumPy, SciPy:
```
python benchmark_perturbation.py
python run_all.py perturbation example_perturbation.json
python run_all.py perturbation example_perturbation.json --audit certificate_perturbation.json
```
See perturbation_catalog.json for domains and prerequisites. Example linear task: {"kind":"linear","A":[[-1,10],[0,-2]]}. Example periodic task: {"kind":"periodic","w2":1,"epsilon":"1/5","omega":2}. Example horizon task: {"kind":"horizon","M":"1","C":"27/160"}. Closed task accepts previous junction fields. Linear matrices are rational 1..4 dimensional. Numerical periodic certificates are deterministic replay on the same software environment; cross-platform floating-point differences can require regeneration. Audit checks full replay, not an independently implemented general verifier. Exact Lyapunov identity and characteristic polynomial determinant checks, and independent polynomial root isolation checks for horizon classification are included.

## Results
157 input tasks, 153 reference checks, 157 complete replays, 157 deliberately changed top-level verdicts rejected. Two additional dispatch controls for unsupported types and insufficient budget. 46 linear tasks: 22 strict exponential stability certificates by Hurwitz and Lyapunov, 24 non-Hurwitz (includes marginal cases; not synonymous with unbounded instability). Symmetric part suffices for 4 stable systems and Gershgorin for 1. Linear panel constructed from known eigenvalues, not a blind benchmark. 12 Mathieu-type periodic tasks: 4 numerical growth, 6 numerical bounded, 2 inconclusive near boundary; determinant and agreement of DOP853 and Radau checked. 99 junction configurations replayed from 0.22: 78 closed, 12 two horizons, 3 extremal, 6 horizonless. For the 12 two-root cases, nonnegative static exterior test-scalar potential and conditional inner blueshift growth are compatible, not contradictory. For simple roots f'(r_h)=(4r_h-6M)/r_h^2; the inner magnitude kappa=|f'|/2. Example M=1,C=27/160: kappa*M=8.822753600783107; ideal amplitude factor exp(kappa*v) at v/M=10 has log10=38.31673204012149. This is only a fixed-background conditional proxy, not the amplitude for arbitrary sources, a full mass inflation simulation, or a prediction for a real black hole. Exterior potential f[l(l+1)/r^2+f'/r] >=0 for l>=0; does not certify stability of coupled metric or matter. Closed junction is a geometric check only. Related analysis: Cao et al., EPJC 84,507 (2024), https://doi.org/10.1140/epjc/s10052-024-12832-4.

## Limits
No nonlinear GR perturbations, tensor PDE, general quantum-vacuum model, automatic derivation of perturbation equations from arbitrary actions, native CORE or GitHub integration. No new physical theory. Previous constraint and junction examples replay verified. Results in perturbation_results.json; full prior release retained.
