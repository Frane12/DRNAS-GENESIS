# GENESIS 0.25 — Universal Reasoning Engine

Retains version 0.24 and its previous engines. New `reasoning` CLI accepts rational structured JSON (no arbitrary expressions or natural language). Input dimension 1–3 for polynomials, degree <=8, <=128 terms. Linear systems use existing 0.24 typed input bounds. Search steps/deadlines are checked between operations; external dispatcher supplies wall timeout.

Methods: exact Bernstein box positivity with subdivision; even-monomial positivity; square factor extraction; rational negative witnesses; quadratic Lyapunov synthesis from linearization with certified higher-order bounds on a box; bounded Macaulay linear-combination search for polynomial inconsistency; Routh–Hurwitz after optional Cayley transformation. All accepted certificates use a separate Fraction-only verifier, no SymPy. Nonlinear claims are local asymptotic stability of the equilibrium, not stability of the whole box or global stability. A sufficiently small Lyapunov sublevel set lies inside the box. Algebraic inconsistency is proved by sum of polynomial multiples = 1; failure is UNKNOWN, not SAT. Linear non-strictly-stable includes marginal stability. No general nonlinear instability or arbitrary real quantifier elimination.

Reproduce from DRNAS_GENESIS_0_13 (Python + SymPy):
```
python benchmark_reasoning.py
python benchmark_reasoning_transfer.py
python run_all.py reasoning example_reasoning.json
python run_all.py reasoning example_reasoning.json --audit certificate_reasoning.json
```

Basic development panel: 87 runs, 63 distinct tasks; 84 accepted certificates (60 distinct), 3 UNKNOWN; 168/168 corrupted certificates rejected. All 24 constructed nonnegative polynomial cases proved (single unsplit Bernstein test 0/24), 12 negative witnesses, 12 nonlinear local stability certificates, 12 algebraic inconsistencies, 24 linear classifications. Nonlinear proof: identity energy 4/12, synthesized Lyapunov 8/12. The transfer pilot inadvertently repeated inputs (11 distinct of 22); archived. Revised transfer panel: 22/22 distinct verified tasks, including 18 three-variable cases and four Duffing oscillators. Combined main and revised transfer: 109 runs, 85 distinct tasks, 82 distinct accepted certificates and three distinct UNKNOWN. The old cube-root eigenvalue limitation now classified via exact Hurwitz determinants. Prior examples preserved, historical full regression not rerun. Inputs and methods designed by assistant; solver chooses within fixed portfolio, does not invent new theorems. Synthetic developmental tests, not independent blinded validation. Not integrated into native CORE or GitHub.

Next: nonlinear nonhyperbolic equilibria (e.g. x'=-x^3), general real satisfiability, stronger SOS certificates, and transfer to physical field PDEs.
