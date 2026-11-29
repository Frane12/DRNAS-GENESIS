# DRNAS GENESIS 0.26 — Universal Discovery Engine

Cumulative 0.25 package plus `discovery` engine in the existing offline dispatcher. Autonomous polynomial ODEs with rational coefficients: 1–4 variables, field degree <=5, candidate degree <=6 and at most 249 nonconstant candidate monomials. Structured JSON only. Candidate discovery uses the exact kernel of the Lie derivative map (SymPy); stability synthesis proposes nonnegative even-monomial polynomials via SciPy linear programming and rational reconstruction. Separate Fraction-only checker verifies every certificate. A claimed global Lyapunov stability proof uses proper positive definite V and nonpositive derivative; a global asymptotic claim additionally verifies that the largest invariant subset of the zero-dissipation set is the origin via coordinate elimination (LaSalle). This ensures forward global existence for the polynomial ODE. No general completeness claim for stability search, nonpolynomial invariants, or functional independence of invariant bases. Basis linear independence is a property of the computed nullspace, not part of the individual verifier. No new physical laws established.

## Reproduction

From `DRNAS_GENESIS_0_13`, install `requirements.txt` and run:

```
python benchmark_discovery.py
python benchmark_discovery_transfer.py
python run_all.py discovery example_discovery.json
python run_all.py discovery example_discovery.json --audit certificate_discovery.json
python run_all.py reasoning example_reasoning.json --audit certificate_reasoning.json
```

The CLI's outer timeout bounds individual requests; internal deadline checked between operations. Benchmark calls run directly; no hard external timeout on each benchmark instance. The LP is a proposal, not evidence; accepted certificates undergo exact checking.

## Results

52 distinct synthetic development tasks: 28 with discovered nonconstant first integrals, 16 with global asymptotic stability proved (8 via LaSalle coordinate elimination), 8 negative controls UNKNOWN. All 52 match panel expectations. 64 accepted individual certificates, 200/200 modified certificates rejected. Monomial-only invariants 0/28 on this deliberately coupled panel; fixed squared Euclidean norm with strict even-monomial dissipation 8/16 on dissipative tasks. These deliberately structured controls are not a benchmark against state-of-the-art solvers.

Additional frozen-engine transfer pilot: six Euler top angular momentum equations produce two linearly independent quadratic first-integral polynomials each; six sheared nonhyperbolic systems with known asymptotic stability remain UNKNOWN. 18 accepted certificates in the six Euler top cases (three each); all pass the independent checker. No additional tamper test for this pilot. Across both panels: 64 distinct tasks, 50 with discoveries, 14 UNKNOWN (8 negative controls and 6 missed stability proofs), 82 verified individual certificates. Methods and task families were selected by the assistant; program selects coefficients and verifies identities. This is synthetic developmental validation, not a blinded external test. Historical engines retained; only previous example verifier rerun, not full historical regression. No native CORE or GitHub integration.

Next: coordinate-invariant synthesis of mixed polynomial Lyapunov functions and sum-of-squares proof certificates; discovery of conserved currents for PDEs.
