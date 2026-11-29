# DRNAS-MATH 0.3 — native bridge

The bounded rational polynomial frontend adds simultaneous substitution (`sub`), partial differentiation (`D`) and a zero-integration-constant polynomial antiderivative (`I`). Output degree <=4; native ODE field degree <=3. No general integration, arbitrary coordinate dynamics transform, tensors or proof composition yet.

Run `python drnas.py --math research/navier_stokes/lyap_suite/math02/example_math03.json` from repository root. The translator submits an existing `genesis/invariant` task or `core` matrix PSD/PD task through the existing developer bridge, Controller, native engine and registered NHC. It does not create its own PASS or publish new verifier types. Existing proof memory is available for the translated task when explicitly configured. The receipt covers the translated task, not a formally certified AST translation. This is CLI integration, not a new Controller task kind. Runtime manifest unchanged.

Local frontend tests: six unittest groups; 121 exact symbolic substitutions/differentiations compared to SymPy and 121 polynomial antiderivative round trips. The actual CORE and GENESIS end-to-end tests in migration/check_math03_native.py require full checkout and remain pending. No claim of a completed native run.

Run `python -m unittest research.navier_stokes.lyap_suite.math02.test_math03 -v` and `python migration/check_math03_native.py -v` before merging.
