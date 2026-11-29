# GENESIS 0.24 — Universal Method Engine, first prototype
Retains 0.23. New typed, finite portfolio infers continuous A, discrete B, or second-order M,D,K structure from JSON keys. No natural-language parsing. Positive definite mass required; matrices up to 4x4 input (lift up to 8x8). Rational strings or integers only. Positive definite energy proof, first-order lift, Cayley transform, continuous Lyapunov synthesis, quadratic Hurwitz/Schur test, rational spectral witnesses. Independent certificate verifier uses Python Fraction, exact elimination and positive definite checks; it checks proof validity, not the provenance of search trace. Stable means strictly asymptotically/exponentially stable in the appropriate time domain. Not strictly stable includes marginal cases. UNKNOWN is not proof. Outer dispatcher timeout; individual expensive operations are not preempted inside the engine.

Reproduce in DRNAS_GENESIS_0_13 with SymPy:
```
python benchmark_universal.py
python benchmark_transfer.py
python benchmark_fresh_transfer.py
python run_all.py universal example_universal.json
python run_all.py universal example_universal.json --audit certificate_universal.json
```
110 synthetic tests (72 stable, 38 not strict), all exact independent proof checks; 220 corrupted proofs rejected (payload and hash). Identity energy alone proves 12 stable cases; continuous Lyapunov 36, Cayley + Lyapunov 24. Negative results: 18 quadratic tests, 20 rational spectral witnesses. Initial Euler transfer test solved 13/18, five UNKNOWN; final 18/18 after known quadratic Schur criteria. This is development regression, not blind. Fresh transfer panel 48 separately generated cases, results recorded. Cubic algebraic counterexample remains UNKNOWN. No nonlinear perturbations, arbitrary PDE, quantum gravity, discovery of new mathematical methods or natural language input. No GitHub integration. All models, methods and generator designed by assistant; program selects and executes proof paths. Previous perturbation example replayed through dispatcher, not entire historical suite.
