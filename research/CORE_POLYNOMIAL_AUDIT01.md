# CORE polynomial audit 01 — 0.41.19 development candidate

Independent replay of candidate first integrals proposed by MathPhy Freedom.
The worker reconstructs the original typed polynomial ODE and candidate AST with
exact rational sparse arithmetic, without SymPy. It checks SI dimensions and
computes the Lie derivative, with explicit AST, term, degree and arithmetic bounds.
The receipt binds the request, producer output and each candidate by SHA-256.

EXACT_IDENTITY means the derivative is identically zero for the submitted polynomial
ODE with its named non-coordinate parameters held constant. EXACT_NONIDENTITY
means the polynomial is not identically zero; neither status implies any PDE,
global existence, physical claim or general stability. Unsupported expressions,
timeout and limits stay UNKNOWN. The parent research result remains UNKNOWN;
no automatic proof-memory writes or new NHC PASS type. The existing normalized
GENESIS child route is retained. The audit uses a reserved sub-budget.

Run: PYTHONPATH=runtime/core python -m unittest integration.test_polynomial_audit -v

This is a new bounded adapter, not an import of the archived YM packages. It is the
first incremental step toward auditable symbolic research; full NHC registration
and proof-memory eligibility are deliberately deferred. No native SAT or NS kernel
changes. CI and full regression results must be checked before merging.
