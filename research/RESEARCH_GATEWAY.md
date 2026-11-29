# Research Gateway 1.0 — experimental researcher interface
```sh
python research_gateway.py --capabilities
python research_gateway.py --file research/gateway_examples/navier_stokes.json --validate-only
python research_gateway.py --file research/gateway_examples/navier_stokes.json --seconds 600
```
The input preserves arbitrary JSON research context, a brief, assumptions, phases, native tasks, exact parameter axes, dependencies, conditional execution, and resource budgets. Native tasks are validated before computation. Unknown native fields are rejected, never silently discarded. Context is archived, not automatically interpreted as executable equations; the researcher or assistant must explicitly bind executable mathematics to registered native task fields. Unsupported mathematics needs a new adapter and verifier. The gateway returns full native responses, evidence hashes, explicit skipped/unfinished cases, and a researcher feedback packet with the original context and capabilities. A new request may cite its previous dossier hash. No claim from an unregistered prototype or user metadata is trusted. Nested portfolio/campaign evidence remains in full native responses; phase gates currently use direct native claims. This gateway is an additional CLI and does not modify the checksummed runtime.
