# DISCOVERY-X4–X6 (research replays)

These files are the unchanged local research prototypes. The registry pins each source and input by SHA-256 and the controller runs a new snapshot within its existing shared deadline. The only supported public tasks here are the four fixed research_replay module IDs. X6 has two sequential stages and no saved result files are inputs.

| Module | Scope |
|---|---|
| DISCOVERY_X4_PDE | Smooth periodic scalar 1D PDE identities; five fixed test equations; not global PDE regularity. |
| DISCOVERY_X4_NS3D | Fixed 14-amplitude Galerkin system, energy identity and positive enstrophy derivative witness. |
| DISCOVERY_X5_NS3D | Fixed finite Galerkin quartic/sextic functional synthesis, independent rational auditor and lower-bound witness. |
| DISCOVERY_X6_NS3D | Compact-support scaling obstruction and finite numerical Fourier truncation checks; not a continuum regularity proof. |

Run from repository root, using a JSON task such as {"kind":"research_replay","module":"DISCOVERY_X5_NS3D"} with runtime/core/integrated.py --task task.json --seconds 180.

The scientific assertions are those of each original prototype and its embedded or independent auditor. A successful replay has research_state=COMPLETED, status=UNKNOWN, verified_claims=[], physical_validation=false, memory.write=NOT_STORED. It is not a centrally certified PDE proof. Future NHC integration must define typed task and certificate schemas, independent checkers, claim scopes and mutation tests. The X6 numerical Fourier stage is not an exact proof.
