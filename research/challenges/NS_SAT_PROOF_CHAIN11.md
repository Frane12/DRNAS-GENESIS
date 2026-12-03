# ORCH11 — sequential NS proof research

User direction: make native DRNAS-SAT/UNSAT the mandatory logical interface between the Navier–Stokes research modules; run a sequential research cycle towards potential global regularity, without claiming a solution from finite tests.

## Executable increment

* The existing scheduler remains the only scheduled research workflow. On automatic runs it traverses five explicit stages, prioritizing the least-attempted routes and then the earliest stage, with native audited SAT selecting within the eligible tier. Every registered route must have exactly one stage; adding an unclassified route fails closed. Attempt counts are not proof progress.
* Every worker's result is transported in a source-pinned, scope-tagged, hashed RESEARCH_ONLY envelope. No raw worker result can become a theorem premise.
* A fixed exact-rational ORCH05 proof consumer replays the producer's base, claim and negation independently: check all expected rows, recompute rational proof/model, reconstruct the CNF, replay the native certificate, check source digest and unchanged scope/assumptions. Only an entailed scoped relation is imported by the next node. The catalog contains two three-node chains and negative/unknown controls. These are adapters to source-defined analytic premises, not imports of live legacy-worker results.
* CI executes the proof chain before the research worker. The new scheduled cadence is hourly after successful reviewed integration, not multiple parallel research schedules. Long worker runs are protected by existing concurrency.

## Research sequence

1. Consistency, necessary relations, exact witnesses.
2. Discovery and adversarial falsification; numerical or MHD analogies are not unforced NS proofs.
3. Harmonic, signed and absolute energy transfer.
4. Taylor/shell and IRS continuation, with explicit domains and norm-specific error ledgers.
5. Whole-space packet constructions and residual/critical-norm estimates.

Every pass retains UNKNOWN for open mathematical obligations. The next iteration may extend an exact adapter, strengthen a bound, or seek a counterexample; never declare a finite-catalog optimum universal. Neither SAT of a necessary relaxation nor UNSAT of a finite search establishes general regularity or blow-up.

## Open mathematical and engineering obligations

1. General typed equation/operator IR and independently replaying adapters for actual outputs of every legacy route; currently blocked, with only the fixed ORCH05 catalog admitted.
2. Uniform continuation criterion (e.g. finite time-integrated sup norm of vorticity), controlling all scales and nonlocal stretching, not merely a fixed spectral band.
3. Cover arbitrary admissible divergence-free R3 data, or prove a valid counterexample; periodic and restricted packet results are not transferable without a theorem.
4. Independent analytic review and NHC certification of the final proof. No fallback to CDCL, no automated theorem-memory promotion or main merge.

Research-only PR stacked on ORCH10; do not merge until parent chain and exact-head CI plus independent review pass.
