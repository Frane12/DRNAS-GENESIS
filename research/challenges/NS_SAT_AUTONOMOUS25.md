# ORCH25: nonlinear coverage and qualified research reward

ORCH24 CI run 46687705818 passed all three research jobs. Its 48-attempt
development comparison exposed two scheduling weaknesses: fixed search found
one material accepted-clock improvement (4.449% for small_mixed_control), while
adaptive search found none. All four adaptive UNKNOWN progress events came
from increasing the bootstrap cap. Neither policy admitted a new descriptor.
The recorded native resume extended 48 entries to 54 without duplicates.

## Cause and change

The old ranking placed unresolved descriptors ahead of accepted descriptors
before considering utility, except for exploration turns. It also rewarded
decreases in Xstar/b - 1 when b changed. Those are legitimate diagnostic
observations, but they do not establish smaller residuals or broader regularity.

ORCH25 retains the original operators and arithmetic, adds no analytic premise,
and changes only the search policy and its explicitly untrusted reward:

1. Evaluate all original seeds, then cover both legal finite Picard orders on
   every original seed that supports them. No descriptor name or known winner
   appears in this policy. The cold-start phase is finite and deduplicated.
2. Then alternate unresolved targets, accepted-clock optimization, and fair
   exploration. Empty groups lend their slots to the existing legal frontier.
   This prevents absolute unresolved priority from starving clock optimization.
3. Keep cap/excess/stage changes as diagnostics, with zero scheduling reward
   unless they lead to a new admission or a material accepted-clock reduction.
4. An unresolved residual reduction earns reward only against earlier results
   for the same descriptor and schedule controls (masks, caps, Young allocation,
   time endpoints and number of stages). Only the reference method may differ.
   The failed stage must agree, carried error and amplification H cannot worsen,
   and remaining dissipation reserve c cannot decrease. Compare with the best
   eligible previous F, and retain the existing 0.1% material threshold.

This residual metric is still a scheduling diagnostic, not a regularity result.
If the best earlier residual is zero, no residual-reduction reward is possible.
Changing a cap remains an available reviewed transformation; it is not forbidden.

## Comparison and validation

The frozen harness runs three policies: fixed breadth-first, the ORCH24 adaptive
ranking/reward, and ORCH25 balanced ranking/qualified reward. All use identical
source operators, original descriptors, legal candidate generation, 48-attempt
cap and 180-second wall allowance per arm. Every executed experiment still goes
through native CORE selection and admission, independent arithmetic replay and
the unchanged scoped proof gates. The wall budget includes setup and auditing;
an in-flight audited iteration may finish after the deadline and elapsed time
is reported. Different policies may have different audit costs.

Compare new_admitted_cases and exact best_by_case clocks across arms. Do not
compare aggregate rewards/material_events as though their definitions matched:
the old policies intentionally retain the old diagnostic rewards for an honest
baseline. The new policy separately reports diagnostic_events and
material_residual_events. Original NS_ORCH24_ITERATION output is the inherited
arithmetic-path log; the following NS_ORCH25_REWARD and saved result.json contain
the final scheduling reward. NS_ORCH25_SUMMARY is authoritative for this harness.

This is the same development panel that revealed the problem, not a blind
holdout or evidence of general superiority. There is deliberately no assertion
that the balanced arm wins, and no new admission is presumed. Tests cover cap-only
reward rejection, residual-comparability boundaries, full legal nonlinear probe
coverage, both scheduling groups receiving turns, and unchanged seed arithmetic.
Native CI additionally checks original-loader migration, fresh-process restore,
duplicate avoidance, and rejection of altered reward or operator identity.

## Integration and memory

ORCH23 and ORCH24 modules stay byte-for-byte unchanged, so their original loaders
can validate their checkpoints before explicit migration. ORCH25 recomputes all
arithmetic and rewards, retains task identity, parent/rule/depth and deduplication,
and drops old graph receipts and unavailable historical cost from learned policy
statistics. Unknown revisions fail closed. Memory is scheduling metadata only.

The existing workflow tests three arms plus balanced-checkpoint continuation on
PRs. After integration its existing hourly schedule continues balanced batches,
explicitly migrating ORCH23/24 memory where necessary. No extra recurring workflow
is added. This branch is stacked on PR #154; it does not change production before
parent and follow-up integration. General R3 regularity remains UNKNOWN.
