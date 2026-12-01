# ORCH24: measured, integrated autonomous research

The ORCH23 controller could resume without duplicate tasks, but its first three
successful refinements changed clocks by only approximately 1e-29. Nonlinear
Picard references were a separate campaign. This change joins the controller to
that reviewed operator family, reports actual research yield, and compares an
adaptive scheduler with a fixed breadth-first candidate order.

## Mathematical scope

Original ORCH22 descriptors and their fingerprints remain unchanged. The thirteen
baseline seeds are recomputed by the original operator, with eight conditional
admissions. A task may use coarse heat, refined heat, or order-one/order-two
Picard reference on its first interval. Subsequent intervals use the original-time
heat reference. Every handoff charges outgoing error, removed heat atoms, **and
all removed nonlinear corrections**. Nonlinear stages at later times are refused;
that extension has not been justified here. Every stage uses its independent
rational checker, and the complete archived evaluation is replayed.

Native DRNAS CORE authorizes the highest-ranked eligible task and independently
verifies its certificate; a second query gates arithmetic admission. Arithmetic
is computed and audited in Python, not rediscovered by SAT. UNSAT admission only
rejects this finite schedule. Scoped graph consequences include the complete
handoff and controls with missing premises. Analytic premises remain conditional;
no universal regularity or independent NHC certificate is asserted.

## Research yield and policy

Metrics compare against the **best result already available**, including the
entire original baseline, not just against a worse parent:

- A newly admitted descriptor outside the baseline accepted set.
- Relative reduction of an accepted descriptor's integral gradient clock.
- Relative decrease in positive excess `Xstar/b - 1` at the same failed stage,
  or an increase in the number of completed stages for an unresolved descriptor.
- Actual elapsed seconds and material events per minute.

Clock and excess improvements below 1/1000 (0.1%) are retained exactly in the
record but earn no scheduling reward. This is a declared engineering threshold,
not a mathematical theorem threshold. Excess/stage gains are diagnostics and may
reflect schedule changes; they do not prove an extended regularity domain.
Repeated equally good results receive no new reward. New admission earns 10,
material relative gains their exact fraction, and newly completed stages one each.

All original targets are covered first. The adaptive scheduler then prioritizes
unresolved descriptors and empirical reward per second for `(rule, failure
reason)`, plus an exploration bonus. Every fifth selection instead favors
underexplored descriptors/rules. Thus zero-yield rules lose relative priority
without being permanently excluded. The candidate generator, depth cap (five),
maximum stages (four), and history limit (2048) remain bounded. Exhaustion emits
an obligation rather than a theorem. Cost measurements affect scheduling only.

## Paired development comparison

`--benchmark` runs fixed and adaptive policies on the same immutable descriptors,
operator code, baseline seed ranking, candidate derivation rules, 48-attempt cap
and 180-second allowance per arm. The fixed arm uses breadth-first hash order;
it does not use outcome-dependent ranking, though both arms use the same legal
feedback-derived candidate language. This isolates the ranking policy, not all
possible forms of autonomy. Setup, replays and SAT auditing are charged and
reported. New iterations stop at the wall deadline; an in-flight audited iteration
finishes and any overrun is visible. This is a bounded batch budget, not a hard
preemptive per-process timeout (CI supplies the outer timeout).

The panel is development data, not a blind holdout. One paired run is insufficient
to establish general speedup. Report rejected candidates and wall cost alongside
new admissions and material improvements. There is deliberately no assertion
that adaptive must win. Per-case best exact clocks and progress are archived.

## Checkpoints and workflow

ORCH23 code stays unchanged so its checkpoints can be checked by its original
loader. `--migrate-v23 --prior ...` first runs that loader, then re-evaluates all
entries in the integrated engine. It preserves legal task identities, parent/rule
history and deduplication. Previous proof receipts are not imported; historical
costs are unavailable and excluded from learned cost statistics. A new ORCH24
checkpoint binds the full operator revision and policy. Foreign versions,
changed descriptors, illegal derivations, duplicate history and altered outcomes
or rewards fail closed. Performance timing remains untrusted scheduling metadata.

The existing hourly workflow is retained. It restores only main-branch artifacts;
a checkpoint is uploaded only after the autonomous job succeeds. Restoration can
recover that successful job's checkpoint even when a sibling job failed. Missing
memory causes an explicit bootstrap. Artifact retention is 30 days, not permanent
mathematical memory. A source change after ORCH24 still requires an explicit
migration; unknown revisions are not silently accepted.

PR CI runs boundary/evidence tests, the paired comparison, and a fresh-process
resume. Scheduled/manual execution continues 48 new attempts per batch within the
allowance. This workflow becomes active on main only after integration.
