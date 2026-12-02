# ORCH19 — targeted UNKNOWN frontier, exact reference fractions and tail limits

Follow-up to ORCH18 (PR #146, dedicated run 46667571517: 5 admitted
descriptor families, 3 UNKNOWN, 344 candidates). This worker uses exactly the
three original UNKNOWN descriptors, not modified initial data, and first
re-executes their unchanged ORCH18 finite search and native decisions.

## Adaptive fractional heat reference

If the original initial Fourier field is sum_i u_i plus a remainder with
certified X_-1 bound tau, retain theta_i u_i, where 0<=theta_i<=1.
The remainder of each atom is (1-theta_i)u_i, not an omitted harmonic.
Thus the initial error bound is

    epsilon = tau + sum_i (1-theta_i) m_i.

All retained ordered heat interactions are scaled by theta_i theta_j,
including the diagonal and low-output pairs. Their geometry and rates are
unchanged. The heat reference clock is bounded by sum_i theta_i m_i.
Compute the full ORCH18 weighted defect W, exponential cap B, strict
bootstrap margin b-B(epsilon+W), and ORCH17 integral error/strain clock
using that same reference, with c=1-b-a>0. Reconstruct the original
matrix and each fractional matrix independently. No phase cancellation
or reduced unresolved tail is assumed.

Use theta in {0,1/2,1} for each atom and the eight original Young pairs
plus five pairs with b>1/4. This yields 31 references and 403 candidates
across the three descriptors. Native CORE admits a strict row, selects
a minimum clock row, and checks the absence of a better finite row.
It also selects the maximum evaluable original remainder threshold

    tau_critical = b/B - W - sum_i (1-theta_i) m_i.

Admission requires tau < tau_critical. Equality is still not admitted.
A SAT selection of a threshold is not a SAT proof of admission for the
actual datum. The best catalog threshold is a diagnostic of how much
independently certified remainder improvement would be needed. No
automatically modified descriptor or optimistic reduction of tau.

## Analytic obstruction tests for the two difficult descriptors

These are limitations of this sufficient-envelope method, not limitations
of the PDE, and not claims of singularity or new universal results.

* Strong broad overlap: original three masses are 4, tau=0. If epsilon<b<1
  then each retained mass exceeds 3. Check the original diagonal geometric
  factors equal 1, output lower bound is zero, and 2 H_i D_ii/L_i>=1.
  For ANY positive split radius, either the marginal term is 1 or D_ii/r>1;
  this envelope cannot reduce the diagonal. Consequently
  F >= (1/2) sum retained_mass_i^2 and W >= (2/3) F >9.
  Thus B(epsilon+W)<b is impossible for all continuous retained fractions
  and all positive a,b with a+b<1 using this ORCH18 majorant.
  A sharper signed residual or a different reference/continuation estimate
  is needed. This says nothing about cancellation in the actual field.

* Unresolved remainder: original mass 4 and tau=1/2. If epsilon<b<1,
  retained mass exceeds 7/2, giving J>49/8. Since a<1, B>=exp(J/a)>2
  and B(epsilon+W)>1. No fraction or Young pair rescues the same upper
  envelopes. The actual field could be regular; a new independently
  certified decomposition of its remainder or a different error inequality
  is necessary. A smaller hypothetical tail is not evidence about the
  original descriptor.

* Strict boundary: empty heat reference, original tau=1/4. The old grid
  had b<=1/4; increasing b while preserving a+b<1 should admit this
  unchanged descriptor. This is the known small-data mechanism,
  not a new large-data regularity theorem. Directly, the Fourier inequality
  X'+(1-X)Y<=0 and X(0)<=1/4 give X<=1/4 and int Y<=1/3 on existing
  smooth intervals (by the strict first-crossing argument for any cap
  above 1/4, then taking the limit). The expanded grid is tested using
  the existing strict certificate graph, independently of this sharper
  direct observation.

## Verification and next action

Archive original descriptor, parent native rerun, pair matrices, every
fractional reference and exact rational candidate, native decisions,
tamper controls and selected scoped affine graph. In particular a missing
remainder, foreign scope, missing pair or forged threshold is rejected.
All ORCH18/17 analytical premises and the continuous-family obstruction
derivations require independent mathematical review; the finite SAT kernel
does not prove these analytical lemmas. Expected outcome is one recovered
boundary control and two UNKNOWN, not yet observed CI results. This
distinguishes a parameter-grid limitation from an envelope obstruction.
It does not certify external raw data, claim global R3 coverage, or
register a production NHC certificate. No CDCL fallback, no extra schedule,
no direct main merge. The next frontier is a truly improved nonlinear
residual or alternative time-local reference, not merely more grid rows.
