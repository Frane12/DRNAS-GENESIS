# ORCH22 — time-adaptive Fourier reference, geometric damping and error handoff

Follow-up to ORCH21 #149, dedicated CI 2/2 (1/8 generic, 2/8 radial,
5/8 combined angular admissions). This campaign tests a stronger
perturbation inequality and a certified time-dependent change of heat
reference, not the actual rotation of the nonlinear solution's vortices.
All conclusions are conditional on the explicit original Fourier
envelopes, analytical identities and standard continuation theorem.

## Stronger symmetrized perturbation equation

Unforced incompressible R3, viscosity 1, same Fourier normalization and
X_j norms as ORCH18/21. For divergence-free inputs the symmetrized
Leray convection operator obeys the ORCH21 half-bound:

    ||B_sym(a,b)||_{X_-1} <= (1/2) X_0(a) X_0(b).

Indeed for each output k the two dot products can be written with k.
After the output projection the perpendicular components are bounded
by (|a_parallel||b_perp|+|b_parallel||a_perp|)/2 <= |a||b|/2.
This bound applies to the actual perturbation too, without any helicity
or angular assumption on it. Let u=v+w, with v a heat reference on an
interval, X=X_-1(w), Y=X_1(w), V=X_0(v), and r the full reference defect.
Using X_0(w)^2<=XY,

    X' + Y <= (1/2) X Y + V sqrt(XY) + r.
    X' + c Y <= V^2 X/(4a) + r,
    c=1-b/2-a>0, while X<=b, a>0.

Compare ORCH07--21's c_old=1-b-a and V^2/a. This uses the same
nonlinear PDE and initial field, not a rescaled physical viscosity.
For an empty reference one may use a=0, b<2, C=r=0.
For example X(0)<=5/4 is within this sufficient small-data bound;
this is a normalization-specific sufficient estimate, not a new
arbitrary-large-data theorem or a claim of sharpness/originality.

## Time-local complete heat ledger

Keep the original same-data ordered pair coefficients J_ij and F_ij
from ORCH21. For the two original ORCH18 UNKNOWN descriptors use only
the universal symmetrized ORCH21 cap and their original projected
packet geometry, not an assigned helicity. On [s,t], integrate the
heat envelope lambda exp(-lambda x) using the exact rational bound

    E_plus(x)=min(2^-min(512,floor(x)), 1/(1+x+x^2/2)),
    factor=E_plus(lambda*s) min(1,lambda*(t-s)).

For t=infinity the last factor is 1. Both terms in E_plus bound
exp(-x) from above. Every ordered pair is included, including diagonal
and near-zero output contributions. Let J and F be the summed interval
bounds. The integral of V^2/(4a) is <= H=J/(4a).
With K=69/100<ln2, write H=kK+r0, 0<=r0<K. Then

    exp(H) <= B=2^k/(1-r0).

This follows from exp(K)<2 and exp(r0)<=1/(1-r0).
An exponent outside the computational budget stays UNKNOWN.
For incoming X<=epsilon the unweighted strict bootstrap is

    Xstar=B(epsilon+F)<b,
    integral Y <= Xstar/c.

The integrating factor gives this last bound on every existing smooth
subinterval: after discarding the nonnegative terminal term,
c int exp(-H(t))Y <= epsilon+F and exp(H(t))<=B.
For each retained atom, the reference X1 clock over [s,t] is at most
m_i E_plus(L_i^2 s) min(1,U_i^2(t-s)), by exact heat integration
and its support L_i<=|xi|<=U_i. The older ORCH18 boxes satisfy
U_i<=3 L_i; use that safe upper bound. No numerical quadrature,
sampled-time inference or omitted frequencies.

## Reference changes without restarting the actual solution

Initially choose a subset of atoms and charge all unretained mass plus
the original remainder to epsilon. For the time-adaptive campaign
start with the full heat reference, at a rational T drop the highest
frequency group or all atoms, then continue with the remaining heat
atoms evolved from the ORIGINAL initial time (not time zero again).
The true velocity is unchanged. The new perturbation at the handoff is
the old perturbation plus the removed heat field, hence

    epsilon_next = Xstar_previous + sum_dropped m_i E_plus(L_i^2 T).

Every dropped contribution is included even if its heat cap is tiny.
Require a strict first-stage certificate before the second stage.
If a smooth interval were to end before T, the first-stage bound would
control the gradient clock until its endpoint and permit continuation;
the handoff therefore does not assume existence up to T in advance.
The second stage covers [T,infinity) with its own positive dissipation
and strict certificate. Sum both reference and error clocks, yielding
a time-independent L such that int X1(u)<=L on every smooth interval.
The existing geometric bridge then gives
1+Z(t)<=(1+Z(0)) exp(2L).
The proof graph checks the positive part of log enstrophy growth and
the carried-error inequality, with missing-premise UNKNOWN controls.
The arithmetic checker reconstructs pair ordering, absolute times,
heat factors, exponential bounds, carried errors and summed clocks
using independent rational calculations; the affine kernel is not
a formal proof of the PDE derivation.

## Campaign and scope

Re-run the same eight ORCH21 descriptors and the two original ORCH18
UNKNOWNs. Add three explicit controls: an extended small-data norm cap,
a moderately narrow mixed-helicity cone, and a scale-separated reference
whose fast group decays. Compare the parent static weighted envelope
against the improved static unweighted bound and the new two-stage
schedule on each unchanged descriptor. The two-stage catalog uses five
handoff times relative to the largest L_i, eight first-stage parameter
pairs, and two tail pairs per retained-group choice. This is finite
selection, not exhaustive optimization. The direct zero reference
has four positive b choices and a=0. Expect the extended small-data
and handoff controls to succeed; actual outcomes must be read from CI.
Other improvements and original-UNKNOWN recoveries are not assumed.

Report per-atom directional and helicity labels together with the
initial and handoff upper X_-1 budgets for the selected handoff.
These illustrate differential heat damping of directions only:
an upper budget is not an observed component, exact share, rotation,
or proof of real-vortex alignment. Heat evolution does not rotate
a Fourier vector. The unknown nonlinear orientation dynamics are
not silently replaced with reference dynamics. To address that
next, one needs actual certified nonlinear reference evolution,
or a direct uniform angular/strain estimate for the true solution.

Native CORE decides baseline, static, handoff and finite optimum
queries. Archive exact matrices, source hashes and scoped graph,
reject altered start time, omitted dropped mass and error reset.
No CDCL fallback, universal regularity claim, proof-memory promotion
or direct main merge. No extra scheduled workflow. All new analytic
steps and inherited premises require independent mathematical review,
and parent integration and exact-head CI remain necessary.
