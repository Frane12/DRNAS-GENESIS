# ORCH26 — frequency-resolved Duhamel resolvent on R3

Source: integrated ORCH25 merge 7839d42dbd4a05ef01bdafa696cba99003e9f250.
Same unforced whole-space incompressible NS, viscosity 1, same Fourier
normalization and the same thirteen explicit descriptor envelopes as
ORCH22/23. No change of the initial datum, PDE, or inherited analytic premises.
No torus transfer. No inference of actual vortex orientation.

## Complete first nonlinear correction

Retain every ordered forcing pair (j,k), with lambda=L_j^2+L_k^2
and original integrated residual cap F_jk. Its pointwise X_-1
source cap is lambda F_jk exp(-lambda t). Its entire output support
lies in the radial interval [ell,K], where
ell=max(0,L_j-U_k,L_k-U_j), K=U_j+U_k. In particular ell=0 is allowed.
Use the symmetrized projected bilinear operator of ORCH21/23.
Let h_jk be the zero-initial heat response to this signed residual pair;
h=sum h_jk is the actual first Duhamel correction. No truncation of
the continuous Fourier support, including near-zero frequencies.

For each retained heat atom i, write alpha=L_i^2 and M_i=m_i L_i.
Its X0 cap is M_i exp(-alpha t). With r=|xi|, Tonelli applied to
the positive absolute envelope gives
    int_0^infty exp(-alpha t) r int_0^t exp(-r^2(t-s))
       |R_jk(s,xi)|/r ds dt
    = r/(alpha+r^2) int_0^infty exp(-alpha s)|R_jk(s,xi)|/r ds.
The equality is for the absolute heat envelope, not for the signed
Fourier field. The point r=0 is handled almost everywhere.
The scalar resolvent is maximized at r=L_i clamped to [ell,K].
Consequently the integrated cross contribution is bounded by
    C_i,jk = M_i F_jk lambda/(alpha+lambda) * r*/(alpha+r*^2).
On a finite stage [0,T], multiply this bound by
min(1,(alpha+lambda)T) min(1,(alpha+K^2)T), using the truncated
outer and inner exponential integrals. Independently the same
contribution is at most M_i K F_jk lambda T^2/2.
Keep the minimum of these valid bounds.

Sum ALL atom/ordered-pair contributions. Take the minimum with
the old Cauchy bound F sqrt(J/2), outward-rounded as in ORCH23.
For the self term int X0(h)^2 retain the old F^2/2 cap. On finite
stages additionally use int_0^T (S t)^2 dt=S^2 T^3/3 and Kcap^2 T,
where S=sum K_jk F_jk lambda_jk and
Kcap=sum K_jk F_jk min(1,lambda_jk T).
These follow by dropping the positive heat damping in the Duhamel
envelope and using the upper support radius. All ordered pairs remain.

With C and U denoting the resulting cross and self caps,
    J1=J+2C+U, F1=C+U/2, V1=V+F.
The second finite Picard correction uses the inherited ORCH23 bounds
with these sharper first-stage values. No infinite Picard convergence
assumption, no numerical quadrature. Retain the same strict bootstrap
and positive dissipation reserve. The correction-removal cap F+F1
at a reference handoff includes all removed nonlinear mass; the heat
tail is still evolved from original time zero. Outgoing error is
never reset.

## Validation and limitations

Use the identical ORCH23 schedule/level catalog. Separate arithmetic
replay checks ordered forcing coverage, all atom-pair cross entries,
support/rates, outward roots, nonlinear residual and complete handoff.
Require exact order-zero equality and no worsening of old J/F/V
caps or old admissions. Compare paired best clocks and admission
counts using native CORE with independent CNF/model/proof replay,
SHA256-bound candidates and source envelopes. Reject deleted cross
terms, deleted forcing, altered cross/self bounds, foreign scope,
and corrupted carried error. Scoped graph includes explicit UNKNOWN
controls when error or removed-correction premises are absent.
The analytic premises and continuation argument require independent
mathematical review; this is not a formal PDE theorem or a measured
orientation trajectory. General R3 coverage and NHC certification
remain UNKNOWN. Do not equate finite UNSAT to singularity or proof.

Register one source-pinned operator test in the existing sequential
orchestrator. Do not alter ORCH25 autonomy memory or its reward/loader
until this operator's evidence is checked. No new schedule, no direct
main merge; coordinate with GRAND-01/02 registry changes.
