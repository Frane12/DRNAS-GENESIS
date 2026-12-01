# ORCH10 — cross-axis polarization and time-weighted residual (R3 only)

Source: tested ORCH09 head c28d17d5640b6e4877ae14cdf04ebd724987ac59 (#137).
Same unforced whole-space incompressible NS, viscosity 1, same heat reference
and Schwartz packet hypotheses as ORCH07–09. No change to the PDE. No torus inference.

## Geometric suppression (not a phase-cancellation assumption)

Choose one transverse coordinate p_i != d_i per reference packet. This
restricts/constructs the reference families; it is not permission to change
an arbitrary prescribed initial datum. For two distinct axial directions,
the component along the axis of the larger-scale packet satisfies
|eta+zeta| >= Lmax - delta Lmin > 0, even for equal scales. Since the
solenoidal polarization is e_pi - (eta_pi/eta_di)e_di, its dot product
with zeta has magnitude <= (delta+delta^2)Lk when p_i != d_k,
and <= (2+delta^2)Lk otherwise. Use the minimum of the old directed
bound, the generic solenoidal bound and this ratio times T_ik A.
Same-axis directed entries retain the ORCH09 full dyadic estimate.
The receiver polarization norm is at most A independent of p_k.
Therefore minimizing the weighted outgoing sum separately for each i
is exactly equivalent to minimizing its upper bound over the finite
set of coordinate polarizations, not over arbitrary phases or fields.
In particular two crossed axes admit a shared transverse direction;
three axes need not share one. The complete directed interaction ledger
(including diagonal terms) is retained. No actual phase cancellation is assumed.

## Weighted Duhamel bound

Write lambda_ik=L_i^2+L_k^2, J_ik=T_ik A^2, and F_ik the new
integrated defect envelope. The pointwise heat comparison gives
C(t)=sum_ik lambda_ik J_ik exp(-lambda_ik t)/a >= V(t)^2/a
and r(t)<=sum_ik lambda_ik F_ik exp(-lambda_ik t).
Let H(t)=int_0^t C(s)ds, H(infty)=J/a. While X<=b, integrating
the scalar differential inequality with C yields
X(t)<=exp(H(t))[epsilon+int_0^t exp(-H(s)) r_upper(s)ds].
For each term split at s=1/lambda_ik. For all s at or above this
cut, H(s)>=h_ik=(5/8) sum_{lambda_jl>=lambda_ik} J_jl/a,
since 1-exp(-1)>5/8. The envelope mass beyond the cut is
exp(-1) times its total; exp(-1)>1/3. Use
exp(-h)<=1/(1+h+h^2/2). The weighted integral of the whole term
is at most F_ik [2/3 + 1/(3(1+h_ik+h_ik^2/2))].
This comparison is valid for any t (extend the positive integral
to infinity), and includes every time and frequency. The lower
bound on H concerns the explicit comparison coefficient C, not
an unjustified lower bound on the actual velocity.
Let W be the sum of ALL weighted terms. Retain the old outward
power B>=exp(J/a). The strict sufficient condition becomes
B(epsilon+W)<b, a+b<1. First crossing and continuation are
unchanged. No restart, omission, or numerical quadrature.

## Tests and scope

Same 144 support/Young candidates per case as ORCH09, both
coordinate polarizations per source, all ordered interactions.
Exact independent normalized replay, six tamper controls and
strict boundary check. Compare original admissions, geometry-only
and weighted admissions at exactly the old radius. Separately
test the radius multipliers 1/2,1,2,3 (smaller radius may admit
additional rows, so report this separately). Native CORE audits
each finite choice and optimum, and an equal-scale query, using
the existing SHA256-bound CNF/model/proof adapter. No CDCL fallback.
No claim of a formally checked analytic theorem, arbitrary-data
coverage, or independent NHC registration. Universal regularity UNKNOWN.
The full residual envelope F and its weighted integral W are both
stored. All prior certificates remain unchanged.
