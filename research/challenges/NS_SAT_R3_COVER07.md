# ORCH07 — R3 bootstrap parameter optimization

Scope: unforced incompressible Navier–Stokes on R^3, real solenoidal Schwartz
data in the Fourier-packet neighborhoods defined in NS-R3-COVER-01 (#118,
source e3b13cf48e41eb8833d2609df57be28b69bec35f). No torus inference.

Use the same convolution-normalized Fourier transform and norms X_j as #118.
Let v be the heat reference, w=u-v, X=X_-1(w), Y=X_1(w), V=X_0(v),
r=X_-1(R), where R is the **full** nonlinear defect of v.
The original Fourier estimates give

    X' + nu Y <= X Y + 2 V sqrt(X Y) + r.

For a positive bootstrap cap b and Young parameter a, with a+b<nu,
2 V sqrt(XY) <= aY + V^2 X/a. While X<=b,

    X' + (nu-b-a)Y <= (V^2/a)X+r.

Let F and J bound the time integrals of r and V^2. If

    (epsilon+F) exp(J/a) < b,

then Gronwall and the strict first-crossing argument keep X below b.
The positive coefficient nu-b-a gives integrability of Y and the same
continuation argument as in #118. This improves the original sufficient
criterion (b=a=nu/4). It does not change the PDE or neglect the low-frequency
part of the defect.

Use the same two-box density, marginal bound, polarization and amplitude M,
with gamma=2^-j, delta=gamma^2, j>=4. The full bounds of #118 are

    J <= M^2(1+delta)^2/(2nu)
    F <= M^2(1+delta)[4gamma(1+delta)+3delta/gamma]/(2nu).

Since ln(2)>2/3 and delta<=1/256, B=2^k with
k=ceil(3 M^2 (257/256)^2/(4nu a)) bounds exp(J/a).
For each finite catalog pair (b/nu,a/nu) choose epsilon=b/(4B).
A candidate is accepted only if b-(epsilon+F)B>0 and nu-b-a>0.
In fixed mode retain the identical original support width from #118.
In broaden mode find the first integer j>=4 with F<=epsilon; this is a
sufficient rule, not the maximal bandwidth. No optimization over the entire
space of reference fields or over all Young parameters is claimed.
The strict boundary is excluded. Very narrow packets may still be necessary.

Independent arithmetic replay checks the exponent via cross multiplication,
the expanded full F and J formulae, positive dissipation, exact scope and
metadata, the radius and strict margin. Native CORE chooses an eligible row,
then NEMESIS asks for a strictly better row (larger radius, then smaller j).
Each choice requires a native SAT certificate, and a final UNSAT certificate
excludes better rows **only within this finite catalog**. The original CNF,
native certificate, independent verifier output and parameter table are
SHA256-bound in receipts. No CDCL fallback. A foreign T3 scope, tampered
margin, support or admission flag and an empty catalog are negative controls.

The analytic derivation is a research note requiring independent mathematical
review. The code checks arithmetic and finite Boolean choices, not a formal
proof of the analytic PDE premises. All universal regularity and production
NHC status remain UNKNOWN/unregistered. Existing certificates are unchanged.
