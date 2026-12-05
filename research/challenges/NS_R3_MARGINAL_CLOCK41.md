# R3 MARGINAL-CLOCK41 — use axial mass in the full-residual heat clock

References #118, integrated #169 common rate, #182 AXIAL39 and #178 TAYLOR35.
Confirmed main source a60ea079e16d5d996e7f4f21df3d8d8ec6144852. Scope:
exactly the inherited real solenoidal Schwartz single-packet heat reference
on R3, positive nu, fixed axial scale 1<=|xi1|<=2, transverse width
delta=2^(-2j), even nonnegative Fourier density f of mass 1 and axial
marginal g<=2. No T3 inference, no assumption on independence of
transverse components, no new PDE, no discarded harmonic.

## Analytic refinement

Let A=1+delta, M the inherited amplitude, V=X_0(v), X=X_-1(u-v),
Y=X_1(u-v), a,b>0, a+b<nu. On X<=b the inherited differential inequality
is X'+(nu-b-a)Y<=V^2 X/a+r with r the entire X_-1 defect.
The variable x=|xi1| has density <=4 on [1,2], of total mass 1.
For each nonincreasing nonnegative function h, its integral against
this density is bounded by 4 integral_[1,5/4] h(x) dx. Proof: subtract
4 1_[1,5/4], equal total mass, and multiply the difference by
h(x)-h(5/4); the integrand is nonpositive on either side.
Partition the interval into N equal subintervals, replace a decreasing
integrand by its left endpoint value. Thus for t>=0
    V(t) <= (M A/N) sum_i exp(-nu l_i^2 t), l_i=1+i/(4N), 0<=i<N.
This follows from the actual heat multiplier, |a(xi)|<=A and
|xi|^2>=xi1^2. The old pointwise bound at t=0 is unchanged.

Put lambda=2nu, K=M^2 A^2/(2nu a), lambda_ij=nu(l_i^2+l_j^2).
Use the nonnegative comparison coefficient
    k(t)=M^2 A^2/(a N^2) sum_ij exp(-lambda_ij t).
Its cumulative integral H(t)=int_0^t k(s) ds satisfies
    K1=H(infinity)=C_N K,
    C_N=(1/N^2) sum_ij 2/(l_i^2+l_j^2),
    K1 (1-exp(-lambda t)) <= H(t) <= K1.
The lower bound holds because all lambda_ij>=lambda and their
integrated weights are nonnegative. It is a property of the CHOSEN
comparison coefficient, not a lower bound on the actual flow or strain.
N=8 yields exact rational C_N approximately .815959312635359.
N=1 recovers the parent; refining the left-endpoint partitions
2,4,8 gives strictly decreasing rational factors.

For the residual keep the full reviewed AXIAL39 estimate:
    r(t)<=lambda Fn exp(-lambda t), Fn=min(F0,F1,F2),
    F2=M^2 A delta [5+(28/5)(2j-3)]/(2nu).
Do not claim the defect has the faster comparison rate; it retains the
original slower rate, including near-zero outputs. Integrating factor
gives, before first crossing,
    X(t)<=exp(H(t))[epsilon+int_0^t exp(-H(s)) r(s) ds]
         <=exp(K1)[epsilon+Fn(1-exp(-K1))/K1]
          =exp(K1)epsilon+(exp(K1)-1)Fn/K1.
Here extending the integral to infinity and using the lower bound on H
are legitimate because the integrand is nonnegative. No time reset.
Apply TAYLOR35 outward rational cap B1>=exp(K1) to the entire expression
and admit only strict inequality B1 epsilon+(B1-1)Fn/K1 < b.
Retain all older estimates as alternatives, including the ORIGINAL
combined AXIAL39+TAYLOR35 comparison at K (not a weaker isolated
baseline). Compare at fixed support and identical target b/(4B),
B=2^ceil(100K/69). Keep strict positive reserve nu-b-a and integrability
of Y from the full differential inequality; invoke only the inherited
conditional continuation argument. K1 alone is not a new global
regularity criterion.

## Source and finite replay

Use the five parent cases and two additional rational parameter cases
(3/2,5),(2,3) as separate holdouts, eight Young pairs, same support and
first admitted width, entire finite prefix j>=4. Holdouts are extra
parameter checks, not blind independent data. Compare new bound to the
stronger combined baseline. Replay both archived parent rows, source
hashes, diagonal/off-diagonal expansion of C_N, separate Horner cap,
strict margins and full residual. Native finite optimum and audited
UNSAT of strictly-better catalog query, gain/width and empty control;
nine planned tamper checks per case. All actual results depend on CI.
Use existing registered native scheduler; no CDCL fallback or separate
schedule. The worker's exact arithmetic is not an independent analytic
audit of inherited assumptions. No NHC theorem promotion. Unknown:
general multipacket interactions, broad axial spectra, arbitrary R3
data, independent analytic review. Universal regularity UNKNOWN.
