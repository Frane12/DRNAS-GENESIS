# R3-TAYLOR-CLOCK35 — tighter rational heat amplification

Refs #118 and integrated #169 (common-rate R3 packet), #137/#138. This is
a separate sufficient scalar comparison for the *same* single-packet
family, not a change of PDE or a new numerical campaign. It keeps the
entire inherited residual, including near-zero modes, and the same
positive viscosity and Young dissipation reserve. It does not import
periodic turnover evidence.

Use the notation of NS_R3_COMMON_RATE27.md. On the strict bootstrap
X<=b, X'+(nu-b-a)Y<=lambda K exp(-lambda t) X + lambda F exp(-lambda t).
For K>0, X(t)<=exp(K) epsilon+(exp(K)-1) F/K. The parent chooses
B0=2^ceil(100K/69), and also retains its older split-weight estimate.
We tighten only the upper bound on the scalar amplification exp(K).

Let L=693147/1000000. Since
ln 2=2 sum_{n>=0} 1/((2n+1)3^(2n+1)) and its first seven terms exceed
L in rational arithmetic, ln 2>L. Put k=floor(K/L),
r=ceil(2^24 (K-k L))/2^24; 0<=K-k L<=r<1. Then
exp(K)<=2^k exp(r). For 0<=r<1, ratios of consecutive terms in the
exponential Taylor tail starting at term 7 are at most r/8. Hence

    T(r)=sum_{n=0}^6 r^n/n! + r^7/(7! (1-r/8))
    B1=min(B0, 2^k ceil(2^24 T(r))/2^24).

All operations after the analytic inequalities are rational, with
rounding outward, not floating exponentiation. B1>=exp(K) and B1<=B0.
The new strict admissible supremum is

    s1 = b/B1 - F(1-1/B1)/K.

Compare it with s0=b/B0-W_parent and retain max(s0,s1). Each bound is
separate: we do not mix the parent weighted residual with the new
amplification without proof. For the same fixed target epsilon0=b/(4B0),
if s>epsilon0 choose epsilon=(s+epsilon0)/2; exact equality s is not
admitted. The existing first-crossing and continuation argument then
applies under the same analytic premises. The strict positive reserve
nu-b-a and integrability of Y are unchanged. No reset or truncation.

Finite panel: for each of the five parent (nu,M) choices and eight
Young pairs, use the parent CLOCK support selection. Compare radii at
the identical support; additionally test the immediately wider support
j-1 if j>4 (no claim of global optimal width). Independently replay the
parent rational formulas, ln2 lower witness, range reduction, rounding,
Horner polynomial, strict cap and residual. Native CORE admission,
strictly-better finite-pool UNSAT, gain/wider queries and empty negative
pool; SHA256 binds rows, CNFs, certs and independent verifier receipts.
Seven tamper cases per parameter choice. The worker must be selected by
the existing registered orchestrator, no CDCL fallback or extra schedule.

No claim of continuum theorem from finite certificates. Open: mixed
rates, arbitrary whole-space initial data, independent analytic/NHC
review. Global regularity UNKNOWN.
