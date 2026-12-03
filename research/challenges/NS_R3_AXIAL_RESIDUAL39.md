# R3 AXIAL-RESIDUAL39 — sign-conditioned full residual bound

Priority #118, based on integrated common-rate27 (#169), independently of
the pending Taylor amplification #178. Same real solenoidal Schwartz heat
reference, fixed positive nu, even nonnegative Fourier density f of mass 1,
axial band 1<=|xi1|<=2, transverse width delta=2^(-2j), j>=4, axial marginal
g<=2. No change to the equation, truncation, error reset, or T3 inference.

## Analytic correction

Set A=1+delta, a(eta)=(-eta2/eta1,1,0). For independent eta,zeta with density
f, write s=eta1+zeta1. The inherited convolution bound is
|a(eta) dot zeta|/|eta+zeta| <= A by solenoidality, including near zero.
Also |a(zeta)|<=A. On same-sign axial pairs the ratio is <=delta:
the numerator is <=delta(1+|zeta1|/|eta1|), denominator >=|eta1|+|zeta1|.
These pairs have probability 1/2 by evenness and independence.

On opposite-sign pairs |zeta1|<=|eta1|+|s|, so the ratio is
<= min(A,delta+2delta/|s|). Let g+,g- be the restrictions of g to positive
and negative frequencies. Each has mass 1/2 and Linfinity <=2.
The unnormalized signed-s density of opposite-sign pairs is
g+*g- + g-*g+, bounded by 2 using Young L1-Linfinity. Thus the density
of r=|s| on those pairs is <=4 and has total mass 1/2. For the decreasing
nonnegative function H(r)=min(A,delta+2delta/r), its integral against
any such density is <=4 integral_0^(1/8) H(r) dr. Proof: subtract the
saturated density 4 1_[0,1/8], which has equal mass; multiplying the
difference by H(r)-H(1/8) gives a nonpositive integrand on both parts.
No independence between transverse and axial components is needed.
All pairs, including r near zero, are accounted for. Bound H by A
on [0,delta] and by delta+2delta/r on [delta,1/8]. Since delta<=1/256,
including the same-sign contribution yields

    expectation <= delta/2 + 4 A delta
                 + 4 delta (1/8-delta) + 8 delta log(1/(8 delta))
                = delta [5+8(2j-3) log 2].

The positive atanh series for log 2 gives the upper bound
2/3 + 2/3 sum_(n>=1) 3^(-(2n+1)) =25/36<7/10.
Hence the complete residual envelope integrated in time is

    F2 = M^2 A delta [5+(28/5)(2j-3)]/(2 nu).

The same exp(-2nu t) envelope is valid because both input axial
frequencies have magnitude >=1. This is an upper bound on the same
residual, not a modified reference. Use Fnew=min(F0,F1,F2) from the
inherited full-residual bounds. Keep J,K,B and the strict Young reserve
unchanged. Both original split weighting and common-rate integrating
factor remain valid with Fnew. Retain the old estimate as an alternative.
Use the same strict radius convention and require positive margin,
never admit equality. The inherited X_-1 continuation derivation is
conditional on the stated reference and initial-data premises.
No result for arbitrary data, arbitrary broad spectra, multiple packet
rates or actual time-dependent signed enstrophy production.

## Finite exact audit

Use the five parent (nu,M) choices, eight fixed Young pairs, same
parent support and first newly admitted support (integer j>=4).
Replay each intervening support, all full residual formulas and strict
margins independently (expanded rational formula for F2).
Reject altered scope, residual, width, cap, radius and eligibility.
Native CORE finite optimum, no-strict-better, paired gain, wider-support,
and empty-pool checks, separately verified and hash-bound. A successful
finite query is not independent verification of the analytic lemma.
No NHC promotion or scheduler change. Global regularity UNKNOWN.
