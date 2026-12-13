# RAW-SOLENOIDAL39 — exact solenoidal embedding improvement
13.12.2026. Targeted analytic continuation of RAW-RESTART38, main checkpoint b036de66baf21387a533d69031d9f2e8da35390b. No claim of bibliographic novelty. R³ OPEN.

## Exact inequality
On T³=[0,2π]³ with normalized spatial average, let e be real, mean-zero, divergence-free and in H². For each k≠0, write P_k=I−kkᵀ/|k|², so ehat=P_k ehat. For any real unit vector a and any x, Cauchy–Schwarz gives
|a·e(x)|² ≤ (Σ_{k≠0}|P_k a|²/|k|⁴) (Σ_{k≠0}|k|⁴|ehat(k)|²).
The absolutely convergent matrix Σ kkᵀ/|k|⁶ is scalar by coordinate sign flips (off-diagonal cancellation) and permutations (equal diagonal entries). Its trace is Σ |k|⁻⁴. Thus Σ |P_k a|²/|k|⁴=(2/3)Σ |k|⁻⁴, independently of a. Taking the supremum yields ||e||∞≤M_sol||Δe||₂, M_sol²=(2/3)Σ |k|⁻⁴. Equality in the embedding is attainable by ehat(k)=|k|⁻⁴P_k a (real symmetric coefficients, H²), at x=0. Zero mean and solenoidality are essential; do not apply the 2/3 improvement to arbitrary vector fields. On a differently scaled torus the constant changes; on R³ the corresponding low-frequency integral diverges, so this is not an R³ estimate.

## Rational outer bound
For max-norm shell j≥1 the count is 24j²+2; |k|≥j. Monotonic integral comparison gives tail beyond n ≤24/n+2/(3n³). The cube and its complement are invariant under signed permutations. With n=10 the rational upper bound M_sol=3458255537293/10¹²; with n=32 it is 3362636573309/10¹². Verified 274624 nonzero lattice points for n=32 and shell-wise diagonal/off-diagonal identities exactly. No truncation of infinite tail. At ν=2/125 the sufficient threshold ν/M_sol≥16000000000/3362636573309 ≈.004758171051549354, versus .003777611328592 in RESTART38 (≈25.96% larger). In the inherited differential inequality (y²)'/2+(ν−M_sol y)||Δe||²≤2Gy²+Bδy+R1 y, the same δbar and ybar propagation is valid while ybar<ν/M_sol. No change to modal margin, PDE residual or reference. Units follow normalized torus convention; M_sol y has viscosity units when scaled consistently.

## Scope of numerical comparison
RESTART38 main reports 71/75 accepted segments. Its A=1 rejection at .012 is spectral (Theta≈1.00378355), not fixed by this lemma. The other three rejected endpoints A=1/2 at .023, A=1/4 at .032, A=1/10 at .048 report ybar≈.00413059,.00393233,.00395255 respectively and positive spectral margins. These displayed values are below the new threshold even after an illustrative +10⁻⁷ padding. This padding is not a certified interval for missing raw records. These are candidates, NOT new accepted PDE prefixes. The full extension.json and original frozen references were not available in the current GitHub tree (404 for extension.json) or local package search. No new DNS, no archived PDE replay, no increase of the certificate ledger. Next: replay the full rational archive with only the threshold changed; for A=1 consider P_k ΔS_hat(k-l) P_l blocks in the Schur test or a signed spectral bound, subject to complete tail verification.

## Reproduction (Python standard library; exact arithmetic)
```python
from fractions import Fraction as F
from collections import Counter
from itertools import product
from math import isqrt
for n in (10,32):
    count=Counter(); xx=Counter(); xy=Counter()
    for i,j,k in product(range(-n,n+1),repeat=3):
        q=i*i+j*j+k*k
        if q:
            count[q]+=1; xx[q]+=i*i; xy[q]+=i*j
    assert sum(count.values())==(2*n+1)**3-1
    assert all(3*xx[q]==q*c and xy[q]==0 for q,c in count.items())
    S=sum((F(c,q*q) for q,c in count.items()),F(0))+F(24,n)+F(2,3*n**3)
    X=F(2,3)*S; D=10**12
    a=isqrt(X.numerator*D*D//X.denominator)
    if F(a,D)**2<X: a+=1
    assert F(a,D)**2>=X
    assert a=={10:3458255537293,32:3362636573309}[n]
    print(n,a,F(2,125)/F(a,D))
```

## Provenance and parallel work
Source: [RAW-RESTART38](RAW-RESTART38.md), [RAW-RESTART37](RAW-RESTART37.md), [full residual code](../evidence/RAW-RESTART38/extend.py), issue #416. Reviewed main index, current open PRs, and CLOCK05 run 49155314913 (4/4 completed successfully). CLOCK05 enstrophy and RESTART38 weighted velocity contrast are distinct; no double-spending viscous reserve. CLOCK05 sampled identities agree to ~3.84e−13 maximum in inspected output; this is not continuous validation. The source note's 71/75 is reported by the repository, not independently replayed here. Selection of n=32 and the candidate display padding is autonomous. No new dispatch or schedule change. No modification of prior source or binary PDF.