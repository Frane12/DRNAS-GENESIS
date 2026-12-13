# BRIDGE-DONOR-LOWSTRAIN05 — quantile-paid low strain, linear scale cost
13.12.2026. Targeted continuation of MOVING-RENEWAL03, OCCUPATION04, DONOR-TAIL04. Exact deductions conditional on the parent smooth-prefix estimates and small-tail premise; R³ OPEN. No bibliographic novelty claim.

## 1. Quantile control of low strain
Use physical R³ energy, unitary Fourier transform, k>0, H=(1/2)∫ r³/(r²+k²)|û|² dξ, v=P_{r<k/8}u, L_v=(2π)^(-3/2)∫_{r<k/8}r|û| dξ. H_low is the contribution to H from r<k/8. Cauchy–Schwarz directly with the quantile multiplier gives
L_v² ≤ (2π)^(-3) 2 H_low ∫_{r<k/8}(r²+k²)/r dξ.
The radial integral equals π(k/8)^4+2π k²(k/8)^2=129π k^4/4096. Thus
L_v ≤ sqrt(129)/(128π) k² sqrt(H_low) ≤ sqrt(129)/(128π) k² sqrt(H).
No assumption on total energy or uniform positive mobility is needed for this kinematic inequality. The coefficient is .02824457295624788. Dimension: H has units L_phys^4/T², k² sqrt(H) has T^-1. Zero mode causes no contribution. The continuum coefficient is NOT valid automatically for periodic spatial-average norms; on T³ use the corresponding discrete Cauchy sum.

## 2. Linear scale renewal expenditure
In MOVING-RENEWAL03 notation, R=ℳI−ℳd, P=ℳP, A=ℳA; a0=18990617/5898240, c_*=(19sqrt(2)/3) S_{1/2}³+512/(3π). Assume H≤h with c_* sqrt(65h)≤ν a0, using a valid R³ Sobolev constant; the stricter smallness premises of parent statements must be retained where used. Its estimate R≤1105 L_v H + ν a0(9k²H−B_H) now yields
1105 L_v H ≤ ν a0 k²H /14.
Indeed 1105 sqrt(129)/(128π c_* sqrt(65)) ≤ 3315 sqrt(129)/(65536 sqrt(65)) < 1/14, the latter by squaring positive sides. Consequently
R ≤ a0ν[(127/14) k²H−B_H].
Set A0=127/14, ell=L/(2H) as BRIDGE10, B_H≥k²H(1/ell−1). Sufficient R≤0 when 1/ell≥141/14, independent of kE. This is a sufficient sign test, not a sign assertion when it fails. Also
R_+/k ≤ a0ν kH [141/14−1/ell]_+ ≤ (a0ν/2) Z [141/14−1/ell]_+.
Use kH≤Z/2 and E'=-2νZ:
∫_s^t R_+/k ≤ (a0/4) ∫_s^t [141/14−1/ell]_+(-dE) ≤ (2411808359/330301440)(E(s)−E(t)).
The exact constant is approximately 7.3018402795943, not rounded downward for rigorous calculations. Compare OCCUPATION04 which used m(k)=k(9+.27 sqrt(k E_s)/ν); this bound removes the asymptotic k^(3/2) loss, not all dependence on k. One can retain both bounds (not sum their budgets). Valid for any AC moving cut with H≤h; H=0 treated as zero contribution for nonzero frequencies. On bounded scales k≤M the restricted integral of R_+≤M times this bound. Neither weighted integral proves unweighted integrability on arbitrarily high scales.

## 3. Signed stock ledger, no reset
For nondecreasing AC k(t), A'=R−P−k' A_k, A_k≥0. Differentiate A/k:
P/k=R/k−(A/k)'−k' A_k/k−A k'/k².
Since both last terms are nonpositive and kH≤Z/2,
∫_s^t (P+a0νB_H)/k ≤ A(s)/k(s)−A(t)/k(t)+(2411808359/330301440)ΔE.
Use the inherited A≤(41/4)H if desired; actual H≤h on running-max cut, not H=h. This is the same signed donor ledger and viscous reserve, not another dissipative term. No bound on ∫P_+ from this identity, no proof for remaining J_a+J_c or full S_K, no proof that an arbitrary path attains the small-tail regime uniformly without an unbounded cut. The stronger coefficient is due to the quantile controlling low strain; no empirical constants.

## 4. Executed regression and provenance
Local Python exact Fraction check, seed41605, 1000 synthetic radial distributions with 12 positive rational radii/weights: 3000 scalar inequalities passed (combined Jensen and kH bound, positive renewal envelope, energy payment), plus exact rational square check of 1/14 and radial integral coefficient. These are algebra checks, not nonlinear R³ trajectories or independent validation of the inherited Sobolev premise.
Reused actual 8 UNIFIED01 ZIP final fields, CRC PASS, reconstructed B vs stored trace, rFFT weights. Checked 48 cut/field pairs (k=2,4,6,8,12, terminal adaptive K), 16 with nonempty low-mode sets, max actual discrete Fourier strain / discrete Cauchy cap .9993053481633905, max excess 0. No application of continuum coefficient or small h to T³ archives. No new NS integration, no tail-resolution promotion. Local audit.py SHA256 a2b824f37bf26dfebc350c4a754a6339340be2d71752537b4fd8d1dda9810f39; result.json SHA256 1279131a62ae65ad3654f3fc3377da0560e83e5e0ac738f1e4a47ad22c2c1f5f. For exact scalar reproduction use the following standard-library checks:
```python
from fractions import Fraction as F
import random
a0=F(18990617,5898240)
assert 14**2*3315**2*129 <= 65536**2*65
assert F(1,8)**4+2*F(1,8)**2==F(129,4096)
assert a0*F(127,14)/4==F(2411808359,330301440)
rng=random.Random(41605)
for _ in range(1000):
    k=F(rng.randrange(1,100),10)
    r=[F(rng.randrange(1,200),10) for _ in range(12)]
    e=[F(rng.randrange(1,100),100) for _ in r]
    Z=sum(x*x*y for x,y in zip(r,e))
    H=sum(x**3*y/(x*x+k*k) for x,y in zip(r,e))
    BH=sum(x**5*y/(x*x+k*k) for x,y in zip(r,e))
    ell=sum(x**3*k*k*y/(x*x+k*k)**2 for x,y in zip(r,e))/H
    assert 2*k*H<=Z and BH>=k*k*H*(1/ell-1)
    f=max(F(0),F(141,14)-1/ell)
    assert max(F(0),F(127,14)*k*k*H-BH)/k<=k*H*f<=Z*f/2
```
For archived periodic reproduction compute L_v=sum_{0<r<k/8} r|û| using full Fourier multiplicity; discrete cap sqrt(2 H_low sum_{0<r<k/8}(r²+k²)/r). No transfer of normalized periodic thresholds. Archive IDs in RAW-QUANTILE-SHAPE01.
HEAD at beginning and before write 6d1c2e39fd2f423f9cb7c50bf0b6759338b4c013 (OCCUPATION04), reviewed its fresh note and MOVING-RENEWAL03/TAIL04. LOCAL-DONOR02 run 49164207968 remains 5/6 SUCCESS, 256³ active. No native dispatch, DNS duplication, schedule change, new PDE certificates or PDF in this targeted cycle. Choice of conservative 1/14 and test seed autonomous. Next: exploit the same H_low/H_z partition in the nonlinear signed remainder and seek unweighted high-scale control without assuming future regularity. R³ OPEN.
