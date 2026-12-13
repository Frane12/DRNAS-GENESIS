# RAW-ANGULAR-MID12 — exact solenoidal angular refinement
13.12.2026. Continuation of RAW-MID-BAND11 and LOW-CLOCK10. Smooth real solenoidal unforced NS, physical R³ L² and unitary Fourier, with sufficient trilinear integrability. Finite periodic field replays separately. General R³ regularity OPEN.

## 1. Retain the cross product in all three paired roles
Use m(r)=r³/(r²+k²), dH_r=m(r)dε(r), S(r)=(2π)^(-3/2)∫_{|q|≤r}|q||û(q)|dq, and P_(Q,R] as in MID-BAND11. For sorted closed-triad radii 0<a≤b≤c≤a+b, let d=a/b∈(0,1], x=(c−b)/a∈[0,1], s=c/b=1+dx, v=m(c)/m(b), w=m(a)/m(b). Write A=|p×q| (not quantile H). Solenoidality gives |q·û_p|≤A|û_p|/|p|, also for complex Fourier vectors. After pairing transported/tested modes, the three advector roles have total coefficient at most
A[(m(c)−m(b))/a+(m(c)−m(a))/b+(m(b)−m(a))/c],
before the common pairing factor 1/2. Heron's identity implies
A/(a√(bc))=√((1−x²)(1−d²(1−x²)/(4s)))≤√(1−x²).
After division by a√(m(b)m(c)), the coefficient is bounded by
√(1−x²)[√s(v−1)/d+√s(v−w)+(1−w)/√s]/√v.
The bracket divided by √v increases in v: it has form C√v+D/√v with C>0 and D≤−√s/d+1/√s≤0. It decreases in w. Since 0≤r m'/m≤3, use v≤s³ and w≥d³ to obtain the bound
√(1−x²)L, L=x(s+1+1/s)+s²+s^(-2)−d³(s^(-1)+s^(-2)).
Continuous extension to d=0; collinear/zero measure degeneracies vanish. No optimality claim.

## 2. Exact polynomial certificate, not sampled maximization
N=s²L=x(s³+s²+s)+s⁴+1−d³(s+1). The degree (8,10) polynomial
100 s⁴−9(1−x²)N²
is strictly positive on [0,1]². The supplied standard-library Fraction checker expands it, converts the exact power coefficients into tensor Bernstein coefficients, and subdivides both coordinates by de Casteljau at 1/2 until all coefficients on each leaf are positive. Conversion uses b_ij=Σ_{p≤i,q≤j} c_pq binom(i,p)binom(j,q)/(binom(8,p)binom(10,q)). Bernstein basis functions are nonnegative and sum to one. Seven covering leaf boxes, depth 2, smallest coefficient 7770567/655360>0. Thus the bound is ≤10/3 everywhere; 10000 additional exact rational triangle fixtures pass. Fractions, not floating optimization, decide the certificate.
Keeping the same MID-BAND11 common symmetric mask, minimum-radius reordering and Cauchy in the two larger radii [max(a,Q/2),R], the pairing factor 1/2 cancels the 2 in the weighted mass. Ties split symmetrically. Fubini gives
|P_(Q,R]| ≤ κ ∫_[Q/2,R] S(r)dH_r, κ=10/3.
This bounds the signed work's magnitude, not its sign.

## 3. One existing viscous budget
On H=h, L_m>0, 0<θ<2, Q≤k/2, the entire remainder is paid once:
(log k)' + (2−θ)ν B_H/L_m ≤ P_≤Q/L_m + L_m^(-1)∫_{r≥Q/2}[κ S(r)−θνr²]_+ dH_r.
By the physical Fourier-ball bound S≤√h r√(r²+2k²)/(2π), the sufficient positive-excess support ends at R_h=k√(2/((2πθν/(κ√h))²−1)) when the denominator is positive. θ=1 and h≤3π²ν²/275 give R_h≤k/4, versus 4π²ν²/825 with κ=5. This is 2.25 times the admissible h for this specific localization step, not an enlargement of an independently proved invariant small-data threshold. The low-clock coefficient becomes 25/(12√6π)=.270728055984 versus .406092083976. Keep Q(t)=min(k/2,Q0(1+D/D0)^(1/3)) and the finite energy-paid integral of LOW-CLOCK10. No new dissipation.
The remaining time integral of the localized positive excess is OPEN. In particular no future regularity, phase alignment or small tail is assumed.

## 4. Executed tests and scope
[check.py](../evidence/RAW-ANGULAR-MID12/check.py), [exact.json](../evidence/RAW-ANGULAR-MID12/exact.json). Local SHA256 check.py c8e7ba9ea39c32a743b1bbd4e07044669b55738fcdad5178fcbd004d05f5575b. Use python check.py. Independently re-evaluated full projected advection and rotation on 14 initial/final Fourier fields, original LOW-CLOCK10 ZIP SHA256 74959af8a6e7a469597c6e01cb639aedaa8f69249403fb021f1ca7d8bf189308, manifest checked before computation. 280 bands (222 nonzero), 56 ledgers, all pass tolerance 2e−12. Max full RHS difference 1.4363622486633974e−15, band defect 5.551115123125783e−17. Maximum actual/cap .00575773555. Mean sufficient positive-excess bound reduction 33.3538% (33.3380–33.4166%) compared with κ=5, but zero excess in 0/56. No assertion of actual work reduction, no new DNS time integration, no promotion of original tail-screen status. These are related archived T³ fields, not independent trajectories or R³ tests.
[replay.py](../evidence/RAW-ANGULAR-MID12/replay.py), [summary.json](../evidence/RAW-ANGULAR-MID12/summary.json). Local replay.py SHA256 e0d393b17ddb3e81035ad80077b64761f831757d812992ffb1b9736ac19454c2; full local replay.json SHA256 811a5790b4a7bb6ffeef3d99cfe46aa0ee2619c8e717eee798c9ea5cba1d818b. Extract the original LOW-CLOCK10 ZIP, then OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python replay.py PATH. Binary input and full replay remain local; remote summary only. Exact geometry and frozen audit workflow is separate from native CORE and new DNS.
Initial HEAD 95af8ae57de0ae717b3e0cb196f8239d1730e841. Autonomous rational constant/fixture seed; no literature novelty claim. Preserve MID-BAND11, QUARTET-SPLIT11 and their independent budgets. Next target signed localized middle-band lifetime with validated time and continuum residual. R³ OPEN.
