# Third-Picard exact Fourier entry: beyond 1/11 on the periodic three-axis family

Continuation of 0345a28. Full unforced real mean-zero solenoidal T³ initial family u0=A(sin y,sin z,sin x−cos x sin y), nu=1/10. No numerical velocity trajectory or spectral cutoff needed for certificate. The paper's [paired Leray estimate (Zhang–Liu, arXiv:2612.05338v1)](https://arxiv.org/html/2612.05338v1) transferred to lattice sums as proved in 0345a28 is used with conservative rational C=77/200>2/(3sqrt(3)). Strict terminal threshold nu/C=20/77. No use of reserve 3/4 D3. Scope periodic data; not a general R³ theorem.

## 1. Analytic third Picard approximation, all generated modes

For a fixed base field U, write v=A v_1+A²v_2+A³v_3. v_1(t)=exp(nu t Delta)U; v_2 solves (∂t−nu Delta)v_2=B(v_1,v_1), v_2(0)=0; v_3 solves (∂t−nu Delta)v_3=B(v_1,v_2)+B(v_2,v_1), v_3(0)=0, exact Leray B=-Pi(a·grad b). The amplitude powers appear only as scalar coefficients, u0=v(0). For each Fourier mode represent time functions in exact basis t^p exp(−a t/10), p,a nonnegative integers. Products simply add p,a. The convolution projected by I−k⊗k/|k|² on each output is rational complex arithmetic. The mean-zero mode remains zero.

Primitive of monomial exp forcing at Fourier eigenvalue b=|k|²:
∫_0^t exp(−b(t-s)/10) s^p exp(−a s/10) ds.
If b=a, it is t^(p+1)exp(−b t/10)/(p+1). Else let d=(b−a)/10, polynomial Q(t)=sum_j q_j t^j with q_p=1/d and q_j=−(j+1)q_{j+1}/d. Then Q'+dQ=t^p and the integral equals exp(−a t/10)Q(t)−q_0 exp(−b t/10). All coefficients exactly rational; no near-collision division except exact a=b separated.

The three degrees have respectively 10, 32, 230 nonzero k,a,p terms. In code each higher degree zero initial value is checked exactly; the entire linear heat operator on v is checked against every convolution of total amplitude degree <=3 coefficient by coefficient. The exact residual of the true unforced NS equation is therefore precisely minus the sum of all B(A^i v_i,A^j v_j) with i+j>3, i,j=1..3. 9004 nonzero grouped residual terms, polynomial time powers ≤4. Every output mode included, including those outside the support of v (no finite-dimensional Galerkin residual). Symbolically exact verified initial jet A=1 still Z=1, Z'=0, Z''=303/400.

## 2. Interval improvement for exact time functions

A pointwise coefficient may be a sum of many cancelling exponentials; coarse independent intervals across a time slab would lose cancellation. For each k and amplitude degree, assemble its coefficient and derivative analytically (differentiate t^p exp(−a t/10)). At slab midpoint t_m, evaluate coefficient vector via outward BigInt interval. On full slab evaluate grouped derivative using outward basis intervals; positive powers of t multiplied by monotonic exponential intervals. If [D_l,D_h] encloses component derivative, then full component coefficient lies in midpoint box enlarged ±(dt/2)max(|D_l|,|D_h|). This is mean-value theorem; derivatives are of the analytic approximant/residual, not estimated from sampled data. Signed cancellations retained within same mode/degree in both midpoint and derivative. At terminal endpoint evaluate exact interval with radius zero. Multiply coefficient terms by positive Amax^degree and group per amplitude degree; triangle across degrees gives uniform result on −Amax<=A<=Amax. All coefficients in this example are pure imaginary (code asserts this rather than silently discarding real parts). Complex Euclidean norm via integer sqrt outward, output |k|^-1 exact rational sqrt enclosure.

All intervals fixed point integer units 10^-24; exponentials from positive Taylor expansion reciprocal with geometric remainder as previous verifier. Full slab length .01 used. Variant third-wide sums all products in exact integer scale 10^48, then outward divides once per group, improving precision and speed; both versions rigorous. All proof decisions BigInt; decimals merely display. Independent source generator and low-degree operator check use exact rationals. No hidden tail from high Fourier modes of residual.

## 3. Adaptive paired-Leray bootstrap

Same continuous energy inequality from 0345a28 for real mean-zero error w=u−v:
E' + nu D <= R+V sqrt(ED)+C ED, with E=X^-1(w), D=X^1(w), V=X^0(v), R=X^-1(res). The mixed term from exact symmetrized Leray is bounded by V sqrt(ED), only the self term gets the paired constant C=77/200. For each slab choose eta_j=previous central error upper+.002, beta_j=nu−ceil(C eta_j)−.001; under E<eta_j retain at least .001 D, and c_j=V_j²/(4 beta_j) bounds error exponential. Recurrence E_next <= (E_prev+dt R_j)/(1−dt c_j), all round outward, require E_next<eta_j. This provides a strict finite-time continuation certificate. For perturbation tube, let Amp_j be outward product of recurrence amplification ratios; choose initial radius ≤half minimum of each (eta_j−E_next)/Amp_j and half terminal (threshold−entry)/Amp_T. This guarantees each slab first-exit control and strict terminal entry for all smooth mean-zero real solenoidal perturbations in X^-1. The error perturbation does not assume any symmetry or fixed Fourier support.

At terminal time exact upper X^-1(v)+E < floor((20/77)10^24)/10^24 implies ordinary small-data global regularity via strict paired-Leray criterion and integral of X^1, not a numerically tested condition. Early-search variant checks safe slab supremum Vminus plus E<strict threshold then re-evaluates exact endpoint; all prior slabs already certified (N is maximum search horizon, stepsUsed actual). Wide variant fixed horizon.

## 4. Verified output

| Uniform Amax | T | approximate X^-1 upper | error upper | terminal upper | perturbation radius at least | Result |
|---|---:|---:|---:|---:|---:|---|
| 1/10 | 6 | .253737405 | .016023280 | .269760685 | 0 | UNKNOWN |
| 1/10 | 6.63 | .239882583 | .019617373 | .259499955 | .00001430 | PASS |
| 1/10 | 8 | .211047127 | .027894125 | .238941252 | .00008968 | PASS |
| 21/200 | 9 | .204800662 | .051023048 | .255823710 | .00005166 | PASS |
| 11/100 | 10 | .197952263 | .103828964 | .301781226 | 0 | UNKNOWN |
| 1/9 | 7 | .267734081 | .049370060 | .317104141 | 0 | UNKNOWN |
| 1/9 | 10 | .200813456 | .119903431 | .320716887 | 0 | UNKNOWN |
| 1/8 | 8 | — | — | — | — | bootstrap failed |

Exact integers in JSON, upper displays rounded upward and radii downward. In particular uniform Amax=21/200=.105 reaches upper 255823709263588155754222/10^24 < floor(20/77*10^24)/10^24=259740259740259740259740/10^24. Certified radius numerator 51666014845991488777; tube terminal upper numerator 256771473017233102796092, same denominator. For Amax=1/10 T=8 radius numerator=89686713434655127643. Both cover arbitrary mean-zero smooth solenoidal modes and all signed amplitudes in the respective interval, not a few numerical trajectories.

This extends the previous Amax=1/11 by 15.5%; at 1/10, later T=8 gives much stronger margin than first entry T=6.63. Attempts beyond .105 in this verifier are UNKNOWN, not counterexamples or a sharp boundary of the regular class. A=1 delayed growth still not reached, and the same-fluid infinite renewal proof remains open. GLOBAL REGULARITY — OPEN; 3/4 D3 untouched.

Run with node third_picard_fixed.js, third_picard_search.js, third_picard_wide.js; three raw JSON outputs included. All run the exact symbolic checks and outward arithmetic, no external packages. Code audited arithmetic certificate, not a formal Lean kernel verification.
