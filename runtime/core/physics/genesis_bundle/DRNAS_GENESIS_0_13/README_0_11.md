# DRNAS GENESIS 0.11.0 — mixed action synthesis and proof-tactic selection

Continuation of the offline 0.10 prototype. All earlier engines, results and release notes are preserved. The common CLI is a dispatcher, not arbitrary cross-engine proof composition. No native CORE or GitHub integration.

## Reproduce

Use Python with assertions enabled (not `-O`) and pinned `requirements.txt`.

```sh
python -m pip install -r requirements.txt
python run_all.py mixed examples_0_11/mixed.json --seconds 100 --budget 60 > replay.json
python audit_mixed.py examples_0_11/mixed.json replay.json
```

The source/task hashes were written before running the numeric panel. `results_0_11.json` and `audit_0_11.json` are actual executed outputs. The external dispatcher provides a wall-time cap; the budget counts completed combinations of action parameter and proof tactic, not all arithmetic operations. The exact audit reconstructs rational certificate bounds via different polynomial arithmetic (Newton differences and Bernstein-Horner multiplication), and evaluates the Hessians with independent rational jets. The analytic lemmas below are mathematical arguments, not theorems verified by a formal proof assistant. The floating-point panel is not independently replayed by the rational checker.

## Model and objective

Natural normalized units, signature (+---), two scalar field gradients x,y in 3+1 dimensions. X=x·x, Y=y·y, Z=x·y, S=X+Y, D=XY-Z² (Lorentz products). N=||x||_E²+||y||_E²<=B, a frame-dependent component domain. The source grammar is

```
L = S/2 + a[C(S) - h² D + b h² D²], h=S-r, r=1/2
b=beta/B², beta in {0,1/8,1/4,1/2,1}
```

The author supplied the grammar, two alternative null envelopes, two proof tactics and the objective; the program synthesizes polynomial C, computes exact bounds and chooses the largest dip `1-v_perp²/c²` at S=r/3, with certified quadratic energy >=1/8. It is not unconstrained discovery of proof methods. At D=0 the D² interaction contributes no principal transverse term for a homogeneous background; the dip is a*S*h²/(1/2+a*C'(S)). Reentry at S=r persists. Three domains, five beta values, two null tactics and two energy tactics yield 60 candidate certificates. The same action is not used for all B.

## Null-cone certificate

Let v=1-2bD. The invariant Gram inequality (X-Y)²+4Z²<=B² follows from the triangle inequality applied to the per-coordinate vectors (x_i²-y_i²,2x_i y_i), each multiplied by its metric sign. Thus -(B²-S²)/4<=D<=S²/4 and v>=1/2 for beta<=1. Rotate the field-space amplitude of a null variation to the first field, so X changes by 2zt, Z by wt, Y is fixed and S changes by 2zt. Here z,w are the contractions of the two rotated background gradients with the null covector (including the amplitude scale). The coefficient of t² in the noncanonical part, divided by a, is identically

```
2[C'' - 2(v W + b D²)] z²
+ v (h w + 4Z z)² + 4 b h² (Y z - Z w)²,
W = D + 2hY + 4Z².
```

Symbolic expansion in `symbolic()` checks this square decomposition. From the previous p=2 identity, `W<=E=(3B²+6S²-6Sr+r²)/4`. In fact E>= (3B²-r²/2)/4 >= B²/2 for B>=1,r=1/2. Because v>=0, `vW+bD²<=E+b(D²-2DE)`. The convex quadratic in D is maximal at one of the endpoints of its allowed range. With m=(B²-S²)/4, n=S²/4, its difference at -m versus n is `(m+n)(2E+m-n)>=0`, so the negative endpoint is maximal. Replacing m by B²/4 is a looser but valid bound. Therefore both candidate null envelopes are

```
C''=2[E+b(2mE+m²)]
conditional: m=(B²-S²)/4; global: m=B²/4
C(0)=C'(0)=0.
```

C''>=0, and the null quadratic form is PSD even at h=0 without division. The old b=0 envelope is recovered exactly.

## Energy certificate and tactics

Write x=(t,u), y=(s,v), T=x0²+y0², P=||u||²+||v||², S=T-P. Then T<=(B+S)/2, P<=(B-S)/2. Use `d=max(P²/4,TP)` to bound |D|, and `M=max(3P,P+2T)` to bound the spatial Hessian norm of D; temporal Hessian norm <=2P. The identity D=||u wedge v||²-||t v-s u||² yields these bounds: on unit spatial variations, wedge derivative norm <=sqrt(P), second derivative norm <=1, wedge norm <=P/2, cross derivative norm <=sqrt(T). Hence H_D,space between -(P+2T)I and 3PI; H_D,time negative semidefinite. Gradient norms: spatial <=sqrt(P)(P+2T), temporal <=2P sqrt(T). Norm of each gradient of S equals twice sqrt of the corresponding P or T. Denote h0=|S-r|. The b=0 energy losses per unit a are (cf. README_0_10):

```
common=-2C'(S)+4d h0
space=common+4P C''+(P+2T)h0²+8P(P+2T)h0+8TP²
time=common+16TP h0+2TP².
```

For the extra b h²D² term, its Hessian is

```
2hD² H_S + 2h²D H_D + 2D² g_S g_S^T
+ 4hD(g_S g_D^T + g_D g_S^T) + 2h² g_D g_D^T.
```

Bounding operator norms using the above inequalities and dropping the two PSD outer products for the temporal lower bound gives these additional losses per b:

```
space: 4h0 d² + 2h0² d M + 8d² P + 16h0 d P(P+2T) + 2h0² P(P+2T)²
time:  4h0 d² + 4h0² d P + 32h0 d PT.
```

All factors besides -2C' are nonnegative. For each S replace T,P by the correlated upper bounds; d and M by their two upper-bound branches. Two methods:

1. Interval-factor tactic: split [-B,B] at r and 64 grid intervals, bound every factor individually using endpoints/convexity; C' monotone. Safe, possibly loose.
2. Bernstein tactic: substitute correlated P,T before expanding the entire polynomial in S, split at r for sign of h, enumerate both d and M branches and both energy blocks. Every resulting polynomial has degree <=5. Transform each polynomial on each of 16 intervals (plus root split) into Bernstein coefficients. The convex combination of coefficients bounds the polynomial above by their maximum. This captures cancellations/correlations lost in interval-factor bounding. Exact rational arithmetic, no sampling for the certificate bound.

Use H=max of losses, a=min(1,(1-margin)/H). Then time H_L and negative spatial H_L both >=(1-aH)I. Positive energy and null PSD imply real normal characteristics in [-1,1] via the symmetric definite companion argument in README_0_8 and README_0_10. Scope: constant-gradient backgrounds, classical linearized normal characteristics, not global nonlinear stability, UV completion or experiment.

## Results

All models selected by maximum dip use beta=0 and the Bernstein tactic. The best strictly mixed candidate in every domain uses beta=1/8, conditional null envelope and Bernstein energy tactic. It is certified but is less useful for this particular objective than the simpler action.

| B | best a | best loss H | best gain vs 0.10 | best mixed gain vs 0.10 |
|---|---|---|---|---|
| 1 | 7/376 | 47 | +1.2020% | -3.1359% |
| 3/2 | 7/1137 | 1137/8 | +1.2119% | -2.9039% |
| 2 | 7/2544 | 318 | +1.2167% | -2.7816% |

Equal reserve 1/8 throughout. The best interval tactic with beta=0 exactly reproduces 0.10's selected dip and H. At B=1 the mixed C coefficients and rational values are recorded in results. No optimality outside finite grammar. The numeric panel uses a shared new seed, 192 generated backgrounds and four controls per model/domain, six random spatial directions each. The six new models pass 7056/7056 directions, three reference models 3528/3528, all 10584/10584 total. Independent rational audit reconstructs all 60 certificates, tests 108 backgrounds and 648 null matrices (six new models), six reentry controls and rejects eight tampered certificates. This is a development panel, not an independent scientific benchmark. Numeric energy minima can be worse despite a better guaranteed lower bound; no assertion of overall physical superiority or scientific novelty.

Next: synthesize new proof decompositions rather than choose from the supplied portfolio, add independent tasks outside this scalar family, freeze novel task generators and measure transfer with ablations and failure traces. A failed sufficient bound is UNKNOWN, not a physical contradiction.
