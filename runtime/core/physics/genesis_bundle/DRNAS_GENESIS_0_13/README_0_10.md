# DRNAS GENESIS 0.10.0 — bounded interval certificate synthesis

Continuation of the offline 0.9 prototype. All earlier engines, their results and release notes are retained. `README_0_9.md` describes the immediately preceding method. No native CORE/GitHub integration. The common dispatcher routes tasks; it does not prove arbitrary statements across engines.

## Reproduction

Install the pinned packages in `requirements.txt`. Python assertions must be enabled (do not use `-O`). From this directory:

```sh
python -m pip install -r requirements.txt
python run_all.py extension examples_0_10/extension.json --seconds 100 --budget 81 > replay.json
python audit_extension.py examples_0_10/extension.json replay.json
python find_extension_witness.py
```

`results_0_10.json`, `audit_0_10.json`, `counterexample_0_10.json` are the executed outputs. `release_hashes_0_10.txt` freezes the search code and task before the numeric panel. The grid budget counts structures, not individual arithmetic operations. The outer dispatcher supplies a wall-time cap. Numeric replay may differ at the rounding level across platforms. The separate rational audit recomputes the certificate coefficients, selection, interval arithmetic, and exact sample checks without importing the generator, NumPy or SymPy. It does not certify arbitrary prose or the floating-point panel. Analytic inequalities are documented mathematical proofs, not machine-formalized theorems.

## Problem and domain

Natural units, signature (+---). Two dimensionless constant gradient covectors x,y normalized by a free scale Lambda². X=x·x, Y=y·y, Z=x·y (Lorentz scalar products); S=X+Y, D=XY-Z². N=||x||_E²+||y||_E²<=B, with B=1,3/2,2 in a specified inertial frame. B is the *squared* Euclidean norm bound; doubling B increases the norm radius by sqrt(2). The action is Lorentz invariant, its certified component domain is frame dependent. Only linearized classical normal characteristics and positive quadratic energy on constant-gradient backgrounds are considered. This is not nonlinear global stability, UV/quantum completion, or an experimentally established model.

The author supplies a finite grammar L=S/2+a[C(S)-D(S-r)^p], p in {2,4,6}, a>0, r=1/2 from the earlier candidate, and nine convex mixtures of two sufficient majorants. The generator derives C by integration, verifies symbolic identities for all three orders, and selects the largest squared-speed dip at S=r/3 among these candidates, with a>=0, a<=1 and quadratic energy lower bound 1/8. It does not autonomously invent the ansatz, proof tactics, constraints, or objective. At most 81 structures (27 per domain) are enumerated; the scale is solved exactly, not gridded. A candidate is selected independently for each B: the same L is NOT certified on all domains.

## 1. Null-cone certificate

After field rotation aligning a contracted null amplitude with field 1, write h=S-r, k=F''/2 for F=S/2+a C. With null variations X->X+2zt, Z->Z+wt, Y fixed, the second-order quadratic form Q obeys

```
A=p(p-1)/2; C_p=p(p+1)/2
W=A D+p Y h+p² Z²
Q22=a h^p
Q11=4[k-a h^(p-2)(W-p² Z²)]
Q12=2 a p Z h^(p-1)
det Q=4 a h^p [k-a h^(p-2) W]
G=B²-(X-Y)²-4Z² >=0
E_p(S)=[C_p(B²-S²)+((p+1)S-r)²]/4
E_p-W=C_p G/4+p²[Y-((p+1)S-r)/(2p)]² >=0
```

The Gram bound follows from the complex triangle inequality, as in 0.9. E_p is convex, nonnegative on [-B,B], and E_p(-B)>=E_p(B); |h| is maximized at -B. Therefore both conditional h^(p-2)E_p and constant U=(B+r)^(p-2)E_p(-B) majorize the necessary W term, including the degenerate root. Use

```
C''(S)=2[theta h^(p-2) E_p(S)+(1-theta) U], theta=j/8, j=0..8
C(0)=C'(0)=0.
```

This ensures Q positive semidefinite without division by h at reentry. The generator integrates twice and reconstructs each polynomial exactly. Sufficiency does not imply that these envelopes are the globally optimal repairs.

## 2. Improved energy certificate

Split N=T+P, T=x0²+y0², P=||x_sp||²+||y_sp||²; S=T-P. Write x=(t,u), y=(s,v). D=||u wedge v||²-||t v-s u||². The first term lies in [0,P²/4] and the second in [0,TP]. For unit spatial variations, the wedge derivative norm is <=sqrt(P), second directional derivative <=1, wedge norm <=P/2, and the cross derivative map of tv-su has norm sqrt(T). Consequently H_D,space >=-(P+2T)I and ||grad_space D||<=sqrt(P)(P+2T). For temporal variations H_D,time<=0 and ||grad_time D||<=2P sqrt(T). Also ||grad_space S||=2sqrt(P), ||grad_time S||=2sqrt(T).

For f=-a h^p, f''<=0, the negative spatial block has F contribution >=2F'-4P F''; the temporal block >=2F' since F''>=0. Use |D|<=max(P²/4,TP), D>=-TP, D<=P²/4. Let b0=|h|^p, b1=p|h|^(p-1), b2=p(p-1)|h|^(p-2). Then the loss from canonical energy 1, divided by a, is bounded by:

```
common=-2C'(S)+2 max(P²/4,TP) b1
Lspace=common+4P C''(S)+(P+2T)b0+4P(P+2T)b1+4TP² b2
Ltime =common+8TP b1+TP² b2
```

For each interval [l,u] partitioning [-B,B] (64 uniform intervals, plus split at r), bound P<=(B-l)/2, T<=(B+u)/2, |h|<=max(|l-r|,|u-r|), E_p<=max(E_p(l),E_p(u)) by convexity, C'(S)>=C'(l) by monotonicity. Replace all positive factors by their bounds and take the maximum of the two losses over all intervals, H. Then both energy blocks >=(1-aH)I for every allowed background. The generator solves a=min(1,(1-margin)/H); the dip at fixed S is increasing in a for a fixed correction shape since it is of form a b/(1/2+a d) with positive denominator. No global optimum outside this finite grammar is implied.

For K and G positive and K±Bmix-G PSD (Bmix the principal cross block, not domain B), the companion is self-adjoint in diag(G,K), all characteristic normal speeds are real, and M(lambda)=lambda M(1)+(lambda-1)(lambda K+G)>0 for lambda>1; analogous argument for lambda<-1. See README_0_8.md. Therefore speeds lie in [-1,1] in the certified component domain.

## 3. Results

All three best models use p=2, theta=1. The generated polynomial is

```
L_B=S/2+a_B [(3B²+r²)S²/4-r S³/2+S⁴/4-D(S-r)²]
```

| B | a_B | lower energy bound | dip 1-v_perp²/c² at S=1/6 | numerical pass (old/new) |
|---|---|---|---|---|
| 1 | 112/6089 | 1/8 | 112/165943 | 3112/3112, 3112/3112 |
| 3/2 | 56/9207 | 1/8 | 7/31288 | 2648/3112, 3112/3112 |
| 2 | 8/2943 | 1/8 | 8/79895 | 1769/3112, 3112/3112 |

Homogeneous D=0: parallel speed squared F'/(F'+2S F''), transverse speed squared 1-a S(S-r)^p/F'. At S=r, transverse speed equals c in each model. The same-domain dip increases 17.5560% compared with 0.9, but the new selected energy reserve 1/8 is smaller than the old guaranteed 21/128. At equal reserve 21/128 use a=107/6089, dip=428/663497, gain exactly 745469/663497-1=12.3545%. This improvement is in a small dimensionless squared-speed dip, not energy conversion. The wider-domain models have weaker interaction: B=2 retains about 17.44% of the old unit-domain dip, not an improvement in dip at that B. The 0.9 bound applies only to B=1.

Fresh synthetic panel: 389 backgrounds per model (384 generated and five controls) and eight directions each, shared seeds and directions, six model/domain pairs. Each of the three new models passes 3112/3112 directions with positive quadratic energy, real normal speeds, and null PSD (tolerance 1e-9), 9336/9336 total. Old 0.9 passes 389,379,298 of 389 positive-energy backgrounds, respectively. The old model is not claimed to fail in its own certified domain. Exact audit confirms 81 rational certificates, 234 rational backgrounds across nine best-by-order models, 1404 exact null matrices, nine reentry checks, and rejects 8/8 mutations. The first audit attempt disagreed about trailing polynomial zero coefficients for the constant majorant; normalizing the polynomial representation fixed that verifier-only issue. No tuning of the generator or panel followed the failure.

## 4. Rational counterexample beyond 0.9 domain

`counterexample_0_10.json` contains exact covectors with N=67/48, unit direction n=(1,8,-4)/9. Both energy blocks of 0.9 are positive definite, but a diagonal entry of the null matrix is -21742085/7739670528. Thus M(±1) is not PSD; continuity and positive leading K imply a real characteristic outside [-1,1]. Numeric max absolute speed ~1.00193069 c (not an exact root). Independent rational checker confirms the original witness and both new extended-domain models pass the same configuration. This is not a counterexample to the original B=1 theorem.

## Limits and next step

Three hand-selected powers and two sufficient envelopes are not unrestricted structural search. The proof tactic (split time/spatial components and cover S by intervals) was supplied by the author; the machine computes, compares and certifies the candidate parameters. No scientific novelty or physical realization is established. This release does not reproduce every older module. Next: generate broader correction operators, including mixed D powers, synthesize alternative bounds and choose among proof tactics using failure evidence; retain exact domain/energy/cost contracts.
