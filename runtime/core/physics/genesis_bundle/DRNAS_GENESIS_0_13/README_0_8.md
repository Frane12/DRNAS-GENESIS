# DRNAS GENESIS 0.8.0 — repair by mathematical obstruction

Offline executable continuation of 0.7 (README_0_7.md). Adds a proof-guided repair backend for a narrow class of O(2)- and shift-invariant two-real-scalar derivative actions. Previous modules and results retained. This is not an autonomous general theorist or an integrated C++ CORE release.

## Reproduce

```sh
python -m pip install -r requirements.txt
python run_all.py repair examples_0_8/repair.json --seconds 60 --budget 10000 > new_result.json
python audit_repair.py examples_0_8/repair.json new_result.json
python run_all.py repair examples_0_8/repair.json --seconds 60 --budget 10000 --audit new_result.json
python audit_action.py examples_0_7/reentrant.json results_0_7.json
```

The new task reads the archived 0.7 selected root and status; the old certificate can be independently replayed by the last command. Python -O must not be used (assert-based verifier). `--audit` is a same-library replay and numerical output may differ across platforms. `audit_repair.py` independently enumerates the grid and checks the selected rational bounds plus 792 exact rational null-cone checks on 132 backgrounds; it does not formally certify the general mathematical proofs or replay the numerical panel. Timing is bounded by the dispatcher, and budget counts grid points, not every operation. Source and task hashes bind each result to its input; release_hashes_0_8.json records files. Logs record successful actual runs.

## Problem and scope

Use natural units with a free normalization scale Lambda, flat metric eta=diag(1,-1,-1,-1). For x=∂phi/Lambda² and y=∂chi/Lambda² (covector components), define X=x eta x, Y=y eta y, Z=x eta y, S=X+Y, D=XY-Z². Physical Lagrangian density is Lambda^4 times the dimensionless L. Fixed inertial-frame domain ||x||_E²+||y||_E²<=1. The action is Lorentz invariant, the component bound is a frame-specific bounded test domain. Constant gradients solve the shift-symmetric field equations. We prove positivity of the quadratic kinetic and spatial forms and real characteristic normal speeds <=1 for such backgrounds, in every spatial direction in that frame; not nonlinear global existence, quantum consistency, UV completion, or physical realization.

## 1. Extended obstruction: analytic invisible-background actions

Suppose L=S/2+D f(S)+D² h(S,D), analytic near D=0 and a positive interior reentry r, with f nonzero and an isolated zero at r, and a positive quadratic energy homogeneous neighbourhood. On 1+1 backgrounds, let U=(phi_t,chi_t), P=(phi_x,chi_x), alpha=U+P, beta=U-P. Rotate beta=(b,0), alpha=(A,T). Then S=bA, D=-b²T²/4. Direct differentiation gives

    det Hess_(A,T) L = b^6 T² [f(S) f''(S) - 2 f'(S)^2]/8 + O(T^4).

Higher powers of D do not change this coefficient. If f(S)=C(S-r)^n+O((S-r)^(n+1)), C!=0, n>=1, then

    f f'' - 2(f')² = -n(n+1) C² (S-r)^(2n-2) + O((S-r)^(2n-1)).

Therefore at fixed nearby S != r the leading coefficient is negative, and for sufficiently small nonzero T the determinant is negative. In a stable homogeneous neighbourhood K,G stay positive by continuity. The Hessian along alpha is a positive factor times the principal symbol at a Minkowski-null direction, so its negative determinant yields a real characteristic outside the light cone (det approaches +infinity at large |lambda|). This also obstructs all such actions in 3+1, since the 1+1 subset is included. The program checks the leading coefficient symbolically and the power-root identity; the above reasoning extends it to all analytic higher-D terms. Not a no-go for all field theories or for nonanalytic or higher-derivative Lagrangians.

## 2. Search and repair

The developer supplied a relaxation grammar: retain the reentry r learned from the old result; add e*S^p, p=2..6, relax exact homogeneous invisibility, keep shift and O(2) symmetries, and vary the interaction scale a. The sufficient uniform bound on F'' excludes all single monomial powers p>2 (F''(0)=0); this exclusion is a limitation of the sufficient certificate, not proof those powers are impossible in broader families. The remaining grid is a=i/1024 (i=1..64), e=j/1024 (j=0..128), r=1/2. The program maximizes transverse squared-speed dip at S=r/3 subject to a proven energy lower margin 1/8 and the null bound below; ties prefer smaller e. 8256 pairs enumerated; 2631 pass null bound; 529 also pass energy bound. Selection:

    L = S/2 + e*S² - a*D*(S-r)²
    a=15/1024, e=23/512, r=1/2.

The user-facing result is an exact certificate on the stated domain, not merely sample statistics. The grid and objective are design choices; no global optimum over all possible Lagrangians is claimed. Old f=-1*(S-1/2)^2 is not retained in magnitude: a has been reduced substantially. The selected form is a new project candidate, not necessarily a new result in the scientific literature.

### 2a. Analytic null-cone certificate (3+1)

For a null covector variation in the field amplitudes, rotate the two field indices so the contracted background gradient vector is (z0,0); if z0=0 the null form vanishes. Divide the nonzero second variation by 2*z0². Write w=S-r and W=3XY+2Y²-2rY+3Z². The resulting symmetric matrix Q is

    Q11 = 4[e-a(D+2Yw)]
    Q12 = 4aZw
    Q22 = a w²
    det Q = 4a w²(e-aW).

By the Euclidean Cauchy inequality, for b1=||x||², b2=||y||², |X|<=b1, |Y|<=b2, Z²<=b1*b2. Consequently

    W <= 6 b1 b2 + 2 b2² + 2r b2
      <= (6+2r)b2-4b2² <= (3+r)²/4.

Since D+2Yw=W-4Z², Q11>=0 also when w=0. Thus e>=a*(3+r)²/4 is sufficient for Q>=0 at all null covectors. At the chosen grid point the margin e-a*49/16=1/16384, exact. The code checks the determinant and completing-the-square identities symbolically. This is a sufficient inequality, not a necessary one.

### 2b. Analytic positive quadratic energy

Let Wedge=x∧y, with the induced Lorentz bilinear form J of operator norm 1 in the Euclidean bivector basis. D=<Wedge,J Wedge>. On the unit ball, ||Wedge||<=1/2, ||dWedge||<=1 and ||d²Wedge[v,v]||<=||v||² by the product rule and Cauchy. Therefore |D|<=1/4, ||∇D||<=1, ||Hess D||<=3. Also |S|<=1, ||∇S||<=2, ||Hess S||=2. With R=1+r, ||Hess S²||<=12, and product rule gives

    ||Hess[D(S-r)²]|| <= 3R²+2+9R.

Thus the operator norm of the interaction Hessian relative to the canonical Hessian is bounded above by h=12e+a*(3R²+2+9R)=3543/4096<1. By restriction to temporal and spatial subspaces, K>= (1-h) I and the full six-dimensional negative spatial Hessian likewise. The exact lower bound is 553/4096≈0.13501 (dimensionless). It does not mean that this is the actual minimum eigenvalue.

### 2c. Characteristic speeds

For any unit spatial n, the 2x2 quadratic principal symbol is M(lambda)=K lambda²-B lambda-G, with K,G positive. Both M(1),M(-1) are positive semidefinite by 2a. For lambda>1,

    M(lambda) = lambda M(1)+(lambda-1)(lambda K+G) > 0.

The corresponding relation with B reversed gives M(lambda)>0 for lambda<-1. The companion [[0,I],[K^-1 G,K^-1 B]] is self-adjoint in the positive inner product diag(G,K), giving real, diagonalizable characteristic speeds. This is an analytic bound on the classical principal symbol for every direction in the normalized domain.

### 2d. Homogeneous response

In the homogeneous case S>=0,D=0, the temporal eigenvalues along and orthogonal to the background field-space velocity are 1+12eS and 1+4eS, while the spatial eigenvalues are 1+4eS and 1+4eS-2aS(S-r)². Hence

    c_parallel²/c² = (1+4eS)/(1+12eS)
    c_transverse²/c² = 1-2aS(S-r)²/(1+4eS).

The transverse branch has a local minimum at S≈0.163465709 (v/c≈0.9997365118), returns exactly to c at S=1/2, and at S=1 has v/c≈0.996890862. At S=1/2 the parallel branch has v/c≈0.9265319954. The homogeneous trajectory is altered, unlike the original goal. In the old exact counterexample background x=(1/2,0,0,0),y=(0,1/16,0,0), direction n=(1,0,0), max |lambda| goes from 1.0024682006204528 to 0.99977064096889.

## 3. Numerical and independent rational checks

1024 fresh synthetic backgrounds plus 4 controls (includes the original witness and a pure-spatial test), 8 directions each, total 8224 directions. Some points lie on the ball boundary up to floating precision. 1028/1028 full quadratic energy positive; 8224/8224 real and <=1 with tolerance 1e-9; measured min energy eigenvalue 0.4620421484375, max speed 1.0000000000000002 (floating roundoff). Separate Python Fraction-only checker re-enumerated grid, verified all certificate inequalities, reproduced original counterexample, checked exact homogeneous reentry, verified 792/792 null matrices with second-order rational jets (132 backgrounds, three rational directions and both signs), and rejected 6/6 mutated certificates. A separate replay of the 0.7 audit passed; the numerical panel is not itself independently certified. The 0.8 results are developmental, not externally blind. The source uses SymPy and NumPy; the independent rational verifier does not. No physical scale, measured data, empirical prediction or confirmed scientific novelty.

## 4. Related literature and next goal

General two-field kinetic actions and their perturbation speeds are well studied (Langlois et al., Phys. Rev. D 78, 063523 (2008), https://doi.org/10.1103/PhysRevD.78.063523). Related superluminality obstructions in a different gravitational class: Mironov, Rubakov, Volkova, arXiv:2005.12626 (2020). A targeted search has not established whether this specific restricted no-go or repair has been published. An independent literature review, stronger coefficient bounds, generalized EFT operators and experimental relevance are needed. The analytic insight and allowed relaxation grammar were designed in the course of assistant-led development; the program searches parameters and checks certificates, not unconstrained autonomous theorem discovery. No GitHub integration in this release.
