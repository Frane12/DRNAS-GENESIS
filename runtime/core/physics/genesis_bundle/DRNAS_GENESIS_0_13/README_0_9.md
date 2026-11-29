# DRNAS GENESIS 0.9.0 — certificate-guided structural synthesis

This executable continuation of GENESIS 0.8 synthesizes a polynomial background correction from a derived null-cone inequality. Previous modules, failed models, certificates and tests are retained. It is a bounded mathematical research prototype, not an unrestricted autonomous scientist or a native CORE integration.

## Run offline

Python 3; install the pinned dependencies in requirements.txt. Do not run with Python -O (assert-based verification).

```sh
python -m pip install -r requirements.txt
python run_all.py synthesis examples_0_9/synthesis.json --seconds 60 --budget 5000 > new_result.json
python audit_synthesis.py examples_0_9/synthesis.json new_result.json
python run_all.py synthesis examples_0_9/synthesis.json --seconds 60 --budget 5000 --audit new_result.json
```

`--budget` counts grid candidates; wall time is bounded by the outer dispatcher. Same-library replay is deterministic on this runtime but may differ in floating-point values or SymPy-generated symbol names on other versions/platforms. The independent audit reconstructs rational coefficient/energy certificates and tests exact jets, without importing SymPy, NumPy or the new synthesizer. It uses the previous independent rational jet implementation. It does not certify free-text diagnostic/proof annotations or replay the floating-point panel. The analytic arguments below are mathematical proofs, not formally verified proof-assistant theorems.

## Scope and diagnosis

Natural units with signature (+---), dimensionless gradient covectors x,y normalized by a free physical scale Lambda², X=x·x, Y=y·y, Z=x·y, S=X+Y, D=XY-Z². The domain is ||x||_E²+||y||_E²<=1 in one specified inertial frame; the action is Lorentz invariant but the component bound is frame-dependent. The results concern linearized classical principal symbols on constant-gradient backgrounds, not nonlinear global existence or quantum/UV consistency. No real experimental scale is assigned.

The program reads the 0.7 witness archive and the 0.8 reference. It rederives the previous obstruction for L=S/2+D f(S)+O(D²), using alpha=(A,T), beta=(b,0), S=bA, D=-b²T²/4. The coefficient of T² in the determinant of the null-direction Hessian is b⁶(f f''-2 f'^2)/8. If f has a nontrivial isolated analytic zero of order n>=1 at r, then its leading coefficient is -n(n+1)C²(S-r)^(2n-2), for f~C(S-r)^n. Thus exact homogeneous invisibility, an analytic interior reentry and subluminality on a whole stable neighbourhood are incompatible in this narrow class (see README_0_8.md for scope and argument). This diagnosis is a programmed theorem template, not a general automatic minimal-unsatisfiable-core finder. The author set the priority: retain reentry and causal/stable propagation, relax homogeneous invisibility. Another branch retains invisibility but removes reentry.

## Structural synthesis, rather than a fixed correction shape

The supplied repair template is L=F(S)-aD(S-r)², a>0. The root r=1/2 is recovered from 0.7. The engine treats F as an abstract function, differentiates the null variation of the Gram matrix, solves the determinant for F''/2 and constructs an upper envelope of the resulting threshold. It does not receive the target quartic correction as input.

After rotating the contracted field-space null vector to its first axis, the null form, after positive normalization, is

```
Q11 = 4(k-a(W-4 Z²)), Q12 = 4a Z (S-r), Q22 = a(S-r)²
k = F''(S)/2
W = 3XY+2Y²-2rY+3Z²
Det Q = 4a(S-r)²(k-aW).
```

Thus k>=aW suffices for positive semidefiniteness, including S=r, without dividing by (S-r)². A tighter bound than the constant majorant comes from the exact Gram discriminant:

```
|(X-Y)+2i Z| = |sum_mu eta_mu (x_mu+i y_mu)^2|
              <= sum_mu (x_mu²+y_mu²) <= 1.
G = 1-(X-Y)²-4Z² >=0.
W <= Wbar = -3S²/4+6SY-4Y²-2rY+3/4.
E(S) = (3+r²)/4 - 3rS/2 + 3S²/2.
E-W = 3G/4 + 4[Y-(3S-r)/4]² >=0.
```

On -1<=S<=1, E is convex and its maximum is U=(3+r)²/4 for 0<r<1. Both E(S) and U are sufficient majorants. The synthesizer integrates 2E and 2U twice, choosing zero constant and linear corrections, then enumerates their convex mixtures with theta=j/32 (j=0..32). The new generated correction shape is a[(3+r²)S²/4-rS³/2+S⁴/4]. The uniform shape is a U S². Both satisfy the null inequality; the convex mixture does too. There is no claim this is the exact optimal envelope over physically feasible Gram matrices or all possible actions.

## Energy and objective

On the fixed component unit ball, ||Hess S^n||<=2n(2n-1), n>=2, by product/chain rule, |S|<=1, ||grad S||<=2 and ||Hess S||=2. As in 0.8, ||Hess D||<=3, ||grad D||<=1 and |D|<=1/4 from the wedge identity. Consequently, for F(S)=S/2+sum c_n S^n, the perturbation Hessian norm is bounded by

```
h = sum_n |c_n| 2n(2n-1) + a[3(1+r)^2+2+9(1+r)].
```

Require h<=7/8. Then the temporal block K and full negative spatial block are >=(1-h)I. Null PSD and positive K,G imply real diagonalizable normal speeds in [-1,1], by the positive-inner-product companion argument and polynomial inequality of README_0_8.md. This is the certificate for every background in the unit ball and every direction, not just sampled points. Higher-derivative interactions, other fields, beyond-domain behaviour and physical realization are not certified.

For D=0 on homogeneous backgrounds the two squared speeds are

```
v_parallel² = F'/(F'+2S F'')
v_transverse² = 1-aS(S-r)²/F'.
```

The author selected the objective: maximize the transverse squared-speed dip at S=r/3, with ties preferring lower h and then lower theta. The scale is a=i/1024, i=1..64, and all 2112 scale/mix pairs are enumerated. 510 meet the energy criterion. The selected theta=1, a=1/64 gives

```
L = S/2 + 13S²/1024 - S³/256 + S⁴/256 - D(S-1/2)²/64.
```

Energy lower bound 21/128=0.1640625 vs reference 553/4096=0.135009765625. Squared-speed dip 4/6967 vs 5/9492 (ratio 37968/34835 = 1.08993828). The absolute change is small: at S=1/6, the dip in speed rather than speed squared is ~0.02871% of c vs ~0.02634% of c. At S=1/2 the transverse speed is exactly c, the parallel squared speed is 262/275 (speed ~0.97607749c vs ~0.926532c). This is not improvement in energy-conversion efficiency or measured physics. Grid optimality is relative to the generated mixture family, not to arbitrary field theories.

## Alternative relaxation

The engine truncates archived f(S) to its constant f(0)=-1/4 and obtains L=S/2-D/4. Null PSD follows from the normalized form diag(0,1/4); energy lower bound 1-3/4=1/4. It preserves exact homogeneous invisibility and satisfies bounded causality, but has no positive-S transverse reentry. This is a valid different target, not an equal solution to the original problem. This simpler control had already been considered in 0.7.

## Actual test results and limits

- Identical new synthetic 3+1 panel for 0.8 and 0.9: each 1028/1028 positive-energy backgrounds (1024 generated + 4 controls), 8224/8224 real causal normal-speed directions, tolerance 1e-9. Min energy eigenvalues 0.4749708172 and 0.5270198970, respectively. Max speeds within floating rounding of 1.
- Independent rational audit: re-enumerated all 2112 grid points; 132 backgrounds per model, 792/792 exact null matrices per model (selected repair and alternative relaxation), positive quadratic blocks, Gram bound identities, exact reentry, and original exact counterexample. Rejected 8/8 mutated certificate fields. Audit results do not independently certify the floating-point panel.
- Same-library replay succeeded. A budget of 10 candidates returns UNKNOWN. Previous independent 0.7 and 0.8 audits still pass. No full regression of all older engines has been run in this release.
- New structural capability is symbolic certificate synthesis in a narrow supplied ansatz and bounded search over two derived envelopes. The proof tactics, template, relaxation priority and objective were authored, not learned from arbitrary problems. It does not automatically create arbitrary new actions or discover arbitrary new constraints. No novelty claim: related multifield derivative actions were discussed in prior releases; the specific result has not been independently checked against the scientific literature here. No GitHub integration in this release.
