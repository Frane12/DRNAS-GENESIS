# DRNAS GENESIS 0.13 — pilot unknown catalogue, double-return candidate

Offline continuation of 0.12. This new module uses the existing Bernstein polynomial routines and independently checked Sturm engine, with a new author-specified grammar of classical two-scalar actions. The former package is retained. No GitHub/native CORE integration, no claim of independent discovery of a new law. The registry is a pilot, not yet an autonomous persistent scheduler.

## Reproduce

Use Python with assertions enabled and the prior requirements (`pip install -r requirements.txt`).

```sh
OPENBLAS_NUM_THREADS=1 python unknown_search.py > results.json
python audit_unknown.py > audit_0_13.json
```

The new search explores 120 models, changing two rational roots on the eighths grid, separation >= 1/4, the extra factor (1+S)^k for k=0,1, and two Young inequality weights t,u in {1,4}. It ranks by the minimum transverse squared-speed dip at the three interval midpoint probes. The model grammar, proof ingredients, domain and objective were chosen by the author; the search chooses the parameters, not its own research question. It does not prove a global optimum outside this finite grammar. Time is illustrative only. `results.json` records all scores, the selected parameters, ten certificates and numerical controls. The independent rational audit reconstructs the selected model and all bounds; the finite ranking check compares reported scores, not independent optimality over the grammar. Symbolic control tests also use SymPy.

## Analytic construction

In normalized units let eta=diag(+1,-1,-1,-1), x=grad(phi), y=grad(chi), X=x^T eta x, Y=y^T eta y, Z=x^T eta y, S=X+Y, D=XY-Z². Work on the frame-dependent Euclidean component ball |x|²+|y|²<=1. The action is Lorentz-scalar; the particular sufficient bound is frame-domain restricted. Constant-gradient backgrounds satisfy the shift-symmetric Euler-Lagrange equations. General backgrounds are assessed only locally through their principal symbol.

The grammar is L=F(S)-a D w(S), w=g^4, F=S/2+a C(S). With t,u>0 choose

C''=g² K, K=(4t+u/2)g²+(11+4/t)(g')²+(g'')²/(2u), C(0)=C'(0)=0.

After an orthogonal field-space rotation a variation along a metric-null covector has X -> X+2z e, Y unchanged, Z -> Z+v e. Its quadratic action coefficient is

Q2/a = (g² v + 8 Z g g' z)^2 + g² z² [2K -16Y g g' -2D(12(g')²+4g g'') -64 Z²(g')²].

The identity is checked by `symbolic()`. On the ball |Y|<=1, |Z|<=1/2, |D|<=1/4 (Lorentz signed Gram determinant equals a signed sum of wedge components; its magnitude is bounded by the squared Euclidean wedge). Young's inequality gives K >= 8|gg'|+11(g')²+|gg''|. Hence Q2>=0 for all null covectors and polarizations. If background contractions with the null covector vanish then the Gram variation is zero and the same conclusion holds.

Energy: let H be the 8x8 Hessian of L with respect to gradient components; H0=diag(eta,eta). Euclidean operator norms satisfy ||dS||<=2, ||d²S||=2, ||dD||<=2 and ||d²D||<=7. For the last bound use the Hessian formula in `hess`: terms Y HX+X HY (<=2), -2Z HZ (<=1), gx gy^T+gy gx^T (<=2 since gx,gy orthogonal), -2gz gz^T (<=2). The exact scalar absolute-value bounds b0,b1,b2,c1,c2 on w,w',w'',C',C'' yield ||H-H0|| <= a (7b0+(17/2)b1+b2+2c1+4c2)=aHbound. Choose a such that 1-aHbound>=1/4. The temporal Hessian and negative spatial Hessian are positive definite with this lower bound in the specified frame. For every unit spatial n the real symmetric principal pencil is P(v)=Ktime v²-Cmix v-Gspace, with Ktime,Gspace positive definite. Its roots are real (contract a complex eigenvector with its Hermitian conjugate to get a real quadratic with positive discriminant); P(±1) positive semidefinite by the null identity. For |v|>1, P(v)=|v|P(sign v)+(v²-|v|)Ktime+(|v|-1)Gspace positive definite. Thus all directional characteristic roots are real and at most luminal in magnitude, in the stated domain. This is not a quantum consistency or UV completion proof.

At any root of g, w=w'=w''=C''=0. Thus H=2F'(r)H0, with F'(r)>0; the full principal symbol is exactly conformal to the free one, including on inhomogeneous-gradient backgrounds. On homogeneous timelike backgrounds with S>=0, the speeds squared are c_parallel²/c²=F'/(F'+2S F'') and c_perp²/c²=1-a S w/F'.

### Minimal multiplicity within the stated grammar

Suppose w is nonnegative analytic with an isolated zero r in (0,1), a>0, and both modes must be luminal on all backgrounds in the ball at S=r. Nonnegativity forces w'=0. A homogeneous background at r implies F''(r)=0 by the parallel speed. For inhomogeneous constant gradients x=((1+r)/2,0,0,0) and y=(0,(1-r)/2,0,0), S=r and D<0; the Hessian has additional term -aD w'' dS dS^T. Along a metric-null covector with nonzero field contractions it cannot have both luminal modes unless w''(r)=0. A nonnegative analytic isolated zero has even multiplicity, hence at least four. The fourth power grammar is sufficient with the correction above. This necessity is not a no-go theorem for arbitrary L(S,D), additional terms/fields, or nonanalytic functions.

## Executed results

Selected g=(1+S)(S-1/4)(S-7/8), t=u=4, a=768/23209. C''=g²[18g²+12(g')²+(g'')²/8]. Domain |x|²+|y|²<=1; energy reserve >=1/4. Ten exact polynomial bounds independently checked via stdlib rational Sturm verifier. All 4144 directions across 518 gradient backgrounds passed numerical stability/characteristic checks at tolerance 1e-9; 48 directions at exact-root controls, max speed error 6.7e-16. The separate symbolic audit directly differentiates the action along 40 null variations at rational inhomogeneous backgrounds and rejects four tampered results. Neither numerical sample establishes a uniform theorem by itself; the analytic bounds do. The third extra root S=-1 lies on the domain boundary and is not one of the two positive interior return surfaces.

At the three probe values S=1/8,9/16,15/16, transverse squared-speed dips are about 1.02121e-6,2.01145e-5,2.96668e-6. The effect is small and values dimensionless; no physical scale or material is identified. The underlying fields are hypothetical classical scalars, not electromagnetic fields or graviton modes. Related multi-field sound-speed analyses are known, e.g. Langlois and Renaux-Petel, JCAP 04 (2008) 017, https://doi.org/10.1088/1475-7516/2008/04/017; Langlois et al., Phys. Rev. D 78, 063523 (2008), https://doi.org/10.1103/PhysRevD.78.063523. No exhaustive novelty audit.

The initial registry `unknown_catalog.json` keeps two observations and two open tasks, authored rather than autonomously generated. Future work: actual persistent evidence-driven question selection, stronger bounds, comparison to alternative grammars and independent literature/physical validation.
