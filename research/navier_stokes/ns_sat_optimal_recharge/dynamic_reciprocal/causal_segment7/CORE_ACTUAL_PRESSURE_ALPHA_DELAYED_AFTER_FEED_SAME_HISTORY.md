# CORE: actual delayed quadratic response after initial pressure/alpha feed on the same smooth history

**DOKAZANO, extension of cfaf4c57e4ab4e7628ebece4dfe7ebbe32e46f39:** on each selected fixed-data fixed-positive-viscosity trajectory, the short initial adverse active window extends to a much longer actual window with strong feeding and a very weak cumulative quadratic response. A still later fixed local interval shows that the quadratic response itself genuinely grows, but does not force reversal or strict dominance. Across different initial data, this yields unbounded positive clock-source inputs with vanishing quadratic expenditure, not a singularity or infinite regenerations on a single datum. No new J_E/A, ¾D3.

Use exactly the previous actual compactly supported family at one fixed L (chosen before σ), fixed nonzero pressure perturbation δ,η, fixed density regularizer ε_L, threshold 1, exact viscosity ν=ν(σ)∼σ with χ(0)=χ0>1. Each σ>0 defines one genuine NS path, not prescribed Euler. All source notation as in previous archive. Uniform high Sobolev local estimates and actual pressure/Y′/K′ continuity used there give a fixed small T0>0, independent of σ, on which
```
0<c0≤Y′,K′≤C0,
0<c0≤Π0,Πb,ΠW≤C0,
U,Z,c,B bounded above and bounded away 0,
all required smooth time derivatives uniformly bounded.
```
The constants are for the fixed localized family, not universal energy-only. This follows by choosing T0 small using uniform smooth local bounds around its limiting smooth Euler base, with actual positive initial derivatives uniformly separated from zero. No global future regularity. At t=0, Y∼σ, K∼σ and B′=O(σ); the latter relies on exact anti-equivariance at base, not arbitrary assumed cancellation. Integrating gives for 0≤t≤T0
```
Y,K ∼σ+t, k=O(σ+t), B′=O(σ+t),
χ,X,V=BX ∼ (σ+t)/σ,
p_hat=Π0/(2ν²c²)∼σ^-2,
Y_p=ΠW/(2ν²c²)∼σ^-2.
```
Here ∼ means both strict upper/lower bounds with constants independent of small σ, not exact asymptotic equality; p_hat and Y_p remain actual pressure coefficients. Shrink T0 if necessary. From actual equations
```
χ_t=(Y′/Z−4k²−2νc k)/(νc)  (equivalently χ'=χ(-2νc+Y′/Y−4k)),
X_t= [K′−K(2νc+2k+B′/B)]/(νcB).
```
For χ this includes both Z and c differentiation: Y′/Z stays strictly positive while O((σ+t)^2) corrections small. Likewise K′ positive. Thus on this particular short physical interval χ_t and X_t ∼σ^-1. No universal monotonicity extrapolated. Therefore χ remains active, ξ≥ξ0>0, s′=2νc∼σ, χ_s∼σ^-2 and ξ_s=χ_s/χ²∼1/(σ+t)^2. Also
```
L_*=(B′−2K)/(2νcB)=O((σ+t)/σ).
```

## Actual delayed window t_end=σ^β, 1/3<β<1

This extends [0,λσ] along the same actual solution without reset and eventually goes well outside fixed threshold proximity since χ(t_end)∼σ^(β−1)→∞ across chosen data. On entire [0,t_end], exact signed alpha input I_thr,s=ξ(Y′/Z−4k²)/(2ν²c²) is strictly ≥C/σ²; true pressure input ξ Πb/(2ν²c²B) likewise. Their accumulated positive amounts have both upper and lower bounds order σ^(β−1), diverging across family:
```
∫ I_thr,s ds ∼ σ^(β−1),
∫ ξ Πb/(2ν²c²B) ds ∼σ^(β−1).
```
The same holds for positive oscillator centered pressure input. But actual square cost is
```
∫ ξ X² ds ∼ σ^-1∫_0^(σ^β)(σ+t)^2 dt ∼ σ^(3β−1) →0.
```
In particular at t_end=sqrt(σ) the feed is of order σ^-1/2, square of order σ^1/2. These are integrals on each actual selected path, not measured from Euler continuation. X itself grows substantially and genuinely, yet its accumulated normalization reaction is weak over this finite window. For the actual return C_s X=ξ_s X−ξ L_* X we have
```
ξ_s X ∼ 1/[σ(σ+t)],
|ξ L_* X| ≤ C(σ+t)^2/σ².
```
The first dominates the latter uniformly on [0,t_end], since their ratio is at least c σ/(σ+t)^3→∞ for β>1/3. It also exceeds ξX² by the same asymptotic factor, so the exact adverse return sector persists across the whole delayed active interval. The true accumulated return has lower bound c log(1+t_end/σ)−Cσ^(3β−1), diverging across family. This is not a double-use of return and source; all diagnostics are compared within existing single exact bridge. Other signed terms may cancel; no net singularity conclusion.

## Later fixed short time T0 on same actual solution

Continue same selected solution (same ν,data) past σ^β up to fixed T0. The proved uniform local inequalities remain valid. Now
```
∫_0^T0 ξ X² ds ∼ T0³/σ,
∫_0^T0 I_thr,s ds ∼ T0/σ,
∫_0^T0 ξ Πb/(2ν²c²B) ds ∼ T0/σ
```
for σ sufficiently small relative to T0. The quadratic response genuinely catches up in absolute amount across the data family; it is not permanently negligible. Its ratio to each positive feed is bounded above by C T0² (and of order T0² for this fixed compact local regime). Choosing T0 sufficiently small retains arbitrarily weak relative response, but no sign or eventual outcome asserted beyond this true local window. The return sign on the later fixed window is not determined by the previous estimate and is not assumed. Thus we cannot force a local or later universal winning brake.

The optional exact fixed-U0, fixed-ν0 transform in cfaf... retains dimensionless integrals and time windows (with covariantly scaled fixed diagnostic ε per transformed field). Across that varying-data family the unbounded positive alpha and pressure inputs from the delayed window rule out an upper bound solely from initial energy/viscosity for these individual sources with such invariant diagnostic, while response tends zero. This does **not** refute a data-dependent full signed bound or prove that total net residual diverges, because additional signed channels, data-dependent constants, and genuine later compensation remain possible.

The first open requirement is still one fixed datum sustaining arbitrarily many distinct regenerations with inadequate *total signed* compensation. These are one longer actual contiguous feeding history per datum, not a construction of infinitely repeated episodes. No extra entropy/Hessian/discrete reserve expenditure. GLOBAL REGULARITY — OPEN.
