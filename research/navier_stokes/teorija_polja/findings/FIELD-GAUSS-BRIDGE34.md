# FIELD-GAUSS-BRIDGE34 — axisymmetric residual geometry and orthogonal channels
13.12.2026. Extends BRIDGE33, SIGNED30 and R3-33. Verified BRIDGE33 on main; concurrent main 1707465120e466092e9d6f21f1c0ebfb400c8f0c includes GAMMA-R3-34 (geometric Hessian and dual residual); not the same method. This computation uses the older H=4 majorant. Physical R³ norms, ν=.08, initial Gaussian width 1. Sufficient results conditional on correctness of parent proofs, not independent expert review or a claim of novelty. General R³ regularity OPEN.

## Exact decomposition
Let Jx=(-y,x,0), x_h=(x,y,0), w=1+2νt, f=A w^(-5/2)exp(-|x|²/(2w)), v=f Jx. Take the exact first Duhamel correction d=∫₀ᵗ exp(ν(t−s)Δ)N(v(s),v(s))ds and p=v+d as in BRIDGE33. Here N(a,b)=−P_Leray[(a·∇)b]. Rotation equivariance and the axisymmetric radial/axial input to Leray imply d is axisymmetric with no azimuthal component (poloidal). In particular (Jx·∇)d=Jd. The full residual R=p_t−νΔp−N(p,p) splits into C=P_Leray[(v·∇)d+(d·∇)v] and D=P_Leray[(d·∇)d]. The first is a pure azimuthal field, already solenoidal, and the second is poloidal. Indeed
C=M(x)d, M=f[2J−Jx xᵀ/w].
This removes the need to bound the derivative of d in the first advective term separately. P_Leray of the self-interaction has no swirl: divergence and the scalar pressure potential are axisymmetric. Their Fourier transforms are respectively azimuthal (parallel to Jξ) and poloidal (in span of ξ_h and e_z), hence orthogonal for each ξ, including any radial scalar weight. Degenerate axis ξ_h=0 is a null set. Thus ||∇^j R||₂²=||∇^j C||₂²+||∇^j D||₂² for j=0,1. No assertion that the full u or its perturbation retains this symmetry. Only reference and reference residual are used.

## Matrix bounds
In the cylindrical orthonormal basis M/f maps the azimuthal input to −2e_r, and the radial/axial components to [(2−h)d_r−r z d_z/w]e_theta where h=r²/w. Its operator norm squared after removing A² w^(-5) is exp(−s)max(4,4+(s−4)h), s=|x|²/w, 0≤h≤s. For s≤4 this is ≤4; for s≥4 the second expression ≤exp(−s)(s−2)²≤4. Therefore ||M||∞,op≤2A w^(-5/2).
Differentiating M gives, for fixed unit vector b, ||∇M b||_F≤A w^-3 exp(−s/2)[(2+√2+√3)√s+s^(3/2)]. Use triangle inequality, ||J||op=1, ||J||F=√2, |Jx|≤|x|; the bound on the derivative of Jx xᵀ uses √3 as a conservative factor. The scalar maxima √s exp(−s/2)=exp(−1/2), s^(3/2)exp(−s/2)=3√3 exp(−3/2); rational verification with .607>exp(−1/2) gives ||∇M b||_F≤4.3 A w^-3. Consequently with D_j≥||∇^j d||₂ and M_j≥||∇^j d||∞,F from BRIDGE33:
c0=2A w^-5/2 D0, c1=2A w^-5/2 D1+4.3A w^-3 D0,
p0=M0 D1, p1=M1 D1+M0 D2.
Valid residual majorants r0=sqrt(c0²+p0²), r1=sqrt(c1²+p1²). Cross and self terms are bounded separately and joined by exact orthogonality rather than triangle. No cancellation between their norms is assumed. Within C the two advective terms are combined exactly before bounding. Not claiming optimality. Reference s,H and endpoint spectral envelope unchanged from BRIDGE33. All parent hypotheses remain.

## Executed rational propagation
Reused exact Fraction propagation of BRIDGE33, including outward roots and carried error, whole-panel absorption, dissipative tangent comparison and BRIDGE31 endpoint transfer to SIGNED30 gate. The only modified function is the residual majorant. On each panel use w at left endpoint and J_t at right endpoint as before. Ten configurations selected after floating scan, 2176 accepted full panels, 7 endpoint entries. Lower gate 294.8679915540. At A=.91, T=.41, 256 panels, a≤.04884203798736, b≤.21810889659006, ab≤.010652883012632884, peak panel product≤.010665897779702095; upper reference envelope 270.32557286105373, error envelope .531123618032888, total upper 294.82136182661685, strict margin .046629727419347684. This suffices for global continuation via parent proofs. The same coefficient majorants and comparison sequence for upper amplitude .91 can cover smaller amplitudes (no need to assert monotonicity of dissipative recursion). Nonzero eps as in BRIDGE33 means any rapidly decaying smooth solenoidal perturbation with L²≤2.362 eps, gradient L²≤3.735 eps, included in initial error.
|A|eps|T|panels|method|upper concentration|margin|
|---:|---:|---:|---:|---|---:|---:|
|.9|0|.42|128|new|287.890763232|6.977228322|
|.909|0|.41|128|new|294.278198943|.589792611|
|.9098|0|.41|128|new|294.849892867|.018098687|
|.9098|0|.41|256|new|294.678498934|.189492620|
|.91|0|.41|256|new|294.821361827|.046629727|
|.9102|0|.41|512|new|294.878381802|−.010390248|
|.911|0|.41|256|new|295.536350011|−.668358457|
|.908|.0001|.41|128|new|293.697924829|1.170066725|
|.9|.001|.41|128|new|289.195872304|5.672119250|
|.9098|0|.41|256|BRIDGE33|309.179412099|−14.311420545|
Same-case old/new ab upper .02632106820485/.01063759156610, about 2.47x narrower; not actual PDE error. The sufficient amplitude increases .8964→.91 (+1.52%), not a sharp threshold. Failures are UNKNOWN, not blowup. No new DNS or native CORE, no independent re-verification of parent PDE proofs. All cases share one reference geometry. R3-34 separate method improves heat-reference Hessian and dual residual bounds; promising next combine its H≤1.8 and dual residual with this orthogonal decomposition. Universal entry remains unproved.

## Reproduction
Local DRNAS_GAUSS_BRIDGE34.zip (7 entries, CRC PASS) SHA256 496d2c1a1b2d06de63a565d4a834178adee6fc880c04ab31a263c2c7d44c8b52. Source DRNAS_GAUSS_BRIDGE34.py SHA256 48909298b9afd030286154318f2d23c297006467c29ac5f46d5d88c2fd0d4d4f; result JSON f46ca3692102214ec07ed1cacce786f3d8f9c46097d7e38c8a5e262c49f9ea3f. Both parent scripts included, verified original hashes. Extract and run python DRNAS_GAUSS_BRIDGE34.py, standard library. --pilot exploratory floats only. The executed new residual calculation is:
```python
c0=2*A*W(w,F(5,2))*d0
c1=2*A*W(w,F(5,2))*d1+F('4.3')*A*W(w,3)*d0
p0=m0*d1
p1=m1*d1+m0*d2
r0=root_bounds(c0*c0+p0*p0,2)[1]
r1=root_bounds(c1*c1+p1*p1,2)[1]
```
Only this textual result and reproducibility information committed, ZIP and raw code/results local. No PDF changes. General R³ OPEN.
