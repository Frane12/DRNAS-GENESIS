# CORE: actual pressure + alpha feeding with vanishing relative cumulative quadratic response

**DOKAZANO, family of genuine finite smooth R³ NS histories:** both actual unweighted and centered pressure feed, original signed alpha feed, and adverse threshold/normalization return can be strictly positive on one actual active growing-record window while the accumulated new −ξ X² response tends to zero relative to each, with a nonzero lower bound on each integrated positive source. The witnesses have differing initial fields and (before optional scaling) differing positive viscosities. This refutes a universal local or finite-window domination or positive proportional cost from this square alone; it does not refute an arbitrary initial-data-dependent uniform cumulative estimate, and does not construct infinite separate reactivations of one fixed fluid. No new J_E/A, ¾D3.

Notation from b029bac77ae53d74a34c2a73fb878719c9ba6b2d: U=||u||²,Z=||ω||²,A=||∇ω||²,c=Z/U,P=∫ω·q,Y=P−νA,k=Y/Z, χ=k/(νc), ρ=|ω|²/Z, b=log(1+ρ/ε), B=∫ρb, W=b−B, threshold b_th=1, ξ=(1−1/χ)_+ on χ>0, X=K/(νcB), ds=2νc dt. Denote actual normalized pressure contractions
```
Π_0=−Z^-1∫ω·Hess p ω,
Π_b=−Z^-1∫b ω·Hess p ω,
Π_W=Π_b−BΠ_0.
```
Thus the bridge pressure term is ξΠ_b/(2ν²c²B) in s-clock; oscillator centered pressure is Π_W/(2ν²c²). All are real pressure, not prescribed stress.

## 1. Strict actual positive pressure seed on the torus

Normalized periodic measure, ε=1/16. On 2D3C fields u=(sin y, δ sin x,w(x,y)), actual pressure is p=δ cos x cos y (−Δp=2δ cos x cos y). Horizontal vorticity is (w_y,−w_x), vertical component δ cos x−cos y. At δ=0,w0=sin x, Z=1, ρ=cos²x+cos²y. Let F_b(w)=−∫ b ω_h·Hess(cos x cos y)ω_h evaluated with δ=0 actual density and normalization; likewise F_1,F_W. All three are zero at w0 by parity. We show a single smooth perturbation with all positive first variations.

At w0, write X0=cos²x, r=X0+cos²y+ε, b=log(1+(X0+cos²y)/ε). The first variation F'_b(w0)w1=∫ G_b·∇w1, where
```
G_b,x=2 cos y [b X0+X0²/r],
G_b,y=2 b sin x sin y cos x.
G_1,x=2 cos y X0, G_1,y=2 sin x sin y cos x.
G_W=G_b−B G_1.
```
The variation of normalizing Z multiplies an integral odd in cos x and cos y and vanishes at w0; derivative of B times F_1(w0)=0 also vanishes. These formulas follow by differentiating
F_b=∫ b[cos x cos y(w_x²+w_y²)+2 sin x sin y w_x w_y].
At x=π/4,y=0, X0=1/2, r=25/16, b=log25, and
```
div G_1=−1
div G_b=−b−48/25+128/625<0
div G_W=−(b−B)−48/25+128/625<0.
```
The last strict sign uses B≤log33 (∫ρ=1), and log(33/25)≤8/25. All three divergences are odd under x→−x and even under y→−y. Choose a smooth nonzero nonnegative bump supported in a sufficiently small neighborhood of (π/4,0), even in y, and subtract its x-reflection to form w1 odd in x, even in y. Then −∫w1 div G_i>0 for all three. For w=w0+ηw1 with fixed sufficiently small η>0, F_i(w)>0. Choose fixed sufficiently small δ>0 next; actual Π_i(δ,w)=δ F_i(w)/Z_δ plus higher-order continuous changes, so Π_0,Π_b,Π_W all strictly positive at the base. This uses actual pressure for the chosen velocity; no sign extrapolation from sign of an arbitrary tensor.

At σ=0 base w is even in y. Stretching P=−∫ (cos y+δ cos x)w_x w_y=0; cubic stretching density j=ω·q/Z is odd in y, and b even. Hence C_p=∫b(j−(P/Z)ρ)=0. Consider a family of actual initial snapshots
```
u_σ=(sin y,δ sin x,w(x−σ sin y,y)).
```
Do not prescribe its future NS trajectory. At δ=η=0 this family is the prior exact Euler shear seed; P(σ)=σ/4, ∂σ C_p(0)>0 by exact size-bias proof in 145e6932874fe0de3303758279b6377d44f8d1e5. The latter is exactly the Euler K'_E(0) since P(0)=0 and ν=0. Actual Euler instantaneous P'_E/Z=1/4>0 and K'_E>0 likewise. All these strict signs depend continuously on δ,η and survive sufficiently small positive choices compatible with previous pressure signs. More explicitly choose η within the open strict derivative sign neighborhood first, then δ sufficiently small preserving all strict conditions. For these fixed δ,η, both ∂σP(0)>0 and ∂σ C_p(0)>0, and actual Euler initial P′_E/Z>0, K′_E>0.

## 2. Fix one finite localization before taking near-threshold limit

For smooth periodic mean-zero u_σ use inverse-curl periodic vector potential a_σ (Fourier i k×u_hat/|k|²). Let cutoff c_L symmetric under R=diag(1,−1,−1), equal 1 on cube Q_L side L, transition width sqrt(L), with uniform derivative bounds. Define actual compact solenoidal R³ u_{L,σ}=curl(c_L a_σ). V_L=L³, ε_L=(1/16)/V_L fixed once L selected.

Crucial exact base symmetry: u_0(x)=−R u_0(Rx) since w even in y and independent of z, R proper rotation. The inverse curl commutes with proper rotation, so a_0, and hence localized u_{L,0}, have the same anti-equivariance. This is a symmetry of the instantaneous base field, not a symmetry asserted for future positive NS evolution. Quadratic densities and actual ρ,b invariant under R, cubic stretching j odd under R. Thus for every finite L,
```
P_{L,0}=0, C_{p,L,0}=0, K_{E,L,0}=0, B'_{E,L,0}=0
```
exactly. Last identity follows from actual Euler material ρ_t=2j at P=0, and transport integrates out. No arbitrary small cutoff error remains in these vanishing base values.

As in previous compact localization proof, normalized U,Z,A,P and all local derivatives with respect to snapshot σ converge per volume to periodic data, owing to uniform derivative bounds and transition o(V_L). ε_L gives V_Lρ_L→ρ_per, b_L→b_per, B_L→B_per, centered polynomials and actual pressure contractions likewise converge. For nonzero pressure take comparison p̃=c_L p_per. Its Poisson source difference with actual −Δp_L is supported in transition, uniformly bounded, L²=O(L^{5/4})=o(V_L^1/2). Hence ||Hess(p_L−p̃)||₂=o(V_L^1/2) by Fourier L² Hessian inverse-Laplacian contraction. Normalized pressure contraction errors (weights 1,b,W) are o(1) since ||weight ω⊗ω||₂=O(V_L^1/2) and Z_L~V_L. Thus actual pressure signs positive and actual full P'_E/Z, K'_E converge to periodic values via their signed PDE formulas, including pressure Hessian. ∂σP/V_L and ∂σ C_p also converge by differentiating the smooth initial snapshot family; these involve only local derivatives and actual normalizations. Choose **one finite sufficiently large L now**, before σ→0, such that all strict positive base conditions hold. From here on no L limit and no cutoff errors are used in near-threshold scaling.

## 3. Tune exact active threshold, genuine short evolution (no artificial time path)

For fixed L and chosen δ,η, abbreviate u_σ=u_{L,σ}. It is a family of smooth compact fixed-support initial fields uniformly bounded in every fixed H^m, with
```
P(σ)=p1 σ+O(σ²), p1>0,
C_p(σ)=p2 σ+O(σ²), p2>0,
U,Z,A finite, U,Z>0, B>0 near base.
```
Fix χ0>1, for each sufficiently small positive σ choose the actual viscosity
```
ν(σ)= P(σ)/(A(σ)+χ0 Z(σ)²/U(σ)).
```
This is strictly positive, ν∼σ, and χ(0)=χ0 exactly; Y=ν χ0 Z²/U>0. All initial physical signs are genuine. On actual unforced NS solution issued from this data and this fixed ν, standard smooth H^m local energy estimates for m sufficiently large are uniform for ν in a bounded interval including zero: the viscous term has nonnegative sign and Euler transport commutator yields common local H^m bound. Actual spatial pressure Hessian and enough time derivatives of smooth integrated functionals are uniformly bounded on a common short regular interval, by L² Sobolev multiplier estimates, product rules and fixed positive Z and B there. For each fixed L the smooth density regularizer is fixed positive. Thus the strict base limits for Euler initial Y'/Z and K' and pressure all hold uniformly on sufficiently short actual NS intervals for small σ,ν. In particular with any sufficiently small fixed λ>0, for 0≤t≤λσ,
```
Y'/Z≥c0>0, K'≥c0>0, Π_0,Π_b,Π_W≥c0>0,
U,Z,c,B bounded above and bounded away 0 by constants of this fixed localized family,
Y∼σ, k=O(σ), ν∼σ,
χ bounded above and strictly ≥χ0>1.
```
Justification χ' = χ(U'/U+Y'/Y−2Z'/Z)≥c/σ since U'/U=−2νc=O(σ), Z'/Z=2k=O(σ), Y'/Y≥c/σ; χ remains bounded because Y=t initial +O(t) and t≤λσ. Thus the entire active window is a true positive enstrophy growth record with no deactivation forced. No reliance on viscosity-zero dynamics to assert actual positive-viscosity trajectory beyond these proven local estimates.

Exact K=C_p+ν(mB+D_b+I/2) at initial snapshot with nonnegative remaining terms. By ∂σ C_p>0, K(0)≥cσ and is O(σ+ν). Uniform K' bound/strict positivity implies K(t)∼σ throughout this window. Accordingly X=K/(νcB) is bounded above and below by strictly positive constants independent of σ. Similarly B' is O(σ+ν+t)=O(σ) using base exact zero and smooth dependence of actual initial derivative plus uniform higher derivatives over chosen window. Hence L_*=(B'−2K)/(2νcB)=O(1). Since χ_s≥c/σ² and for fixed threshold b_th=1, ξ_s=χ_s/χ², actual return C_s X=(ξ_s−ξL_*)X≥c/σ² while ξX²=O(1). Thus the genuine active return selector in b029 necessarily fails on this whole actual interval for sufficiently small σ, irrespective of mean selector status (we do not claim mean adverse).

## 4. Nonvanishing cumulative input with vanishing response

In energy clock ds=2νc dt, ξ≥1−1/χ0>0, and s-window length ∼σ². Exact I_{thr,s}=ξ(Y'/Z−4k²)/(2ν²c²)≥C/σ². The exact b-weighted pressure feed in bridge is ξ Π_b/(2ν²c²B)≥C/σ². The centered pressure oscillator input Π_W/(2ν²c²) and unweighted p_hat=Π_0/(2ν²c²) also strictly positive of order at least σ^-2. On this same actual smooth history:
```
∫window I_{thr,s} ds ≥ c>0
∫window ξ Π_b/(2ν²c²B) ds ≥ c>0
∫window C_s X ds ≥ c>0
∫window ξ X² ds ≤ C σ² →0.
```
No double counting: alpha and pressure are distinct diagnostics/source terms and not claimed as two spendable copies of same physical input, and return already belongs to exact original joint law. A single square is compared, not subtracted more than once. Both positives persist jointly; they do not have to immediately manifest in quadratic response. A finite time delay/lag is realized through actual bounded X and rapidly changing threshold while pressure and alpha clock feed are large. Other signed terms may compensate; this does not assert growth of any entire net residual beyond exact comparison.

Optional fixed energy and viscosity across different initial data: first amplitude/time transform \u_tilde(x,t)=a u(x,at), ν_tilde=aν with a=ν*/ν>0; then fixed-ν NS scaling \u_hat(x,t)=λ u_tilde(λx,λ²t), λ=U_tilde(0)/U*>0. Thus U_hat(0)=U*, ν_hat=ν*. With covariantly scaled density regularizer ε_hat=λ³ ε_L (constant for each field), B,χ,ξ,X, s and all dimensionless integrated ratios above are invariant. Note this variant scales the diagnostic ε between fields; primary fixed-L proof does not. This does not identify different data as one trajectory. No positive lower price proportional to this square alone follows from fixed U0,ν, since even such scaled families have response/input ratio→0. No claim a universal absolute C(U0,ν,T) fails merely from these order-one inputs.

**First remaining gap:** actual arbitrary repeated disjoint reactivation, not a repeated artificial initial setup. These examples are one contiguous active same-history window per selected datum, and can be subdivided into successive positive input intervals but not labeled separated reactivations. They show instantaneous or finite-window strict quadratic dominance/positive proportional cost cannot be imposed on arbitrary fluid. They do not prove existence of infinitely many separated reactivations nor disprove a finite data-dependent cumulative bound; known oscillator E damping controls different B²-weighted storage and could still participate in true future compensation. No assumed monotonically delayed reversal. GLOBAL REGULARITY — OPEN.
