# CORE: actual first product UZ local record maximum can be exceeded later on the same unforced NS history

**DOKAZANO, genuine smooth finite-energy ℝ³ with fixed positive ν and one fixed initial datum:** the first strict local running-record maximum of the physical product C_phys=UZ need not be the final maximal level. One actual trajectory has χ−1 positive initially, crosses through its first strict +→− product-record maximum, has a negative phase and later positive phase, then attains a product value strictly greater than every value before the first negative phase. No reset, no independent concatenation, no external forcing. This refutes a universal "first local record makes later records unnecessary" gate; not a claim regarding a tautological global-in-time maximum, singularity or infinite records. No new J_E/A,¾D3.

Use exact physical conventions U=||u||²,Z=||ω||²,A=||∇ω||²,Y=P−νA,c=Z/U,χ=UY/(νZ²),s'=2νc, P=∫ω·Sω. Then
```
(UZ)_t=2U Y−2ν Z² =2ν Z²(χ−1),
(UZ)_tt=2U Y′−12ν ZY.
```
Second identity uses actual U′=−2νZ,Z′=2Y. No assertion derivative of record depends on pressure alone.

## 1. One actual smooth periodic Euler preparation

Use independently established true 2D3C horizontal eigenflow and passive scalar construction 69d00f46467fca4e22038107c357681f5bb6823e, 2110e20...,913c618... . Periodic steady ψ=cos x cos2y+a cos2x cos y, a>1/4 near1/4, v=(ψ_y,−ψ_x), Δψ=−5ψ. Actual full Euler u=(v,w) independent z, true passive vertical advection (w_t+v·∇w=0), actual horizontal pressure steady, no external pump. Elliptic point x_e=(0,0) local covector dynamics with λ_e=√[(4+a)(1+4a)], Q_e=(4+a)/(1+4a)>1, gradient initially e1:
```
R_e(t)=cos²λ_e t+Q_e sin²λ_e t,
P_e^unit=R_e′/2=C_e sin(2λ_e t),
C_e=λ_e(Q_e−1)/2>0.
```
Hyperbolic x_h=(π,0), weak rate λ=√[(4−a)(4a−1)]>0, growing covector eigenvector of −A_hᵀ:
```
E(t)=exp(2λt), mass unit E(t), stretching λ E(t).
```
Choose fixed a sufficiently near1/4 that λ<λ_e. Set terminal T=3π/(2λ_e) (second high elliptic mass). Set θ=2λ_e t, a_t=5π/(12λ_e) (θ=5π/6), b_t=7π/(12λ_e) (θ=7π/6), t_+=5π/(4λ_e) (θ=5π/2). All distinct, 0<a_t<b_t<t_+<T.

Choose positive raw gradient masses m_h,m_e with
```
m_e C_e >4 λ m_h E(T).
```
(For example choose m_h fixed positive then m_e accordingly; both may be scaled small if desired.) Model raw enstrophy and stretching, apart from known constant horizontal Z_h:
```
Z_model(t)=Z_h+m_h E(t)+m_e R_e(t),
P_model(t)=λ m_h E(t)+m_e C_e sinθ.
```
Exact strict signs:
- For all 0≤t≤a_t, sin θ≥0, hence P_model≥λ m_h>0.
- At b_t, sinθ=−1/2, (P_model(b_t)<−m_e C_e/4<0).
- On [a_t,b_t], cosθ≤−√3/2, (P'_model=2λ² m_hE+2λ_e m_e C_e cosθ<0) with strict uniform margin by chosen masses and λ<λ_e.
- At t_+, sinθ=1, P_model>0.
- For every t≤b_t, R_e(t)≤Q_e, E(t)≤E(b_t); at T, R_e(T)=Q_e and E(T)>E(b_t). Thus
```
Z_model(T)−sup_{0≤t≤b_t}Z_model(t)
 ≥m_h(E(T)−E(b_t))>0.
```
This terminal gap is strict even though first local record decline occurs. All finite margins fixed before approximating actual packet fields.

Prepare one actual smooth compact vertical scalar w on torus as sum of two disjoint carrier packets with those initial gradient masses, one centered at x_h with dominant growing covector orientation, one at x_e with dominant e1. Choose large carrier frequency in each bump to approximate integrated gradient covariance by oriented rank-one tensor (normalized mass independent radius in 2D), then shrink radii so true characteristic flow remains near stationary cells uniformly on chosen finite T. Same w advected by actual horizontal v throughout; supports remain disjoint by flow injectivity, no independent later injection. Subtract vertical mean for periodic inverse curl (no gradient change). True covector (g(t,Φ_t(x))=DΦ_t(x)^{-T}g(0,x)). Uniform small support and fixed finite Lipschitz flow ensure DΦ inverse-transpose approaches linear target near each stationary point (variation-of-constants), hence actual masses and P approximate model uniformly on [0,T] arbitrarily closely. **P′ also approximates model**: exact full 2D3C stretching (P=-∫g·A_horiz^T g), material g′=−A_horiz^Tg and material A′=v·∇A. Near stationary points A→A_cell and v·∇A→0 uniformly, so derivative integrand converges to linear derivative with same integrated covariance estimates. No assumption full ∇u bounded as packet radius changes: exact 2D3C j cancellation as in 913c618... . For each fixed selected preparation derivatives finite.

Choose finite packet accuracies below all strict margins. Actual periodic Euler U_E constant, Z_E,P_E,P′_E inherit above signs/gap. Thus actual Euler product C_E=U_E Z_E has C′>0 on [0,a_t], C″<0 on [a_t,b_t], C′(b_t)<0, C′(t_+)>0 and C_E(T)>sup_{[0,b_t]}C_E. In particular unique first strict record maximum on (a_t,b_t) in actual Euler preparation. This is not yet a viscosity-positive history; next transfer all signs.

## 2. Actual fixed positive-viscosity periodic and full-space NS continuation

For the selected single smooth periodic initial field, choose sufficiently small **fixed positive ν**. Actual periodic full 2D3C NS exists smoothly on chosen finite T and converges to prepared Euler as ν→0+ (horizontal eigenfunction heat-decays, vertical solves actual linear advection-diffusion, smooth stability on fixed interval; no imposing Euler path as NS). All U,Z,A,P,P′,A′ converge in required norms and actual full pressure Poisson; for P′ use exact derivative (∫2ω_t·q+ω·S_tω), S_t includes genuine pressure Hess and viscosity. Selection of ν after fixed initial geometric preparation is allowed for this existential counterexample; each actual trajectory uses fixed ν, no tuning later. For sufficiently small ν true product derivative/second derivative converge to Euler values, by exact formulas above, and all strict margins survive. Consequently actual periodic NS has:
```
C′(t)>0 for 0≤t≤a_t,
C″(t)<0 for a_t≤t≤b_t,
C′(b_t)<0,
C′(t_+)>0,
C(T)>sup_{0≤t≤b_t} C(t).
```
There is exactly one zero C′ in (a_t,b_t) (strictly decreasing derivative), call t*. This is genuine **first** local maximum, a strict running-record maximum reached from monotonically increasing product before it, and (chi-1=C′/(2ν Z²)) crosses +→− there. Observed later positive phase at t_+ and terminal level above all earlier prefix maxima. No assumed global record monotonicity.

To obtain actual finite-energy ℝ³, use previously independently audited long finite-time Euler modulation stability transfer in 2110e20c9dd1eff76315a59137566f8481653fe0, not presume whole-space global smoothness. For selected finite Euler preparation and T, divergence-free amplitude/time-modulated curl cutoff approximate ū_L=curl[c_L a_per(x,c_L t)], comparison pressure c_L² p_per(x,c_L t), slow taper. Residual O(L^-1/2+ν) Hölder with Leray low log bound, true full NS difference bootstrap via pressure gradient Lipschitz and transport-diffusion Hölder; finite actual lifespan while close on T. L² error o(√V_L) and high Sobolev interpolation yield true normalized physical U,Z,A,P and derivative moments convergence. For P′,A′ explicitly use full actual PDE and pressure Hess Poisson L² convergence (ρ not needed); all polynomial contractions compare normalized using bounded high derivatives on selected finite reference plus √V_L norms. C_L/V_L², C′_L/V_L²,C″_L/V_L² converge uniformly to Euler C_E,C′_E,C″_E as actual ν sufficiently small jointly with finite L large. Pressure nonlocal retained, true later full-space field not forced to remain special geometry. Choose one finite large L and one fixed positive ν preserving all above strict signs and terminal gap, no reset.

Then on **one genuine smooth compact finite-energy ℝ³ initial datum and its actual unforced NS history**:
```
C′_L>0 throughout [0,a_t],
C′_L strictly decreases through zero at unique t*∈(a_t,b_t),
C′_L(b_t)<0, C′_L(t_+)>0,
C_L(T)>max_{0≤t≤b_t} C_L(t)≥C_L(t*).
```
Thus the first strict local product record peak is exceeded later. Actual record maximum (M_C=max_{τ≤t}C(τ)) must be updated after return; cannot discard later history based solely on first departure. This is not merely first Z record or first S storage peak, explicitly true product UZ. Optional exact NS amplitude/time then spatial scaling as previous sets common prescribed U0,ν across different constructed data if desired, preserving product ratios and sign sequence; one chosen scaled trajectory still fixed parameters. No diagnostic ε enters this product test.

## 3. Scope and sufficient-sector distinction

This disproves universal implication "once the first local product record turns, it can never be exceeded / later records unnecessary." It does not disprove a true sufficient invariant basin criterion at that first peak if its extra hypotheses hold (e.g. previously proved small critical-product gate); no such basin assumed here. A first **global** time maximum known across entire future is tautologically not exceeded but cannot be identified just from a local departure. A negative χ−1 episode can be physically real, even strict first local max, and later nonlinear/passive gradient transfer can restore positive product growth beyond it.

All initial data and ν fixed through each actual chosen finite history, no infinite fixed-data record assertion, no global regularity claim. J_E/A,¾D3 untouched. GLOBAL REGULARITY — OPEN.
