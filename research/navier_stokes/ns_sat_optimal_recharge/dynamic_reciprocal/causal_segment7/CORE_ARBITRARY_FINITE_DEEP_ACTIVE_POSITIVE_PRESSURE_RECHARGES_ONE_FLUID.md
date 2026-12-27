# CORE: arbitrary finite continuously active positive-pressure renewals of both pressure and augmented stores, one actual fluid per N

**DOKAZANO, existential finite genuine smooth ℝ³ NS history:** for every prescribed finite N, a single fixed smooth compact solenoidal initial field and fixed positive viscosity can exhibit N successive strict declines/recharges of BOTH actual matched positive-pressure storage P^st=ξ z_+ and shifted augmented storage Splus=ξF, on the same continuing history with χ>1 (indeed χ as large as prescribed) and z>0 throughout. No threshold deactivation, no reset, no independent restart/prescribed force, no imposed monotonicity of general fluids. Initial energy, positive viscosity and upper horizon can be fixed across varying-data families by exact covariant scaling, and each observed refill can exceed one. This is stronger than off/on activation cycles 2110e20c... and one deep cycle 3ed6df1d... . It does NOT prove infinite repeated renewals for one fixed datum or refute a data-dependent signed cumulative bound. No new J_E/A, ¾D3.

Use exact prior variables χ=UY/(νZ²), activation ξ=(1−1/χ)_+ at threshold1, ρ=|ω|²/Z,b=log(1+ρ/ε), B=∫ρb, p=P/Z, c=Z/U, C_p=∫b(j−pρ), j=ω·q/Z, Π_b=−∫b ω·Hess p_pressure ω/Z, K=C_p+ν(mB+D_b+I/2), X=K/(νcB), z=Π_b/(2ν²c²B). κ=1/5,
```
Pst=ξ z_+,
Splus=ξ[κ/2 (X+1/κ)^2+κ z_+].
```
Only actual positive-pressure active branch used in constructed history.

## 1. One steady horizontal Euler field contains fast elliptic and weak hyperbolic cells

On normalized (2π)^3 periodic domain choose steady horizontal streamfunction
```
ψ=cos x cos(2y)+a cos(2x) cos y,  a>1/4 sufficiently close to 1/4,
v=(∂y ψ,−∂x ψ),  Δψ=−5 ψ.
```
This gives genuine steady unforced 2D Euler because scalar vorticity proportional ψ, so v·∇ω_z=0, and mean-zero steady acceleration is a pressure gradient (horizontal periodic integral of v·∇v zero). Embed in full Euler u=(v,w), independent of z-coordinate, with actual vertical passive advection ∂t w+v·∇w=0. Horizontal dynamics/pressure are genuinely unaffected by w in this special geometry, no external pump.

At elliptic critical cell x_e=(0,0), velocity derivative
```
A_e=[[0,−a_e],[b_e,0]],   a_e=4+a, b_e=1+4a,
λ_e=√(a_e b_e)>0, Q_e=a_e/b_e>1.
```
At hyperbolic x_h=(π,0),
```
A_h=[[0,a_h],[b_h,0]], a_h=4−a>0,b_h=4a−1>0,
λ_h=√(a_h b_h)→0 as a↓1/4.
```
At either stationary critical point actual pressure Hessian equals −A² on horizontal directions, by differentiating steady Euler acceleration v·∇v=−∇p at v=0. Thus H_{p,e}=+λ_e² I_2, H_{p,h}=−λ_h² I_2, with no vertical columns. These are exact local pressure data of the one same physical steady horizontal flow.

For linearized actual covector equation g_t=−A^Tg, choose initially g_e=e1. Then
```
g_e(t)=(cos(λ_e t), (a_e/λ_e) sin(λ_e t)),
R_e(t)=|g_e|²=cos²(λ_e t)+Q_e sin²(λ_e t),
P_e^unit(t)=1/2 R_e′=(a_e−b_e)g_{e,x}g_{e,y}.
```
At hyperbolic cell choose unit real eigenvector of −A_hᵀ with eigenvalue +λ_h, so g_h(t)=e^{λ_ht} g_h(0), R_h(t)=E(t)=e^{2λ_ht}, P_h^unit=λ_h E. All of these matrices/path derivatives follow from actual steady Euler near its fixed critical point; below use real passive packets, not replace fluid by linear ODE.

Fix finite N. Let t_j=jπ/λ_e, t'_j=(j+1/2)π/λ_e for j=0,...,N−1, final t_N=Nπ/λ_e. R_e(t_j)=1, R_e(t'_j)=Q_e, P_e^unit=0 at all these extrema. Choose a sufficiently close to1/4 that (Q_e e^{-λ_hπ/λ_e}>1). May further choose λ_h t_N small for robust gaps. No limit of geometry assumed during any chosen history.

## 2. Two real passive packets, independently concentrated actual log-density weights

Let C_e=max absolute P_e^unit over chosen finite interval. Choose initial gradient masses m_h=η>0,m_e=βη with fixed 0<β small enough that β C_e≤λ_h/4. Both η small later. Then exact linearized model total raw stretching ≥3λ_hη/4 on [0,t_N]. Choose directional packets as in 2110e20c...: smooth compact scalar bump near each cell with oscillatory carrier along its selected g_j(0), radii r_j, integer n_j sufficiently large relative to bump profile, amplitude normalized so initial gradient L² mass m_j. In 2D the gradient mass is independent of radius. For chosen n_j large, integrated gradient covariance at t=0 arbitrarily close to m_j g_j(0)g_j(0)^T. Actual packet evolves by full passive Euler advection with v; supports remain disjoint and within shrinking neighborhoods of their critical points over this fixed finite interval, by Lipschitz flow and continuous dependence. For fixed chosen n_j and r_j→0, true DΦ^−T on each support converges uniformly to e^{-A_j^Tt}; then true gradient masses M_j and stretching P_j converge arbitrarily close to m_j R_j and m_j P_j^unit at all times, by choosing n_j large first and r_j small. Local pressure contraction Q_j=−∫ω_h·H_pω_h over packet likewise approaches +λ_h² M_h or −λ_e² M_e due actual pressure Hess continuity. Both packets in the same passive scalar and same full velocity; supports disjoint under actual advection, no independent later injection. Subtract vertical global mean to ensure zero-mean periodic vector potential later; derivative diagnostics unchanged, passive mean constant.

Let periodic density ε=1/16 fixed. Define log radii L_j=2log(1/r_j) and choose independently via positive large Q parameter:
```
m_h L_h=Q,   m_e L_e=r0 Q,
r0=λ_h²/(4 λ_e² Q_e)>0.
```
Both radii tend extremely small as Q→∞ at fixed η,β, geometry. On each support actual scaled density r_j²ρ bounded uniformly (constants depend on chosen fixed packet carrier and masses), and contribution ∫ρ|b−L_j| is O(1), by same x|log(r_j²+x/ε)| bound in 2110e20c... . Outside both supports horizontal vorticity smooth bounded. Cubic j and pressure contraction from pure horizontal ω_z vanish off supports because w gradients vanish and H_p vertical columns zero. Therefore exact leading common logarithmic expansions, uniformly on chosen finite [0,t_N]:
```
B=Z^-1 Σ_j M_j L_j + O(1),
∫b j=Z^-1 Σ_j P_j L_j+O(1),
Π_b=Z^-1 Σ_j Q_j L_j+O(1).
```
Remainders controlled by bounded strain/Hessian times gradient density, horizontal contributions on shrinking supports O(r_j² L_j), no pointwise vorticity lower bound. All actual log weights share common Z and same actual density regularizer. This is the mechanism enabling independently large entropy weights despite tiny raw masses; not arbitrary scalar history.

Consequently as Q large, prepared directional accuracy n large, ratios converge to the weighted local model:
```
(∫bj)/B ≈ [λ_h E+r0 P_e^unit]/[E+r0 R_e],
Π_b/B ≈ [λ_h² E−λ_e² r0 R_e]/[E+r0 R_e].
```
Errors can be made arbitrarily small: first choose required finite accuracy, choose η small, n_j large and then Q sufficiently large; limiting orientation matrices exact as n_j increases, radius errors vanish as Q increases. Small true masses also ensure c=Z/U≈c_h=5 (horizontal eigenfunction Z_h=5U_h>0; vertical energy tends zero with radii and raw enstrophy Oη sup R_j), and p=P/Z=Oη. Since C_p/B=(∫bj)/B−p, its normalized ratio can approach weighted mean without p offset. For each fixed finite field, η>0 and P>0 remains strict throughout by prior mass ratio and sufficiently accurate actual local approximation. No assumption that large log weight implies large kinetic energy. Pressures remain strictly positive in weighted ratio: model numerator λ_h² E−λ_e² r0 R_e≥(3/4)λ_h² E since E≥1, R_e≤Q_e. Uniform strict positive margin on this finite interval survives all finite choices. Note unweighted pressure need not be positive; only actual matched pressure Π_b/B requested, and it is strictly positive.

## 3. Exact limiting normalized storage values have N alternating gaps

For chosen finite smooth periodic Euler preparation, actual positive-viscosity 2D3C NS with same initial data converges on finite [0,t_N] to Euler as ν→0+ (horizontal eigenfunction heat-decays, vertical solves actual advection-diffusion, smooth; alternatively full local stability with reference smooth Euler on finite interval). Pressure and raw/centered moments converge. Because actual Euler P(t)>0 strictly throughout and bounded denominator, choose ν small enough that χ>arbitrary fixed threshold (e.g.2 or any prescribed deep value), and ξ→1 uniformly as ν→0. Hence actual scaled stores converge uniformly:
```
ν² Pst → Π_{b,E}/(2 c_E² B_E),
ν² Splus → κ/(2 c_E²)[(C_{p,E}/B_E)^2+ Π_{b,E}/B_E].
```
All ν terms in K vanish in this scaled limit at fixed prepared smooth field, not simultaneously increasing unresolved derivatives; choices ordered (or choose joint parameters sufficiently small against those finite derivative bounds).

At specified alternating extrema t_j,t'_j, local p_e=0. Let e_t=r0 R_e(t)/E(t)>0. Limiting positive-pressure value, with eta/direction/radius errors made sufficiently small as above, can be made arbitrarily close to
```
G(e_t)=(λ_h²−λ_e² e_t)/(2 c_h²(1+e_t)).
```
The full shifted value approximates
```
Fmodel(e_t)=κ/(2 c_h²)[λ_h²/(1+e_t)^2+(λ_h²−λ_e² e_t)/(1+e_t)].
```
Both are strictly decreasing in e_t as algebraic functions:
```
G'(e)=−(λ_h²+λ_e²)/(2c_h²(1+e)^2)<0,
Fmodel'(e)=κ/(2c_h²)[−2λ_h²/(1+e)^3−(λ_h²+λ_e²)/(1+e)^2]<0.
```
But actual elliptical weighted mass ratio at alternating extrema satisfies
```
e_{t'_j}/e_{t_j}=Q_e exp(−λ_hπ/λ_e)>1,
e_{t_{j+1}}/e_{t'_j}=Q_e^−1 exp(−λ_hπ/λ_e)<1.
```
Thus strict alternating storage gaps for both model functions for each j=0,...,N−1. For fixed chosen N/geometry there are finitely many strictly positive gaps, hence a positive minimum. Choose finite raw masses η sufficiently small that normalization p,c errors below a fixed fraction of this minimum (while P margin scales η>0), then sufficiently precise initial directional covariance n_j, then Q huge so actual Euler centered ratios and pressure errors below same fraction, then ν sufficiently small for true NS convergence. No exact common Σ cancellation claimed from asymptotic model: all strict signs survive selected finite parameters by bounds/continuity. Throughout actual periodic NS χ deeply active and z>0. At all alternating actual sample endpoints both Pst and Splus satisfy decline followed by recharge. Each increase can exceed one by further reducing ν since actual scaled gap bounded below. All data/ν fixed once chosen; no resets along true trajectory.

This demonstrates the role of true normalization: large nearly constant hyperbolic weighted stretching/pressure supports positivity while a much smaller but oscillating elliptic weighted gradient mass changes the normalized ratio enough to alternate storage. Simple unweighted P′ reversal model would miss it. No universal decline/refill order, no assumed local pressure sign reversal.

## 4. Genuine ℝ³ same-history transfer over arbitrary chosen finite T_N

Use rigorous long-interval amplitude/time-modulated divergence-free Euler approximate transfer proven in 2110e20c9dd1eff76315a59137566f8481653fe0, not assume whole-space global smoothness. The prepared finite smooth periodic Euler reference here is of same mean-zero 2D3C kind on finite [0,t_N]. Set approximate ū_L=curl[c_L a_per(x,c_L t)], comparison pressure c_L² p_per(x,c_L t) with slow taper width sqrt(L). Actual positive-viscosity NS from same compact u_L(0) remains close to approximate through T_N by small real residual O(L^-1/2+ν) in C^{m,α}, Leray low log bound, pressure gradient Lipschitz estimate, transport-diffusion Hölder bootstrap and H^m continuation. L² error o(√V_L) and interpolation H^k/√V_L→0 transfer physical normalized moments and actual pressure Hess L² difference with comparison. All derivatives finite for fixed prepared Euler field, possibly huge but constants allowed to depend on it. Choose sufficiently large finite L and sufficiently small fixed ν jointly, as previous proof. With ε_L=(1/16)/V_L fixed on chosen actual whole-space history, all B,C_p,D_b,I,Π_b,c and χ input normalizations converge to prepared periodic Euler values. The scaled stores ν²Pst,ν²Splus converge to same prepared Euler limiting values (viscous ν times actual finite normalized derivative bounds vanish by choice), and strict P>0, weighted Π_b>0 persist **uniformly** on finite interval, not merely sampled. Choose parameters ensuring deep ξ active throughout. Therefore one genuine smooth finite-energy compact datum and positive-viscosity NS trajectory has
```
Pst(t_j)>Pst(t'_j)<Pst(t_{j+1}),
Splus(t_j)>Splus(t'_j)<Splus(t_{j+1})
```
for every j=0,...,N−1, with all increments chosen ≥1 by sufficiently small ν. Actual pressure nonlocal and full three-dimensional cutoff dynamics retained. No independent concatenation, no artificial low-shell forcing, no deactivation. Actual enstrophy globally increasing because χ>1 implies Y>0 throughout. These are actual finite same-history record renewals, not only local packet maxima.

## 5. Uniform original kinetic budget scope and remaining signed gap

As in 2110e20c..., optional exact amplitude/time then NS space/time scaling sets common U0=U*,ν=ν*>0 across varying N-dependent initial fields and horizon ≤1, with covariantly scaled fixed-for-each-field density regularizer. χ,ξ,X,z,Pst,Splus and energy clock invariant. Original kinetic energy and ∫Z≤U*/(2ν*) therefore uniformly finite while positive variation of actual pressure and augmented stores ≥N (disjoint increasing sample intervals). Higher norms and diagnostic ε across family not uniform; no claim bound depending on initial full field impossible. Exact true jerk/activation/internal exchange from original same signed laws remain; these endpoint cycles alone do not compute their full signed cumulative net or lump pressure storage change into dissipation. Negative decreases can cancel positive recharges. A universal restriction forbidding arbitrary finite number of even continuously active positive-pressure record renewals from energy alone is refuted, and no unilateral pointwise monotonicity or required pressure sign reversal valid. The genuine remaining question is **one fixed initial datum** sustaining infinitely many such renewals while actual combined signed input outruns all compensation and endpoints. This proof neither constructs that infinite history nor rules it out. No new J_E/A, no additional ¾D3 expenditure, and no global regularity claim. GLOBAL REGULARITY — OPEN.
