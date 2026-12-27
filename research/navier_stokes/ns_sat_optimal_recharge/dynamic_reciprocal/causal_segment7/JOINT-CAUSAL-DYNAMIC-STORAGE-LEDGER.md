# Joint causal geometric, compression-memory and viscous ledger

25 December 2026. **Exact composite square and two closed cumulative sub-sectors, NOT universal regularity.** Continues CAUSAL-VISCOUS-RESPONSE-CRITICAL-PAIR-LEDGER.md and CAUSAL-PAIR-COMPRESSION-MEMORY-AND-MIXED-CLOSURE.md. All identities refer to one smooth, solenoidal, unforced NS solution on R³, initially finite energy, on its existing smooth lifetime. Assume sufficient smooth-strip decay/Sobolev regularity as in those notes, use their regularization at zero speed and the a.e. chain rule for actual material running maxima. No assumed global smoothness, monotonicity, universal latency or sign of pressure.

## 1. One nonnegative stock, one combined viscosity square

Retain previous notation U,V,d=U−V, rho=|x−x'|, n=(x−x')/rho, q=n·d, r=|U|, s=|V|, w=(r+s)/2, c=3/(8π), chi=chi(rho/ell(t)), 0<=chi<=1 with support rho<=2ell. Let beta=rho³(M_pair−rho^-3)>=0 with M_pair the actual running maximum of rho^-3 along this particular material pair from time zero. Define
A=n n^T+(beta/3)I, f=w d^T A d.
Then S_pair=F_geo+F_sep=c∫∫chi rho^-3 f >=0 exactly; no new energy stock. This combines the longitudinal and full relative increment storage before computing viscosity.

Let X denote common spatial translation at fixed y=x−x', d_j=(∂x_j+∂x'_j)d, w_j=∂X_j w, beta_j=∂X_j beta, alpha_j=w_j/w. At beta>0, A is positive definite. The complete viscous contribution from both stocks is
V_joint = −c nu∫∫chi rho^-3 sum_j G_j,
G_j=w_jj d^T A d+4 w_j d^T A d_j+2 w d_j^T A d_j
      +(beta_j/3)(w_j |d|²+2w d·d_j).
Here w_jj is the second derivative of the endpoint norm with respect to the *velocity arguments*, contracted with their j-gradients (the nonnegative angular quantity in the preceding note); it is NOT the full spatial second derivative of w. This formula follows by one common-translation integration by parts of the material endpoint Laplacians with the spatially variable actual memory coefficient. In particular beta_j must not be discarded. There is no direct velocity-viscosity term in D₂ beta: its material derivative is the true relative-distance record evolution, already accounted for.

Write v_j=d_j+alpha_j d, z_j=v_j+(beta_j/6)A^-1 d. Exact completion gives
G_j=2w z_j^T A z_j+w_jj d^T A d−R_j,
R_j=2w alpha_j² d^T A d+(w beta_j²/18)d^T A^-1 d+(w beta_j alpha_j/3)|d|².
The last term remains signed. This is the **joint** quadratic form including the gradient of inherited compression memory; replacing A by n n^T first loses it. Proof: expand 2w(v+beta_j A^-1d/6)^T A(v+beta_j A^-1d/6), then expand v=d_j+alpha_j d. At beta=0, beta_j=0 a.e. on that level set (locally Lipschitz nonnegative beta); use A=n n^T and z_j=v_j, recovering the exact previous square. At endpoints w=0 or r s=0 interpret on smooth regularized strips, and keep zero-endpoint exceptional terms in the unallocated remainder. Both displayed negative squares are nonnegative before their minus sign in V_joint, regardless of pressure or compression history.

Since A>= beta I/3 when beta>0, use d^TA^-1d<=3|d|²/beta and 2|beta_j alpha_j|<=beta_j²/beta+beta alpha_j²; only AFTER joint completion obtain
R_j <= (2w_j²/w)[q²+(5 beta/12)|d|²] + (w|d|²/3) beta_j²/beta.
On beta=0 the memory gradient term is defined as zero a.e., and the original speed factor is recovered. The weighted endpoint Cauchy identity from preceding note gives
2w_j²/w <= (r(∂j r)²+s(∂j s)²)/(rs).
These are one allocation of the original mixed viscous correction, not two copies of dissipation. Retain the exact R_j wherever the upper bound is not useful. Companion JS verifies 512 independent rational arithmetic instances of the joint quadratic identity and its inequality (proof is the algebra above, not the finite check).

## 2. Coupled pressure, compression and moving-window rate

Let pbar=(xi_U·∇p(x)+xi_V·∇p(x'))/2, delta_p=∇p(x)−∇p(x'), xi_U=U/r etc. Pressure is the true Poisson solution from the same u. The combined pressure correction to S_pair, from the exact previous material derivatives, is
P_joint=−c∫∫chi rho^-3 [ (d^TA d)pbar +2w (A d)·delta_p ].
Its two parts can cancel or reinforce; do not conclude a negative sign. Define the signed normalized rate where w|d|²>0,
p_* = −[(d^T A d)pbar+2w (A d)·delta_p]/(w|d|²).
Define a_* = −q/rho times 1_{rho^-3=M_pair,q<0}>=0, so R_comp=c∫∫chi rho^-3 w|d|² a_*.
D₂chi is the actual moving radial cutoff derivative chi'(rho/ell)(q/ell−rho ell'/ell²). The combined cutoff term is c∫∫rho^-3 w d^TA d D₂chi. Consequently the following signed aggregate includes the upper memory-gradient part of the one square:
Q = chi [a_*+p_*+(nu/3) sum_j beta_j²/beta] + D₂chi (d^TA d)/|d|².
At degeneracies use the undivided density and limits; no implicit positive term is set to zero. This includes the pressure response and memory spatial variation in the *same* rate; it is not an independent pressure variable or a future assumed decrease. The original signed speed-mismatch term G_speed and W_far remain in the full ledger. Neither is silently deleted.

## 3. New closed coupled rate sector (critical-budget allocation)

For any measurable pair sector at each t where the displayed joint signed Q<=m(t,rho), m>=0, and
[q²+(5 beta/12)|d|²]/(rs)<=eta(t,rho)²,
use the whole upper rate, not absolute values on the original pressure/compression exchange. A sufficient condition for the first mask is to bound
chi[a_*+(1+beta/3)(|pbar|/w+2|delta_p|/|d|)+(nu/3)|∇_X beta|²/beta]+(D₂chi)_+(1+beta/3)
by m; the signed Q mask is strictly more permissive. Neither mask is asserted for all pairs.

Set g=√(2/3)|u|^(1/2)u, D_g=nu||∇g||², D_c=nu∫(r|∇u|²/3+r|∇r|²/6); all definitions on full domain, D3=D_g+D_c as previously proved. Since w|d|²<=(3/2)|delta g|² and angular segment Jensen gives ∫_{S²}∫|delta g|² dx dσ <=(4π/3)rho²||∇g||², the aggregate rate on this sector has the following exact upper bound:
c∫∫rho^-3 w|d|² Q <= (3/(4nu)) D_g ∫_0^{2ell} rho m(t,rho) d rho.
For the speed part from the same square, endpoint symmetry can be used or simply enlarge each endpoint term to the full spatial pair domain. Its upper bound is
3 nu∫_0^{2ell} eta² d rho/rho ∫r|∇r|² <= 6 D_c ∫_0^{2ell} eta² d rho/rho,
since |∇r|²<=|∇u|² and hence D_c>=nu∫r|∇r|²/2.
Thus if ∫rho m<=4 epsilon_g nu/3 and ∫eta² d rho/rho<=epsilon_c/6, the total positive-upper correction on the specified sector is <=epsilon_g D_g+epsilon_c D_c, for any fixed epsilon_g,epsilon_c in (0,1). This preserves the negative square and w_jj globally. It uses **disjoint** parts of the SAME D3, with exactly known residual (1−epsilon_g)D_g+(1−epsilon_c)D_c, not an additional debit to the older weak mixed or pressure sector. This is an alternative complete allocation in this representation; if prior allocations are reused they must be deducted from the available fractions. The sector can move arbitrarily and change many times; no derivative of a mask was introduced because this is an inequality on the integrated full source, not a differentiation of a sector stock. The velocity, pressure, beta and chi all come from the same trajectory. Constants are independent of grid, frequency and number of passages. This is a genuine bound of a combined dynamical source, not just stock exposure. It does NOT control the complement or show that the masks become true eventually.

## 4. Separate energy-clock sub-sector for actual new compression records

This is useful also when the preceding critical rate mask fails. On any subset B of actual new closest-distance records with q<0 and w|d|²/|q|<=kappa(t,rho), one may directly bound
R_comp,B = c∫∫_B chi rho^-4 w|d|² |q|
<= c∫∫rho^-2 kappa(t,rho)(q/rho)².
The angular longitudinal Jensen bound ∫_{S²}∫(q/rho)² <= (4π/15)Z makes the coefficient EXACTLY 1/10:
R_comp,B <= (Z/10)∫_0^{2ell} kappa(t,rho)d rho.
In particular its time integral <= K E0/(10nu) whenever the latter radial integral is uniformly <=K. This is a direct uniform bound on the positive **record source itself**, unlike the previous exposure estimate; no future automatic discharge or fixed latency assumed. It is an alternative debit using the kinetic energy clock and can be used for compression records outside section 3: separate B from its rate numerator (remove a_* there), do not bound the same record twice. All remaining pressure, cutoff, memory-gradient, speed mismatch and out-of-mask terms remain. The energy clock may already have other coefficients on its RHS, which must be combined, never treated as another independent energy stock.

## 5. Causal response of the joint remaining viscosity, and limitations

Use Y=||g||²/2=Q_theta+(Y−Q_theta) with Q_theta and signed spectral response from previous note. S=Y+S_pair>=0; the two complementary heat stocks *partition Y*, they are NOT added as fresh positive energy. Exact balances of the two weights m_theta=1−exp(−2nu|k|²theta),1−m_theta retain opposite moving-weight corrections and signed transfer T_g (including pressure and curvature). The unused fraction of D_g is distributed with the same two positive modal weights; e.g. (1−epsilon_g)∫m_theta 2nu|k|² e_g and complementary (1−epsilon_g)∫(1−m_theta) 2nu|k|²e_g. They sum exactly to (1−epsilon_g)D_g. This is a bookkeeping allocation after the bound, not a claim that free-heat loss is a guaranteed future actual loss. On integrating the exact signed modal formula over time, the injection weights of disjoint chronological future intervals still sum <=1. The memory weights are genuine Lagrangian history, not reset at a local maximum. All this preserves the pressure sign and permits arbitrary actual reactivations.

Remaining open issue: the strong coupled sector where the aggregate signed rate or speed–memory geometry fails the radial bounds. There is no proven energy-clock bound of its remaining signed history; D3 itself is not a second known finite global budget. We have not proved d(J_++F)/dt<=CZ, nor an equivalent uniform critical-norm bound, nor any new universal turning time. Full NS global regularity stays open. No conjecture about the missing strong sector has been called a closed lemma.
