# CERBERUS: actual composite adverse pressure, anisotropy, covariance, J reaction and weighted C0 on one finite R³ history

DOKAZANO for the explicitly constructed finite histories, subject to independent review. This strengthens 35cf433a81863b54191d15a1f19937c64f8d5eb0, 9dffcb079f8965dbb4699c2d5c5eb78f9a2a9ce3 and initial cost 4213ef9fc0f0b2cc5e4a578edc5d443eb0efeba0. One genuine datum and fixed positive viscosity per chosen finite interval. No countably infinite fixed datum, no singularity or global regularity claim. J_E/A,¾D3 protected. Here "adverse" always refers to the displayed signed component, not to an assertion that the entire signed remainder has one sign.

Use raw geometric law 0fd9865..., normalized J law b1432cfc1a3032ef77abafc150cd69f182eff2d9 and exact C0 law f6d99e66b3085559a282ec95286b1b949ab5ebab:

p=P/Z, k=p−nu A/Z, c=Z/U, chi=k/(nu c), xi=(chi−1)_+/chi;
rho=|omega|²/Z, b=log(1+rho/epsilon), B=int rho b, C0=int(rho−epsilon b), Be=B−C0, Lambda=B/Be;
x=K/Be, y=p+x, Y=x/(nu c), z=zraw/(2nu²c²),
zraw=Pi_b/Be+(1−Lambda)Pi0, Pi0=−int omega.Hp omega/Z;
y'=zraw+Gv+Gh−Dgeo+Vnu, Dgeo=y²+x²;
Y_s=z−p_hat+Lambda R_X−a_eY, s'=2nu c, a_e=1+chi+Y−2De, p_hat=Pi0/(2nu²c²).
C0'=−2epsilon int j/(rho+epsilon)+2kD0+VC, D0=epsilon int rho/(rho+epsilon), j=omega.q/Z.
The actual weighted derivative return in f6d99e66 uses w=xi Y/B. No newly available budget is inferred from this weight.

## 1. Three actual near-cell scalar carriers, no prescribed injection or artificial stress

Use same smooth periodic horizontal steady Euler stream function psi=cos x cos2y+a cos2x cos y, a>1/4 near1/4. It has weak saddle (pi,0) covector magnitude lambda_g>0 arbitrarily small, and multiple distinct symmetry-related strong saddles of rate lambda_d=lambda_l>1 (see exact roots and Hessian in 9dffcb...). At stationary saddle true full pressure Hessian horizontal part is −lambda² I, vertical part zero. Full 2D3C u=(v,w) with v=(psi_y,−psi_x) and w a genuinely advected scalar gives exact full Euler. For positive viscosity its exact subsystem has decaying horizontal eigenflow and passive advection-diffusion, followed by full-space transfer below. No independence is assumed after diffusion or localization.

Choose finite T>0, desired large log product record R, raw relative square excess tolerance delta>0, and small anisotropy/degeneracy tolerance eta>0. Choose weak lambda_g relative to lambda_d, in particular 2lambda_g<lambda_d/32, and T large enough that 2lambda_g T>R with margin if demanding a large record. This is arbitrary prescribed lower horizon and record requirement, NOT arbitrary fixed short T at fixed donor.

Three compact smooth transverse packets of one w(0) live in distinct saddle neighborhoods:

* g: growing weak covector +lambda_g, very large raw initial gradient mass m_g, extremely tiny support radius r_g;
* d: decaying strong covector −lambda_d, tiny relative raw initial gradient mass m_d≤lambda_g m_g/(8lambda_d), even larger log weight via radius r_d;
* l: growing strong covector +lambda_l, finite raw mass m_l≥4 Z_h, fixed small support radius r_l, but small density relative to the huge total Z.

Here Z_h is fixed donor vertical-vorticity enstrophy. Each scalar is a genuine oscillating smooth carrier with direction approximating desired covector; use exact local finite-time inverse-flow approximation in prior archive. For l choose its orientation/size first, to achieve uniform integrated stretching P_l>= (7/8)lambda_l M_l and M_l>=2 Z_h for all 0<=t<=T (M_l is its actual raw gradient mass). This is possible with strict approximations to M_l=m_l exp(2lambda_l t). Its gradients and support are then fixed finite for chosen T. It can also have arbitrarily small kinetic energy at this fixed mass by making r_l small (Poincare). The log packet choices below do not change l.

Choose m_g so large that uniformly on the fixed finite T: raw g mass dominates Z_h+M_l and d, and relative density rho on diffuse patch l and on the donor-alone region outside g,d is <=eta_1 epsilon, eta_1 chosen small below. This is possible from finite sup gradient of already fixed l and donor, and min raw g mass comparable m_g. Choose d mass suitably small relative g, then approximate the g,d target directions to strict desired accuracy through T. All derivatives finite once selected. The four raw contributions (donor, g, d, l) follow actual Euler flow; since supports disjoint under measure-preserving flow, the horizontal gradient energies of w add; the donor vorticity is in vertical component.

Now choose entropy log weights for g,d exactly as in 35cf433:
Q=m_d L_d, r0Q=m_g L_g, L_i=2log(1/r_i),
r0=r_f exp[−2(lambda_g+lambda_d)T], 0<r_f<<1.
Q large after all above finite choices. Their radii tend to zero at fixed raw masses. This both realizes strong log dominance over old fixed l and donor, and ensures negligible concentrated support-area terms below. Directional approximation errors can be fixed smaller than the strict positive excess target min r0 before Q increased. In exact near-saddle limit, g and d masses follow exp(±2lambda T), and W_d=Q exp(−2lambda_d t), W_g=r0Q exp(2lambda_g t). Actual finite approximation of log spatial integrals is that of 35cf433, with l contributing bounded, then negligible divided log weight. Crucially the exact full 2D3C cancellation q=(A_h J∇w,0), j=−∇w·A_h^T∇w/Z keeps q and j controlled by fixed horizontal donor strain, not enormous full S from narrow high-gradient carriers.

## 2. Simultaneous raw and weighted signs on this actual reference

Raw p is close to lambda_g and positive uniformly, since raw g mass dominant, d decays and l raw fraction chosen small. Impose 0<p<=2lambda_g and p>=lambda_g/2 strictly. Product UZ grows all times in Euler, with log increase arbitrarily close to 2lambda_g T (arbitrary large chosen T), as U constant and raw g dominates at both endpoints. Raw pressure Pi0 positive: near saddles each horizontal vorticity contribution is lambda_i² M_i/Z, while donor vertical contribution is zero identically. Choose errors to preserve strict positivity.

Define actual vorticity anisotropy tensor C_omega=Z^(-1)int omega⊗omega. Because g dominates raw Z and its direction is arbitrarily close to its selected stationary eigen-direction uniformly on T, C_omega is arbitrarily close in operator norm to the rank-one projector onto that direction. This is genuine vorticity covariance anisotropy, not an anisotropy of a free assigned tensor. Velocity Reynolds tensor can simultaneously be strongly anisotropic: U_ww=||w||² can be made arbitrarily small relative horizontal donor kinetic energy by Poincare at the chosen radii (m_g,m_d fixed before r_g,r_d shrink; r_l can be chosen small at fixed m_l initially). Euler scalar L² conserved, so relative vertical variance remains small; cross terms bounded by Cauchy. The saddle pressure Hessian itself has distinct horizontal and vertical eigenvalues. All these are distinct tensor statements.

Entropy weights (1,r)/(1+r) on a in {−lambda_d,+lambda_g}, r=r_f exp[−2(lambda_g+lambda_d)(T−t)], have mu=E_w a<0. Since Q large, actual weighted terms approximate uniformly
x=mu−p, y=mu, zraw=E_w a², Lambda=1+o(1),
Gv=E_w(a−p)², Gh=o(1).
Raw p here stays actual and includes l. Signed exact raw response y' approaches
2 Var_w(a)=2(lambda_g+lambda_d)² r/(1+r)²>0,
by the exact common law and the true near-cell contributions (same algebra as 35cf433). Errors chosen below finite strict min value on T. As r_f can be arbitrarily small, still with r0>0, get true 0<y'<=delta Dgeo, Dgeo comparable lambda_d², and x<−2p throughout. Positive raw and entropy-matched pressure retained. Thus the raw square can be sustained and nearly fully replenished even with near-rank-one raw covariance.

## 3. Actual high-density correction C0 near 1 but DECREASING: sign missing from two-packet construction

Let V_g,V_d denote actual support areas (times fixed finite vertical period) of the concentrated carriers. These are constant under Euler flow and arbitrarily small. For the dilute patch l, despite m_l large relative donor, choose m_g so that rho<=eta_1 epsilon there for all t. Then D0_l is close to its actual normalized mass, while
epsilon int_l j/(rho+epsilon) >= int_l j−eta_1 int_l |j|
>= ((7/8)lambda_l−eta_1 L_h) M_l/Z
>= (3/4)lambda_l M_l/Z
by actual stretching estimate and horizontal L_h=||grad_h v||_infty, choosing eta_1 sufficiently small. This is an integral sign estimate, not the stronger false claim j pointwise positive throughout the packet. Off all carriers j=0. On g,d, |epsilon j/(rho+epsilon)|<=epsilon L_h pointwise, hence those two terms have total magnitude <=epsilon L_h(V_g+V_d). Bound D0 by
D0<= (Z_h+M_l)/Z+epsilon(V_g+V_d).
Since M_l>=2Z_h, p<=2lambda_g<lambda_l/32, the exact Euler C0 law gives
C0'<=−(3/2)lambda_l M_l/Z + 3p M_l/Z +2epsilon(L_h+p)(V_g+V_d)<0
uniformly on the selected finite interval by sufficiently tiny r_g,r_d. Every inequality uses the same actual field. No viscous contribution omitted at positive viscosity: it is zero here at Euler, and bounded, with multiplier nu tending to zero, on the selected compact smooth reference.

At the same time
0<1−C0=epsilon int log(1+rho/epsilon)
<= (Z_h+M_l)/Z
 +epsilon sum_{i=g,d} V_i log(1+(M_i+Z_h)/(epsilon Z V_i)).
Second estimate is Jensen on actual concentrated support, with total donor contribution at most Z_h. This can be made arbitrarily small by raw g domination and tiny V_i, uniformly on T. Hence C0 is nearly 1 but actually decreasing, despite genuine positive record growth. The dilute strongly stretched patch removes high-density complement mass more quickly than global normalization replenishes it. This is exactly the signed physical term lost by a pure-mass bookkeeping argument. It does NOT contradict the fixed-datum all-late convergence C0->1 proven in f6d99e66 under hypothetical Z->infinity: our selected finite interval is not such an infinite history.

## 4. Actual positive unmatched R_X and full adverse normalized J coefficient

At each fixed prepared smooth Euler reference, transfer continuously to small positive nu, ensuring chi>1 throughout because P has strictly positive min and A,c,Z finite on the chosen T. For the pressure/spatial normalized R_X (same archive conventions), exact Y_s law implies
2nu²c² Lambda R_X = x'−x c'/c−(zraw−Pi0)+2nu c a_e x.
As nu->0 at fixed smooth preparation, c'/c->2p, nu c a_e->p+x, so limit is x'−zraw+Pi0+2x².
The raw Euler exact mean law p'=Pi0+||q||²/Z−2p² approaches 2(Pi0−p²) in the near-saddle model; donor q=0, donor pressure contraction zero. Thus, using y'=2(zraw−mu²) and x'=y'−p', the actual limiting expression approaches
zraw−Pi0+4p(p−mu)>0.
Indeed zraw near lambda_d², whereas Pi0 near lambda_g² because the raw g dominates; l and d raw fractions can be chosen arbitrarily small. All approximation margins fixed before choosing positive nu. This proves positive actual unmatched R_X, not a free source inserted to offset the negative square. R_X is the particular normalized nonpressure source from the archive, including its normalization terms, not raw K' alone.

For fixed kappa>0 (e.g. .2), the exact J scalar polynomial b1432cfc1a3032ef77abafc150cd69f182eff2d9 has
nu² P0poly ->[(x+p)²+0.5p²]/c²,
nu³ P1poly ->(2p+x)x²/c³.
As x≈mu−p<−2p, P1poly dominates negatively for small positive nu, true P0poly+kappa P1poly<0. The whole D_J also adverse, not just this polynomial: z positive and leading
nu³ D_J -> (kappa/c³)[(3/2)p zraw+(2p+x)x²].
Choose r_f small enough that mu<=−.9lambda_d, p<=lambda_d/16; then positive term <=.094lambda_d³ times safety margins, negative term <=−.67lambda_d³, strict. Thus actual D_J<0 and actual favorable selector fails after all indicated algebra, with positive physical pressure, positive actual R_X, true records and extreme covariance anisotropy.

## 5. Genuine weighted C0 adverse contribution; integration by parts is not a new sign

With w=xi Y/B, x<0 and C0'<0 on reference transfer, actual w<0 and C0_s<0 for positive nu and hence
int_0^S w(C0)_s ds = int_0^T w C0' dt >0.
At fixed finite prepared smooth profile and epsilon, as nu->0,
nu int_0^S w(C0)_s ds -> int_0^T [x/(cB)] C0' dt >0.
The product integrand is continuous on selected compact interval with fixed positive denominators, xi->1 uniformly. Thus the unweighted smallness 1−C0≤eta by itself is not a bound for this actual weighted contribution, even after genuine C0 degeneracy. This family comparison does not fix nu and u0 simultaneously; scaling to fixed energy/viscosity would have to covary epsilon and incurs the previously proved huge Sobolev costs. The original signed term remains in its full ledger, not independent extra available dissipation.

Audit the exact integration-by-parts alternative:
int w C0_s = [w(C0−1)]+int (1−C0)w_s.
In this construction it is NOT shown that both endpoint and derivative return are adverse. In fact derivative-return can be favorable: in the reference leading log model (cB)'/(cB)=2mu, so (nu w)' has sign governed by x'−2mu x. x' is small (raw concentration p nearly constant and r_f tiny), while mu x positive comparable lambda_d². Thus derivative-return negative with strict margins in this model; exact smooth approximations and xi derivatives (O(nu) at fixed reference with p bounded below) preserve. Positive whole C0 weighted contribution is supported by actual endpoint growth. Retaining that endpoint is mandatory; the negative return cannot be counted separately while dropping its positive endpoint. Conversely this does not refute full joint ledger bound, because other signed terms and data-dependent initial endpoint remain available.

## 6. Genuine full 3D R³ finite-energy transfer and exact scope

Choose first fixed finite T,R, tolerances, fixed smooth donor and packet l, then huge finite m_g, m_d>0 with small ratio, packet orientation and Q finite enough for all strict signs/margins. Only then choose sufficiently small fixed positive nu so that true periodic NS on same initial field retains all these strict inequalities and full viscosity included; no time-varying nu or reset. Use audited long finite-time modulation and pressure transfer 2110e20c9dd1eff76315a59137566f8481653fe0, with actual divergence-free curl cutoff and true pressure Poisson, fixed epsilon_L=epsilon/V_L. For selected finite L large, actual full NS R³ compact smooth initial datum and full smooth evolution retain strict signs and tensor/entropy tolerances through the chosen T. This is not a claim that the periodic exact subsystem itself is an R³ solution; full pressure and cutoff evolution are recomputed by the transfer. No artificial disjoint pressure definitions.

Consequently a real composite finite history can simultaneously have:
* growing product record, arbitrary large finite log record for appropriately chosen T;
* near rank-one raw vorticity covariance and strong velocity/pressure anisotropy;
* positive raw and entropy-matched pressure; adverse x<−2p; near-saturation with strictly positive small net geometric excess;
* positive actual unmatched normalized R_X and negative total normalized J reaction D_J;
* C0 arbitrarily close to 1, but decreasing, with positive actual weighted integral int w C0_s.

The archive 4213ef9... already gives necessary exponential initial derivative cost and fixed-donor initial-tail obstruction for the narrow packets. This composite additionally needs huge raw initial gradient mass relative to dilute carrier. Repeating infinitely many nonvanishing initial stages by shrinking copies in one fixed H^(1+sigma) datum fails those support/Gagliardo and bounded donor evolution estimates. The full-space transfer is finite and cannot be passed to infinitely many disparate choices without convergence/stability not available. On a single fixed arbitrary evolving full 3D datum, new dynamically generated fine-scale carriers and simultaneous temporal pressure/geometry feedback are still unbounded by this argument. No proof that cumulative whole signed net deficit remains finite or diverges. GLOBAL REGULARITY — OPEN; no new debit or double count.