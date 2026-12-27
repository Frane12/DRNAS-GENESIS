# Strong causal complement: actual memory-gradient, square and reflected pressure-acceleration ledger

25 December 2026. **New unconditional energy-clock bounds on logarithmic memory, its strong spatial gradient in a logarithmic measure, and a signed memory-weighted pressure/geometry/viscosity combination. Exact coupling to the remaining common viscous square. Not a proof of the required full strong-sector estimate.** This note continues JOINT-CAUSAL-DYNAMIC-STORAGE-LEDGER.md, not the earlier closed sectors. Work on one smooth, solenoidal, unforced NS solution on R³, ν>0, E(0)=E0<∞, Z=||ω||². All assertions hold on its existing smooth strip 0<=t<=T, with constants uniform for T below a hypothetical finite singular time. Use sufficiently regular finite-energy data (e.g. H^m for large m) on each compact smooth strip. At velocity zeros use the existing smooth norm regularization and undivided identities. Pair motion is exact volume-preserving material transport. There is no assumption that D3 is integrable up to a singular time.

## 1. Gradient evolution with true retained memory; no artificial restart

Coordinates X=(x+x')/2, y=x−x', rho=|y|, n=y/rho, d=U−V, q=n·d, m=(U+V)/2, w=(|U|+|V|)/2. D₂=∂t+m·∇_X+d·∇_y; each endpoint acceleration is −∇p+νΔu. In particular with delta_A=−delta∇p+νdeltaΔu,
D₂rho=q, D₂n=(d−qn)/rho, D₂d=delta_A,
D₂(q/rho)=(|d|²−2q²)/rho²+n·delta_A/rho.
These are complete material identities; the pressure difference is from the same Poisson solution, no separate tensor choice.

Let M_pair=max_{0<=s<=t}rho(s)^(-3) on the same pair of labels, beta=rho³M_pair−1, a=log(1+beta)>=0. Define the actual nonnegative reflection rate mu=(D₂M_pair)/M_pair=−3(q/rho)1_{rho^-3=M_pair,q<0} a.e. Then
D₂a=3q/rho+mu,
D₂beta=(1+beta)(3q/rho+mu).
The reflection is supported on beta=0. D₂a=0 there a.e., and spatial gradients of a and beta vanish a.e. on their zero sets. This does NOT mean their spatial derivatives are zero as distributions at a change of active record. Differentiate using transported weak derivatives, keeping the distributional reflection.

Define g_X=∇_X a, g_y=∇_y a and velocity-gradient matrices L_U=∇u(x), L_V=∇u(x') (columns are coordinate derivatives). The exact commutators are
D₂g_X = (3/rho)(∇_X d)^T n − (∇_X m)^T g_X − (∇_X d)^T g_y +∇_X mu,
D₂g_y = 3[(d−2qn)/rho²+(∇_y d)^T n/rho] − (∇_y m)^T g_X −(∇_y d)^T g_y+∇_y mu.
Here ∇_X m=∇_y d=(L_U+L_V)/2, ∇_X d=L_U−L_V, ∇_y m=(L_U−L_V)/4. The full evolution of L_U,L_V is D₂ L_U=−L_U²−∇²p(x)+νΔL_U and the analogous L_V equation. This jointly retains deformation, rotation, pressure Hessian and viscosity; all commutators and pair-history reflection terms are included. In particular one may not replace ∇_X mu by zero based on its zero-set support.

## 2. Exact dynamical cancellation with the existing joint square

Keep the previous stock A=n n^T+(beta/3)I, S_pair=c∫∫chi rho^-3 w d^TA d, c=3/(8π). Set B=1+beta/3, alpha_j=w_j/w, d_j=∂X_j d, z_j=d_j+alpha_j d+(beta_j/6)A^-1 d (at beta=0 beta_j=0 a.e. and use z_j=d_j+alpha_j d). This is the exact previously completed square, not a second square purchased from dissipation. Since A n=B n, n·A^-1 d=q/B. Therefore the forcing of g_X in section 1 is
(3/rho)n·d_j=(3/rho)n·z_j−3alpha_j q/rho−[(1+beta)q/(2rho B)]g_X,j.
The coefficient of g_X,j has no fixed sign, but it is precisely the q-driven half logarithmic derivative of B. Define h=√B g_X. Since
D₂√B/√B=(1+beta)q/(2rho B)+(1+beta)mu/(6B),
the q-dependent coefficient cancels **exactly**, irrespective of contraction or expansion. The extra mu g_X term is zero a.e. on the record set. Also √B ∇_X mu=∇_X(√B mu)−mu∇_X√B=∇_X mu in the weak product-rule sense, because √B=1 on the support of mu and ∇_X beta=0 there a.e. Thus the full gradient equation is
D₂ h = F_X −3√B (q/rho)alpha −(∇_X m)^T h −√B(∇_X d)^T g_y +∇_X mu,
F_X=(3√B/rho)(n·z_j)_j.
The last term remains a distribution, exactly as above. For beta>0 this follows directly from the material chain rule, and the zero-level formulation follows by weak transport differentiation on smooth strips. No arbitrary division at beta=0.

The unallocated joint viscous square splits in precisely these variables:
2cν∫∫chi w rho^-3 sum_j z_j^TA z_j
 = (2cν/9)∫∫chi w/rho |F_X|²
 + (2cν/3)∫∫chi w beta rho^-3 sum_j |z_j−(n·z_j)n|².
Both are nonnegative, simultaneously exact. The first is a temporal action on the actual source driving the normalized memory gradient, after all other signed drivers are retained. The second is a transverse remainder, not used here. If previous estimates have used a fraction of this square, restrict both terms to the remaining fraction. In particular it is invalid to claim either is separately finite from E0 just because the square has a favorable sign.

For any off-record material interval I where chi w>0, and h, other coefficients are absolutely continuous along a.e. labels, let G_X denote the sum of the other signed drivers in the full equation (on such an interval mu=0). Then the exact Cauchy estimate is
|h(b)−h(a)−∫_I G_X dt|² <= (∫_I rho/(chi w) dt)(∫_I chi w/rho |F_X|² dt).
Integrating the weighted squared force over disjoint episodes uses exactly the first partition above. Globally, use test functions and the weak equation to retain ∇_X mu; do not extend this pointwise interval identity through a reflection jump by dropping its impulse. This identifies the actual cost of forcing the gradient and preserves the transverse square. It is not a bound for unweighted h or its total recharging from E0.

## 3. Unconditional quantitative material memory bound using the original energy clock

Fix ANY R>0. Choose a smooth nondecreasing f_R(rho) equal to log(rho/R) for 0<rho<=R, constant for rho>=2R, 0<=rho f_R'<=1. This is purely a test observable, not a modification of NS or the original stock. For the entire true history of the same pair, let
a_R=3[f_R(rho(t))−min_{0<=s<=t} f_R(rho(s))]>=0.
For current rho<=R, monotonicity of f_R and the actual running min give a_R=a exactly, even if the pair has left and reentered the ball arbitrarily many times. There is no reset. Its true material derivative is
D₂a_R=3 f_R' q+mu_R,  mu_R=−3 f_R'q 1_{f_R=min f_R, f_R'q<0}>=0.
The support of mu_R is a_R=0 and D₂a_R=0 a.e. there. In particular |D₂a_R|<=3 1_{rho<=2R}|q|/rho a.e.

By volume preservation of both endpoints, integrate over current pairs or initial pair labels with the same measure. The exact longitudinal angular Jensen estimate already proved gives ∫_{S²}∫ (q/rho)² dx dσ<= (4π/15)Z. Thus, writing Λ_R=(4π/5)(2R)^3 E0/ν,
∫_0^T ||D₂a_R||_{L²(pair)}² dt <= 9(4π/15)∫_0^{2R}rho² d rho∫_0^T Z dt <= Λ_R.
Since a_R(0)=0, the material Cauchy inequality gives
sup_{0<=t<=T} ||a_R(t)||² <= T Λ_R, and ∫_0^T ||a_R||² dt <= T²Λ_R/2.
More strongly at each t, ||a_R(t)||² <= t Λ_R. This supplies a uniform unconditioned bound on logarithmic actual compression memory in full pair measure on every finite interval, with no bound on number of compression records and no lower bound for distance. It is NOT a uniform bound of beta=exp(a)−1. For example L² bounds on a alone allow exponentially large beta on shrinking sets; no claim that such arbitrary examples are NS trajectories.

## 4. A quantitative bound on the strong spatial gradient of actual memory

At current rho<=R, choose any actual minimizing time tau for rho(s) on [0,t]. The inverse flow endpoint maps J_U=D_x Phi_{tau,t}(x), J_V=D_{x'} Phi_{tau,t}(x') obey the true backward tangent ODE. On a compact smooth strip the minimum is locally Lipschitz away from the diagonal; at differentiability points its spatial derivative equals the derivative at an active minimizer (all active derivatives agree when the envelope is differentiable). Therefore exactly
∇_X a = −3 (J_U^T−J_V^T)n_tau/rho_tau.
This is the gradient of the *actual* minimizing distance, not a gradient of a frozen remembered scalar. No independent spatial moments are assumed.

Define I_U(t,x)=∫_0^t ||∇u(s,Phi_{s,t}(x))||_op ds, and I_V analogously. The noncommuting tangent integral equation and Gronwall in ordinary operator norm yield ||J_U−I||<=exp(I_U)−1, and similarly J_V; subtract I before applying the estimate because pure common translation must not create this gradient. Since rho/rho_tau=exp(a/3), and (e^I_U−1)+(e^I_V−1)<=e^(I_U+I_V)−1, one obtains the pointwise **logarithmic** bound
rho |∇_X beta|/3 <= exp(4a/3)[exp(I_U+I_V)−1],
log(1+rho |∇_X beta|/3) <= 4a/3+I_U+I_V.
The gradient of the memory is tied to actual past endpoint deformation histories; no global Lipschitz norm or unproved regularity integral used on RHS. Each history has ∫_x I_U² dx<=t∫_0^t ||∇u||₂² ds<=t E0/ν by incompressibility and material Cauchy. On the current pair ball rho<=R, the endpoint integration volumes are exactly 4πR³/3. By Minkowski and section 3,
||log(1+rho |∇_X beta|/3)||_{L²(rho<=R)}
 <= [(4/3)√((4π/5)8)+2√(4π/3)] (R³ t E0/ν)^(1/2).
Valid a.e., including ties of minimizers. In particular the measure of pairs in this ball for which rho |∇_X beta|/3>=e^s−1 is bounded by the square of this RHS divided by s², for any s>0. The estimate also controls the log of rho|∇_X beta|/(3√beta) on beta>=1. It is an unconditional strong-gradient measure bound from actual history, not an interpolation assuming D3. The quadratic gradient divided by beta, with the *exponential* memory/velocity weight in the original stock, remains uncontrolled by this logarithmic bound; in particular beta near zero requires the exact square/weak formulation, not division by zero.

## 5. Exact cumulative SIGNED pressure/viscosity/geometry cancellation with actual log-memory weighting

This is a new closed combined source identity, not merely an exposure estimate. Full material acceleration gives, in distributions along labels,
D₂² a_R = 3 G_R +D₂ mu_R,
G_R=f_R'' q² + f_R'[(|d|²−q²)/rho − n·delta∇p+ν n·deltaΔu].
All three terms must be taken together. Within rho<=R this is
G_R=(|d|²−2q²)/rho²−(n·delta∇p)/rho+ν(n·deltaΔu)/rho.
The transition region R<rho<2R is retained in G_R exactly (f_R', f_R''). No singular hard radial-boundary term is lost. No pressure sign assumption.

Let eta(t)>=0 be smooth with compact support in (0,T). Convert to material labels before integrating. The reflection term cancels under the actual history weight:
∫ eta a_R D₂ mu_R = −∫ mu_R(eta' a_R+eta D₂a_R)=0.
The proof uses the true support of the reflection and a_R=0, D₂a_R=0 there a.e.; use weak-in-time integration by parts of the Lipschitz material observable. It also accounts for arbitrary switches of the earlier minimum without claiming D₂ mu_R itself vanishes. Integrating a_R D₂²a_R by parts now yields the exact signed identity (pair/time integrals over whole domain)
3∫_0^T∫∫ eta a_R G_R =
−∫_0^T eta ||D₂a_R||² dt +(1/2)∫_0^T eta'' ||a_R||² dt.
For smooth strips all pairings are justified by the preceding L² estimates and the translation estimates for full smooth endpoint accelerations and gradients; the time integration is in material coordinates. Equivalently first cut off at nonzero label separation and bounded labels, then take limits with these L² bounds. This identity is valid without a compulsory turning point, fixed time delay or sign of pressure. Consequently
3∫_0^T∫∫ eta a_R G_R <= (Λ_R/2)∫_0^T t (eta'')_+ dt.
The exact signed negative term is also absolutely integrable in time (<=||eta||∞Λ_R), and the signed boundary/test correction is bounded by (Λ_R/2)∫ t |eta''|. For a finite unwound smooth material episode with endpoint a_R=0, the boundary a_R D₂a_R cancels and the constant-test paired integral equals the negative radial action −∫|D₂a_R|². Using compact time tests as written is the safe full-domain formulation even if there is no complete discharge by T. No extra physical energy is created by the negative action: it is bounded using the same single kinetic energy clock.

This is an actual uniform signed cumulative upper estimate for the log-history-weighted combination of pressure, relative acceleration geometry and viscosity on arbitrary finite horizons, independent of resolution and number of reactivations. It does NOT bound the separately signed pressure term or substitute a positive estimate for it. In particular it uses a_R instead of the original strong P_joint weight w(q n+(beta/3)d) /rho³ and the original source has additional mean-speed pressure work. That weight is not uniformly bounded by a_R and the strong viscous mixed remainder contains w|d|²|∇_X beta|²/(beta rho³). Neither follows from the estimate in sections 3–5. The remaining strong weighted conversion is not established, so global regularity/J_r O(1+L²) is still OPEN. These bounds are closed sub-results with their own exact scope, not a renamed final condition.

The companion JS independently checks 512 rational instances of the normalization and exact gradient square split (n=e1 by rotational invariance), and 256 no-reset reflected histories with rational crossing times, confirming the integration by parts boundary action and vanishing weighted reflection. Those checks test algebra, not the completeness of NS regularity proof.
