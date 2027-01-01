# Moving three-axis vortex core: curvature, real orientation dynamics and migration of the peak
2027-01-01. Follow e2edd8cf, 451fc651, a061381a. Frane's instruction: full local 3D vector dynamics and its time evolution, no primary total-energy argument. All formulas on smooth prefixes where ρ=|ω|>0; zero vortices use the original vector equation. GLOBAL REGULARITY OPEN.

## 1. Exact evolution of the orientation and amplitude curvature matrices
Let h=log ρ, g=∇h, G=∇ξ (rows vector component, columns coordinate derivative), C=−D²h, ξ=ω/ρ, α=ξ·Sξ, b=(I−ξ⊗ξ)Sξ, k=|G|². A=∇u, S=sym A. Use D_t=∂t+u·∇ and L_ρ=D_t−ν∆−2νg·∇; define q=α−νk. The full scalar equation is
 D_t h−ν∆h=q+ν|g|².
Consequently
 L_ρ g=∇q−Aᵀg,
 L_ρ C=−D²q−2ν C²−Aᵀ C−C A+Σ_l g_l D²u_l.             (M1)
Proof: differentiate twice; transport Hessian commutator is AᵀD²h+D²h A+Σg_l D²u_l. D²|g|²=2(D²h)²+2g·∇D²h. No term discarded.
The full vector law L_ρ ξ=b+νkξ yields, by differentiating its actual drift u−2νg,
 L_ρ G=∇b+ν ξ⊗∇k+νkG−GA−2νGC.                        (M2)
Because ξᵀG=0,
 ½ L_ρ k=G:∇b+νk²−tr(GᵀG A)−2ν tr(GᵀG C)−ν|∇G|². (M3)
Here tr(GᵀG A)=tr(GᵀG S) as GᵀG is symmetric. Both material curvature C and orientation G are actual three-by-three matrices, not independent scalar reservoirs. At a spatial vortex peak g=0, C=−D²ρ/ρ is PSD, and −2ν tr(GᵀG C)≤0. Thus strong amplitude curvature has a real negative term in directional-gradient evolution, which can lower the *directional* loss in the peak equation itself. It is not necessarily a simple added brake on growth. The source ∇b is governed by the full b-pressure-mixed equations e2edd8cf, not a freely assigned vector.
At a peak tr C evolves as
 L_ρ tr C=−∆q−2ν||C||_F²−2S:C
with mixed positive/negative strain-curvature interaction. All five geometric losses identified in 451fc651 are still the original viscosity. No favorable signs asserted for the other terms.

## 2. A moving maximum is not a material particle (exact result)
Define f=q+ν∆h=α−νk−νtr C. Actual log vortex maximum Y(t)=log M(t) satisfies Y'=f at active peaks (a.e.). Let x_*(t) be a smooth branch of nondegenerate spatial maxima so C(t,x_*)>0. Since g(t,x_*)=0, differentiating gives
 0=D_tg+D²h (x_*'−u)=∇f−C(x_*'−u),
 x_*'−u=C^(-1)∇f.                                    (M4)
(The term Aᵀg and derivative of |g|² vanish at the peak.) Hence
 Y''=D_t f + (∇f)ᵀ C^(-1)∇f.                         (M5)
The second term is always nonnegative. It measures the *actual* advantage of moving to a nearby point with stronger growth, rather than following the same fluid parcel. It is geometric, not an external forcing. A negative material acceleration D_t f can coexist with continued increase of global peak growth, because a moving peak samples different particles. This is a concrete and unavoidable mechanism for apparent recovery/jojo and for donor/receiver handoffs. No upper sign is imposed.

No inverse at degeneracy: at any active peak x0 at t0, transport the actual particle X(t) through it, and use Y(t)≥h(t,X(t)) with equality at t0. For every small ±ε this yields
 Y(t0+ε)+Y(t0−ε)−2Y(t0) ≥ h(t0+ε,X(t0+ε))+h(t0−ε,X(t0−ε))−2h(t0,x0).
Where Y has a second derivative, Y''≥D_t² h at **each** active peak; D_t²h=D_t f there. This includes flat/degenerate peaks without dividing by C. Where the active branch switches, left/right slopes are min/max of active slopes by the maximum envelope rule, hence any jump of Y' at a switch is upward. These are inequalities on the physical maximum, not a claim that the same maximizing particle persists. On a compact smooth positive-max time interval, one may use actual Lagrangian labels of active points restricted to a compact neighborhood with positive ρ, giving a uniform local lower bound for their smooth second derivatives and hence a locally semiconvex maximum envelope. The formula M5 applies only on nondegenerate smooth branches; the inequality is the safe alternative at all other times.

## 3. Exact consequence for the adversarial periodically repeating 3DNS profile
In the similarity variables of a061381a let r=|Ω|, h*=log r, W actual drift plus y/2, a=ξ·S_*ξ and b* in tangent plane. The same derivation yields M1–M3 with D*=∂s+(W+y/2)·∇, A*=∇W+I/2 in derivative commutators, q*=a−1−νk*. The -1 is the exact similarity growth rescaling and its spatial derivatives vanish. Thus M2 contains an additional −G/2 compared with using ∇W only, and the curvature equation has an additional −C. This matters when comparing physical-time and similarity-time trajectories.
For Y*(s)=log max r(s), f*=a−1−νk*−νtr C*, exact at each active peak:
 Y*'=f*, and on nondegenerate branches Y*''=D* f*+(∇f*)ᵀ C*^(-1)∇f*.
Over a profile period P, signed first derivative integrates to zero. If maxima have finitely many smooth nondegenerate branches per period (conditional extra hypothesis), the second derivative integral including any upward jumps is zero as well. Then
 ∫ D* f* ds = −∫(∇f*)ᵀ C*^(-1)∇f* ds − Σ jumps of Y*' ≤0.
For more general degeneracy use the envelope inequality, not the inverse formula or a guessed zero correction. This is why a local material braking test alone cannot rule out a repeated profile; it may already be consistent with negative material mean acceleration and positive migration correction. The actual compatibility of the *whole* same-flow pressure/deformation/diffusion with this repeated migration must be tested. No claim made about existence or nonexistence of Alpöge–Buckmaster's candidate; their numerical certificate is separate from Lean and not independently verified here.

## 4. CORE next target
Use simultaneous actual matrix M1–M3 with b, α, pressure Hessian evolution and nearby shell contrast. At candidate peaks measure f, material change D_t f, migration excess (M5), all three axes and the five loss channels; compare migrating maxima and actual labeled particles without resetting the fluid. Look for an independent cumulative upper on net stretch of the true max envelope, with migration retained. Global proof OPEN; ¾D₃ untouched.