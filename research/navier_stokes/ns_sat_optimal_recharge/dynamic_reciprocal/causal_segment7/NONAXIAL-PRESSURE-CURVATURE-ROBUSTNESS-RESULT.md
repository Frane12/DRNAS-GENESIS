# Nonaxial pressure-curvature robustness: signed reflection theorem, actual exact tangent and nonlinear remainder

Original unforced periodic initial field abc=(−1,−1,−1,−1), h=−1, ν=1/1000; axial material pair initially X=(π/2,0,0),Y=0. This is the same initial data family as the numerical raw-pressure turn near .5884, but all exact jets in this panel refer to t=0. No claim about that later event, no universal curvature sign, no cumulative counterexample. R_rem open; physical ¾D₃ untouched.

## Reflection and exact disappearance of the first-order rotation correction

Let R be either transverse coordinate reflection; action on velocity R u(Rx), pair labels RX,RY. Full NS, Poisson pressure, Leray and true viscosity are equivariant under this orthogonal transformation. On any common smooth finite strip, uniqueness yields transformed material flow. For f=A_p·L d+e·L F_p (actual raw pressure), every vector factor transforms by R and L=¼I+3nnᵀ transforms as R L Rᵀ; longitudinal orientation change is fully included. Therefore f and its genuine time derivatives including f″ are invariant. At base reflection-equivariant u, axial pair fixed by both transverse reflections, the derivative of this scalar functional annihilates each reflection-odd state/label direction. Its full first variation equals that of the average over the two-reflection group, namely the doubly-even projection. For a pure odd direction and an initial label family that reflects under ε→−ε, this is the exact identity f″(ε)=f″(−ε). The parameter derivative is zero wherever smooth parameter dependence holds. It does not impose a sign or numerical size on the second-order correction.

Further, any perturbation of a genuinely axial base has zero first variation **of the rotation part of f″**, even if the full perturbation mixes parities. At the base n′=n″=0 and L′=L″=0. All material vector factors A_p,d,e,F_p and time derivatives remain axial. The rotation part consists precisely of the terms containing L′ or L″ in the exact second derivative of the two triple products. At first variation, differentiating another factor yields a term still containing the base zero L′/L″. The remaining variations
δL′=3(δn′ nᵀ+n δn′ᵀ), δL″=3(δn″ nᵀ+n δn″ᵀ)
have only axial-transverse contractions, since δn′ and δn″ are transverse by differentiating |n|²=1 and using n′=n″=0. Their contraction with both axial vector factors is zero. Thus first-order rotation correction vanishes exactly wherever the base pair remains axial, although the full pressure curvature can vary to first order via doubly-even field changes. Actual rotation at nonzero perturbation can be substantial and must be retained. No rotational effect is counted as viscosity.

## Exact parametric nonlinear remainder on a verified smooth finite tube

For fixed ν>0 let B(u,v)=P(u·∇v); u solves NS, and u_ε solves with initial affine perturbation u_ε(0)=u(0)+ε w(0). The exact tangent w solves w_t−νΔw=−B(u,w)−B(w,u). The full nonlinear remainder z=u_ε−u−εw satisfies exactly
z_t−νΔz=−B(u,z)−B(z,u)−B(εw+z,εw+z), z(0)=0.
The final term contains all quadratic and mixed products; no term is discarded. On weighted Fourier analytic norm from the full event certificate with submultiplicative weight, heat smoothing yields for a slab of length h and positive viscosity:
Z≤Z_a+K[2 M Z+(|ε|W+Z)²], K=√(2h/ν),
Z=sup_slab||z||, M=sup||u||, W=sup||w||. If for |ε|≤ε₀ the inherited bound is Z_a≤C_a ε² and one chooses C with
C>C_a+K[2MC+(W+C ε₀)²],
the usual first-exit/Galerkin bootstrap proves Z≤C ε² on the slab. Only if the actual local norms and inherited errors are validated does this become a numerical certificate. Carry C forward, no resetting. For varying viscosity νε=ν+εμ, use ν_min>0 in K and add h |μ|sup||Δw|| to the right of the C condition, obtained by retaining ε² μΔw as the actual forcing in the exact remainder and evolving with νε. No viscosity rescaling shortcut.

For material positions Xε=X+εη+ζ, η′=w(X)+G(X)η, exact
ζ′=G(X)ζ+z(Xε)+ε[w(Xε)−w(X)]
 +[u(Xε)−u(X)−G(X)(Xε−X)].
If D=sup|η|, L₀=sup||∇u||, L₁=sup||∇w||, L₂=sup||∇²u|| in the locally verified strip, and |ζ|≤C_X ε² (trial barrier), then the non-linear remaining rate after Gζ is bounded by ε²[C+L₁(D+C_X ε₀)+(L₂/2)(D+C_X ε₀)²]. Thus a short slab with
C_X>e^{h L₀}[C_{X,a}+h(C+L₁(D+C_X ε₀)+(L₂/2)(D+C_X ε₀)²)]
verifies actual pair remainder; analogous Y. For the concrete half-angle shift φ=2atan ε, η(0)=2e₂ and |ζ(0)|≤(2/3)|ε|³, so C_{X,0}=2 ε₀/3 is valid; for fixed labels C_{X,0}=0. Exact inherited phase position errors remain in any numerical implementation.

At an actually validated local high-norm tube (e.g. Fourier moment m≥7 or positive analytic radius), with pair separation and positive endpoint speed lower bounds, the complete raw pressure-curvature functional mathcal F(u,X,Y)=f″ is smooth. This follows directly by full projected u_t,u_tt polynomial and Poisson p,p_t,p_tt, point evaluation and exact products of their material jets, and the smooth h on positive speed balls. Its first and second Fréchet derivatives can be bounded by interval automatic differentiation of these same complete expressions using the local moment/position bounds. If L_F and K_F are actual local bounds for ||Dmathcal F|| and ||D²mathcal F||, Taylor on the Banach-space state and pair gives
|f″_ε−f″_0−ε Dmathcal F[w,η_X,η_Y]|
≤ ε² {L_F(C+C_X+C_Y)+(K_F/2)[W+D_X+D_Y+ε₀(C+C_X+C_Y)]²}.
The coefficients are explicit conditional local bounds; we do not assert uniformity to a potential singular time or a certified true tube at .588. At zero speed the full higher differentiability of the soft h must be considered separately, not silently assumed. At the current positive-speed axial base the formula is well-defined. No finite differences or global error resetting.

## Exact independent base and tangent verification

Independent rational Fourier JS replay of full u_t,u_tt and p,p_t,p_tt, all modes, yields:
f(0)=533/72,
f′(0)=387844622237/8482320000,
f″(0)=179537297832687450053/834265860120000000≈215.20393727589783.
Counts u,u_t,u_tt = 20,92,308 and p,p_t,p_tt = 80,250,628. These exact values lie inside the full nonaxial Python outward interval computations, with interval widths 1.29e−34,1.231e−33,8.822e−33 respectively. Neither code estimates time derivatives by finite differences.

Independent exact rational tangent evaluation using doubly-even Fourier projection (the reflection theorem above) and full linearized pressure/velocity jets, rather than the full nonaxial interval dual method, gives
- mixed-xy and mixed-xz: dε f″(0)=−49396485281538440951497/260290948357440000000≈−189.7741185133552;
- mixed-2xy: 310875713006842967631275204089/9990902408990629286160000000≈31.115879255020214;
- mixed-yz and odd-y-cos-x: exactly zero.
All five exact fractions lie within the independently computed full nonaxial interval tangents. Mixed-xy-with-pair tangent equals mixed-xy since the label shift derivative is odd. This independently checks the map's linear sensitivity; it does not assert second-order curvature remains bounded in a large neighborhood.

## Actual finite panel result

All ten direction lanes succeeded (60 true real solenoidal initial fields and actual pair labels, each ±10⁻²,±10⁻⁴,±10⁻⁶). Every row has H>0 and raw f″>0. Relative to axial base, 18 strictly increase and 42 strictly decrease f″. No curvature sign reversal in this panel. Rotation contribution is strictly negative in 54 and encloses zero in 6; this finite observation is **not** a universal rotation sign. Parameter tangent signs: six zero, one positive, three negative. All reflection-odd ±eps symmetry checks and independent central pressure reconstruction passed.

Exact interval ranking of the finite quotient (not a numerical derivative) identifies unique largest |Δf″|/|ε| for mixed-xy wave + paired transverse label shift ε=.01: f″≈212.7364197389934, signed change/|ε|≈−246.75175369044555, angular contribution≈−.02695439228797. Wave-only xy/xz at ε=.01 gives quotient≈−192.29279726175. Pair-only ε=.01 gives f″≈214.67608953819084, ratio≈−52.78477377070 per angular half-angle parameter. This quotient is not per velocity amplitude for pair-only or mixed joint perturbations. Pure odd-y cos-x gives Δf″≈−.02920432138 at ε=.01, and −2.92036999074e−10 at ε=10⁻⁶, consistent with exact vanishing first variation. Odd-y sin-y instead gives positive Δf″≈+.00852727518 at .01 despite negative rotation. The complete finite panel ranking of |f″(ε)−f″(0)−ε ∂ε f″(0)|/ε² has strict maximum in mixed-xy-with-pair, ε=.01, outward interval approximately [5697.763517709034,5697.763517709035]. This is a true finite-point remainder, not a uniform bound of the whole nonlinear neighborhood.

All finite quantities have outward rational intervals in artifacts; the decimal previews are for interpretation only. Native CORE queries act only on this frozen panel. This audit strengthens the local robustness methodology while proving neither that angular response must be negative nor that f″ stays bounded near the actual late turn.

## Native CORE replay
Run 51843668197 completed SUCCESS, all ten panel lanes and selector job160281245828. Native 6/6 without CDCL fallback (four SAT independently reconstructed actual models, two finite root_conflict DRUP UNSAT): 18 qualifying curvature increases, 42 decreases, 54 certified negative rotational-curvature rows, 32 with nonzero angular motion and |change|/|ε|>1. No curvature sign flip among the 60 interval-certified rows. No strictly-positive *certified* rotation row; the six zero-enclosing intervals are retained as inconclusive unless an independent exact symmetry applies, so that finite selector UNSAT does not prove a universal or even unconditional nonpositive rotation sign.
