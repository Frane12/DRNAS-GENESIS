# Prospective prediction validation: actual raw-pressure event tangent and honest certified time bracket
25 December 2026. **Exact signed event derivative and rigorous conditional certificate, not a certificate of any observed numerical turn.** This note uses only the already frozen forecasts at fe7260fa8dbe4b94115bbd0ec99768acafdce6ed and e9f8a1db4132943c3740737fce949be1b201bd26. No later continuation outcome was read or used in the audit. No alteration to either frozen forecast. No new dissipation, ¾D₃ untouched, R_rem open.

## 1. Identify the event precisely

For the actual tracked pair X,Y of an unforced incompressible solution, let U=u(X), V=u(Y), r=X−Y, ρ=|r|>0, n=r/ρ, d=U−V, q=n·d, b=−q/ρ. Fixed soft cap W>0, h(u)=m(|u|)u, m(s)=s²/(s+W). Set e=h(U)−h(V), L=¼I+3nnᵀ, B=e·Ld, S=ρ⁻³B. For actual pressure accelerations a_X^p=−∇p(X), a_Y^p=−∇p(Y), set
A_p=Dh(U)a_X^p−Dh(V)a_Y^p, F_p=a_X^p−a_Y^p.
The **raw pressure source** in the frozen forecast is f=B_p=A_p·Ld+e·LF_p. It is not the longitudinal force F_p·n, the critical stock rate S′, the enstrophy H, or H′. The true pressure contribution to S′ is ρ⁻³f, with identical zeros and sign at every noncoincident pair. The angular derivative of L and radial derivative of ρ belong in the full signed S′ separately, not inside f or paid twice.

On the exact axial positive-speed configuration, q=U−V<0 denotes scalar components; L along n is k_A=13/4 and h_s(v)=v³/(v+W). The formula reduces exactly to
B_p=k_A[(h_s′(U)a_X^p−h_s′(V)a_Y^p)q+(h_s(U)−h_s(V))(a_X^p−a_Y^p)].
It permits longitudinal braking (F_p>0, hence b′_p=−F_p/ρ<0) and positive critical pressure simultaneously by common-amplitude work. This is precisely the difference between the two transitions observed in the earlier axial regime; the event that the raw pressure changes sign does not imply the total critical stock rate changes sign.

## 2. Full tangent with material pair positions, no imposed axis after perturbation

Let θ parameterize a C¹ family of admissible initial data, viscosity ν(θ)>0 and initial pair labels. On a *common* smooth time strip, differentiate actual NS:
w_t+(u·∇)w+(w·∇)u=−∇π+νΔw+ν_θ Δu, div w=0,
−Δπ=∂ᵢ∂ⱼ(wᵢuⱼ+uᵢwⱼ).
For η_X=∂θX, η_Y=∂θY:
η_X′=w(X)+∇u(X)η_X, analogous Y. Thus δU=w(X)+G(X)η_X, δa_X^p=−∇π(X)−K(X)η_X, K=∇²p, and
δn=(I−nnᵀ)(η_X−η_Y)/ρ, δL=3(δn nᵀ+n δnᵀ).
These formulas also treat symmetry-breaking parameter variations; no axial reduction is imposed on the perturbed fields. Pressure tangent is full Poisson, not a passively transported Hessian, and includes the actual pair displacement. For fixed W,
δd=δU−δV, δe=Dh(U)δU−Dh(V)δV, δF_p=δa_X^p−δa_Y^p,
δA_p=D²h(U)[δU,a_X^p]+Dh(U)δa_X^p−(Y term).
Then the exact six-term signed derivative is
δf=δA_p·Ld+A_p·δL d+A_p·Lδd+δe·LF_p+e·δL F_p+e·LδF_p.
Here h is C³ for fixed W>0 (at zero, derivatives through order 3 extend from the r²u polynomial leading term); on v≠0, with q_z=v·z/|v|,
Dh(v)z=m z+m′q_z v,
D²h(v)[z,a]=m′(q_z a+q_a z)+[m″q_z q_a+m′(z·a−q_z q_a)/|v|]v,
m′=1−W²/(r+W)², m″=2W²/(r+W)³.
Use the continuous extensions at zero. If W is an actual varying diagnostic parameter, add its derivative through h, Dh and D²h. The frozen raw-pressure forecast used fixed W.

This applies without artificial reset of w or η; the full history, including initial perturbation direction, is carried into the event. In an implementation one can instead use the adjoint of the augmented (u,X,Y) tangent for many initial directions, but the terminal derivative must be this actual f and include its Poisson term.

## 3. Exact time derivative and signed curvature for certification

For time differentiation in the six-term rule, use U′=a_X=−∇p(X)+νΔu(X), n′=(d−qn)/ρ, and
(a_X^p)′=−∇p_t(X)−K(X)U.
Pressure p_t is determined by the actual u_t via differentiated Poisson. With smooth full flow,
(a_X^p)″=−∇p_{tt}(X)−2∇²p_t(X)U−∇³p(X)[U,U]−K(X)a_X.
Also n″=(F−q′n−2qn′)/ρ, F=a_X−a_Y, q′=n′·d+n·F; L″=3(n″nᵀ+2n′n′ᵀ+n n″ᵀ). The endpoint total material acceleration derivative U″=(a_X^p)′+ν[Δu_t(X)+(U·∇)Δu(X)]. For A_X=Dh(U)a_X^p,
A_X″=D³h(U)[U′,U′,a_X^p]+D²h(U)[U″,a_X^p]+2D²h(U)[U′,(a_X^p)′]+Dh(U)(a_X^p)″.
Also e″ is difference of D²h(U)[U′,U′]+Dh(U)U″ at endpoints. The exact f″ is the sum of two triple-product derivatives:
(A·Ld)″=A″·Ld+A·L″d+A·Ld″+2A′·L′d+2A′·Ld′+2A·L′d′,
(e·LF)″ given by the same pattern. The full Poisson time jets are
−Δp_t=∂ᵢ∂ⱼ(u_{t,i}u_j+u_i u_{t,j}),
−Δp_{tt}=∂ᵢ∂ⱼ(u_{tt,i}u_j+2u_{t,i}u_{t,j}+u_i u_{tt,j}),
u_t=−ℙ(u·∇u)+νΔu, u_{tt}=−ℙ(u_t·∇u+u·∇u_t)+νΔu_t.
No pressure sign, angular sign, or curvature sign is imposed.

On a genuinely verified smooth strip with sufficiently high Sobolev bound (e.g. H^9 for the stated jets), a positive lower bound for pair separation, and fixed cap, these display computable finite upper bounds for |f″| through Sobolev product estimates, bounded Leray/Riesz multipliers, and point evaluation. The pointwise continuity of h derivatives through zero is useful. But a certificate must *actually supply* these norm/interval and pair-separation bounds; numerical convergence alone does not provide them. We do not assert uniformity as the strip approaches a possible singularity. For raw pressure and total critical S′ the curvature observables and required terms differ; for the latter use the entire signed rate including radial and angular terms and their derivatives.

## 4. Event sensitivity and transversality

If f(T(θ),θ)=0 is an isolated simple root of a common smooth family and f_t(T,θ)≠0, then
dT/dθ=−δf(T,θ)/f_t(T,θ).
The pressure contribution to S′ is ρ⁻³f; multiplication by this strictly positive factor produces the *same* root derivative, since derivatives of the factor multiply f=0. Similarly a smooth normalization by positive signed-source amplitude preserves sensitivity *at the root* only when denominator does not vanish. Degenerate cases such as f_t=0, no event, multiple events or near-zero normalizer do not have a guaranteed differentiable event time. No theorem that a simple root must occur follows from the implicit-function theorem; even if it occurs, calling it the first positive-to-negative crossing requires positivity (or the chosen no-earlier-event condition) on its entire earlier prefix, not merely two accepted samples. A certified transverse descending bracket with f_t≤−m<0 on that bracket gives uniqueness there and conditioning 1/m. Small |f_t| is intrinsically ill-conditioned; do not hide it with normalization.

## 5. A posteriori signed continuum event enclosure

Suppose a validated approximation yields rigorous intervals f(t_i)∈[f̃_i−ε_i,f̃_i+ε_i] on a common resolved smooth strip, **including** pressure, interpolation/continuum error, actual endpoint displacement, and any diagnostic cutoff. If f̃(a)−ε_a>0 and f̃(b)+ε_b<0 then continuity proves at least one downward sign change in [a,b]. If also f_t≤−m<0 on the whole bracket, it is unique and transverse. For any approximate time t̂ within that true bracket with residual ≤r=|f̃(t̂)|+ε(t̂), the mean value theorem gives |T−t̂|≤r/m. Intersect this with [a,b]. Only report decimal k if the entire enclosing interval fits into one rounding bin of width 10^{-k}; not merely if the bracket width is smaller than the decimal unit. If f_t is not signed on a bracket, the two endpoint signs do not certify uniqueness, and a sampled sign crossing is still only a sampled crossing.

One way to obtain actual ε_i from a validated velocity error e_u=||u−ũ||_{H^s}, s>7/2, plus validated position errors e_X,e_Y:
- ||u−ũ||∞≤C_s e_u and
  e_X(t)≤e_X(a)e^{∫L}+∫_a^t e^{∫_s^t L}C_s e_u(s)ds, L=||∇ũ||∞, analogous Y (from the actual material ODE, no reset).
- Since p=RᵢRⱼ(uᵢuⱼ) with appropriate sign convention, the multiplier estimate and H^s algebra produce ||∇p−∇p(ũ)||_{H^{s−1}}≤C_s (||u||_{H^s}+||ũ||_{H^s}) e_u. Any independently used projected/masked pressure must also be compared with p(ũ); the masking error is not automatically zero.
- δ endpoint velocity ≤C_s e_u+||∇ũ||∞ e_X, δ pressure acceleration ≤C_s||∇p−∇p(ũ)||_{H^{s−1}}+||∇²p(ũ)||∞e_X (plus actual pressure reconstruction error).
- On certified separation ≥ρ_*>0 for both actual and approximate pairs, ||n−ñ||≤2(e_X+e_Y)/ρ_* and ||L−L̃||≤6||n−ñ||. For actual/approx bounded endpoint balls, let L₁,L₂ be bounds for Dh,D²h there (from the validated local norm, not assumed global boundedness). Then E_d≤E_U+E_V, E_e≤L₁(E_U+E_V), E_F≤E_aX+E_aY, E_A≤L₁(E_aX+E_aY)+L₂ A_* (E_U+E_V) where A_* bounds the endpoint pressure accelerations used in the telescoped product difference.
- For f=A·Ld+e·LF, use product telescoping, so
  |f−f̃|≤E_A L_* d_*+A_*^{(stock)} E_L d_*+A_*^{(stock)} L_*E_d+E_e L_*F_*+e_*E_L F_*+e_*L_*E_F,
  all starred norms bounding both actual and approximate factors, L_*=13/4.
This is a finite computable recipe *if* the underlying validated numerical error exists, not a claim that prior N/dt agreement has yielded e_u or e_X. Preserve all known numerical errors separately, including solver tangent residuals.

## 6. Strong prospective secant enclosure, prior data only

Choose fixed sample times t₀−d,t₀ with d>0 independently of unseen outcomes. Let L(h)=f̃₀+h(f̃₀−f̃₋)/d. If |f″|≤M has been rigorously verified over the whole interval [t₀−d,t₀+h] and errors at both old data points are ε₀, ε₋, then exact interpolation remainder and signed endpoint perturbation give
|f(t₀+h)−L(h)|≤M h(h+d)/2 +(1+h/d)ε₀+(h/d)ε₋, h≥0.
For the derivative, using the exact secant as the average of f′ on the past interval,
|f′(t₀+h)−(f̃₀−f̃₋)/d|≤M(h+d/2)+(ε₀+ε₋)/d.
These inequalities are sharp for quadratic f with suitably aligned endpoint errors. They certify existence, uniqueness, and timing if the envelopes have opposite signs at desired future h_L,h_R and the derivative upper envelope stays strictly negative through the candidate descending bracket. Mere extrapolation using a digit-stable slope is not a bound of M, nor a proof the solution exists to that time. In the exact actual state one may instead use a single point with f′ from full tangent, and the same Taylor argument with Mh²/2. Keep the two prediction rules preregistered and distinct.

## 7. Frozen-window audit, entirely pre-outcome

Raw pressure event at original axial cutoff .55, d=.01, four independent pre-event histories: forecast point .58829508-.58829737 and practical window [.585,.592]. Using the published exact-decimal **numerical** values, the two endpoint secant estimates are +.37916036 to +.37948109 at .585 and −.42631908 to −.42612037 at .592. Even in the optimistic fictitious ε₀=ε₋=0 case, the two sign inequalities demand M<390.22012 for a common safe ceiling; the negative slope ceiling is ≈2448 rather than limiting. No such M or genuine continuum errors were provided at forecast time. Positive errors tighten this factor via the formula, rather than producing a confidence claim from grid agreement.

The independent expansion witness forecast is the distinct event f=S′: cutoff .62, d=.01, raw secant 6.028129481259432 with slope −43.832614812824616 predicts .75752612. For its frozen practical window [.752,.758] the corresponding numerical secants at endpoints are +.24222433 and −.02077136. Even with ε=0, the limiting ceiling is M<2.03401517 (on [.61,.758]), much tighter relative to the raw derivative scale; the slope ceiling is ≈306.52. Moreover the later *already frozen* .624125 secant .75192966 is just below the lower edge .752. The two rules were reported as practical forecasts, not rigorous brackets. There is no basis to claim one global feedback-time law from the two unrelated event functions, nor to shift either window from unseen data. These are allowable curvature thresholds, not measured curvature or actual proof of preturn sign. No continuation outcomes were disclosed to this audit.

## 8. Prospective execution protocol, no tuning by future outcomes

For every blind initial field, freeze the initial configuration identity, viscosity, actual particle labels and diagnostic definition (raw pressure B_p, Q/H, S′ etc.) and target direction before any future observations. State whether event is first crossing after cutoff or a designated reactivation; first crossing from t=0 demands verified no earlier event. Predeclare sample times or the accepted-data clock rule *without* looking at future outcomes, sign convention, error controls and secant rule. The current two frozen forecasts remain immutable. For a numerical forecast issue a point only when current physical sign is opposite to slope direction, slope not effectively zero relative to verified numerical uncertainty, and target lies in the predeclared horizon; label expressly empirical unless the certificate inequalities pass. If signs are ambiguous, all terms cancel to an undefined normalized margin, slope interval includes zero, or the horizon is not verified, record NO CERTIFICATE (and NO FORECAST for an ambiguous/degenerate directed slope). Do not manufacture a turn. In pilot use two distinct raw event types as above, record all no-forecast cases and compare their sensitivities only as dimensionful per-event sensitivities or after a declared scale, never conflate events.

For blinded evaluation use same-trajectory native continuation from accepted state without reset, independent spatial and dt controls. Report separately: contained true certified bracket (if exact continuum error available); empirical sampled bracket hit/partial overlap/miss; resolved observation through entire target interval without target event (window miss, not proof no future turn); and right-censored if resolution/time ends before evaluation. If multiple crossings, evaluate the preregistered designated crossing; do not choose a later favorable one post hoc. Updates with new accepted data are distinct timestamped forecasts, not revisions of old predictions. Freeze all scripts, hashes, cutoffs and result tables. No use of post-cutoff data in model fitting, no implicit guarantee of regularity, no forcing of preturn sign.

The exact algebra regression (2304 rational assertions) checks the general six-term pressure derivative against a dual-number derivative, axial scalar reduction, sharp secant bounds on quadratic fixtures, and simple-root sensitivity. The continuum certificate above is analytic and conditional on validated local error and derivative bounds. No new solver observation, no closure of R_rem.
