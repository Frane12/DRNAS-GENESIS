# Full two-point pressure covariance dynamics and exact longitudinal cubic cancellation
25 Dec 2026. Unforced smooth incompressible 3D NS on R^3 (or periodic smooth field). No restriction to an axis is required for the identity below. No use of D3. This is a joint signed identity, not proof of uniform R_rem closure.

## Actual moving straight chord (not falsely material in the interior)
Material endpoints x(t), y(t), r=x−y, ρ=|r|>0, n=r/ρ, d=u(x)−u(y), q=n·d, b=−q/ρ, n′=(d−qn)/ρ. Parametrize z(θ)=y+θr, 0≤θ≤1, average ⟨f⟩=∫_0^1 f(z(θ),n,t)dθ. Chord interpolation velocity u_l=(1−θ)u(y)+θu(x), mismatch w=u_l−u(z). Define s=n^T G n, G=∇u, so ⟨s⟩=q/ρ=−b. w·n vanishes at both endpoints; ∂_n(w·n)=⟨s⟩−s along the chord. Exact integration by parts:
⟨(w·n)∂_n f⟩=Cov(s,f).
Let ℰf=(∂t+u·∇)f at fixed n + n′·∂_n(direction-variable)f + w_perp·∇_perp f. Then (⟨f⟩)′=⟨ℰf⟩+Cov(s,f). All slip and orientation retained; no division by transverse speed. Product rule holds for ℰ. No artificial material interior of a general straight segment.

## Full pressure and trace identity
G=S+Ω, symmetric S, skew Ω; ω=curl u; t=P_perp S n, T=P_perp S P_perp+(s/2)P_perp. Poisson q_p=tr G²=3s²/2+2|t|²+|T|²−|ω|²/2, K=∇²p, k=n^T K^0 n, K_nn=k−q_p/3. From D_t G=−G²−K+νΔG,
ℰs=−s²/2−k+B,
B=−|t|²/3+|Ωn|²+|T|²/3−|ω|²/6+ν n^TΔG n+2n′·t+w_perp·∇_perp s.
This coefficient uses the exact three-dimensional trace, not a local pressure model.
For ℒ=(∇²−IΔ/3)(−Δ)^−1, K^0=ℒ q_p,
D_t K^0=ℒ[−2tr G³−2S:K+2νtr(GΔG)]+[u·∇,ℒ]q_p.
Consequently ℰk=n^T D_t K^0 n+2n′^T K^0 n+w_perp·∇_perp k. Pressure is sourced by the WHOLE field, not by axial restriction of q_p. On actual reflection invariant axis w_perp=n′=0, Ω=0, B=h²/6+νΔs with h=G22−G33.

## Exact joint central moments
m=⟨s⟩=−b, a=⟨k⟩, V=Var(s), C=Cov(s,k), V_k=Var(k), μ21=⟨(s−m)²(k−a)⟩.
From the exact moving average:
V′=2Cov(s,ℰs)+⟨(s−m)^3⟩
   =2bV−2C+2Cov(s,B).
Indeed Cov(s,s²)=−2bV+⟨(s−m)^3⟩, so the complete third central moment cancels for every two-point chord in full 3D, not just axial. No signed term discarded.
a′=⟨ℰk⟩+C.
The longitudinal net derivative (a−V/2)′=⟨ℰk⟩+2C−bV−Cov(s,B).
If a physical remainder includes further transverse negative/storage terms, their ACTUAL derivatives are still required; this formula is for the longitudinal variance and pressure mean and is not the whole arbitrary pair R_rem.
Pressure covariance:
C′=Cov(k,ℰs)+Cov(s,ℰk)+μ21
  = bC − V_k + μ21/2 + Cov(k,B)+Cov(s,ℰk).
Thus physical pressure variance produces a compulsory negative term IN THE COVARIANCE EQUATION; this is not viscosity, not a new independent energy expenditure. Amplitude correlation, nonlocal Poisson evolution, rotation and slip carry their actual signs.
Exact square before estimates:
−V_k+μ21/2=−Var(k−(s−m)²/4)+Var((s−m)²)/16.
The positive fourth central moment and pressure source remain. This is not a universal negative covariance law. Cauchy gives V_k≥C²/V for V>0, but replacing the coupled signed term with a scalar inequality alone does not close the remainder; when V=0, C=0 without dividing by V.

## True history and critical weighting
Exactly (ρC)′=ρ[−V_k+μ21/2+Cov(k,B)+Cov(s,ℰk)] and (ρ²V)′=2ρ²[−C+Cov(s,B)]; the explicit bC and bV terms are removed by product differentiation, not by a physical loss. For any differentiable signed multiplier Λ on an actual smooth finite time interval,
∫ Λ C dt=−[Λ V]/2+∫(Λ′/2+bΛ)V dt+∫Λ Cov(s,B)dt.
Equivalently use Λ/ρ² with the second exact telescope; retain every endpoint and Stieltjes boundary contribution for moving weights. This links pressure-covariance episodes to actual strain variance history, including incomplete cycles. The pressure covariance itself consumes no extra D3. If one multiplies by a critical amplitude/radius factor, its derivative must stay in the SAME account. The terms involving ℰk and B, and possibly singular-weight endpoint, have no known uniform unweighted upper bound from the already demonstrated finite energy budgets. In particular do not assume future fall of C, of the fourth moment, or of pressure-variance source. The term −V_k cannot be claimed as a bound on all these terms without proving the actual joint estimate. The previously unclosed R_rem stays unclosed.

## Audit
512 seeded rational test cases, 7120 exact assertions: arbitrary tracefree rational G, actual skew/symmetric/trace identities, arbitrary perpendicular n′ and slip, complete material derivative identities and independent central moment differentiation. No numeric approximation or continuum global conclusion from the panel. This validates algebra, not existence of prescribed pressure tangent for arbitrary chosen samples. Independent actual original NEMESIS three-state p_t audit and 1536 rational axial checks archived in 4b2620753730b51bb194fe1ab1a1d5a0f784ad60. All 7 exact CORE positive a,a′ and Xi′ samples independently reconstructed in 60cd97d437e2fcc193f54515ec6d194555827d75 (compact Q′ cancellation max 4.89e−13). New actual trajectory matrix 51832109799 (six remaining witnesses, 18 lanes), strongest separate 51831667450, no reset, actual checkpoint and spectral/time controls. The original signed covariance C is included in trajectory data; full tangent C′ needs reconstruction on saved fields before assigning a continuum time-sign interval. Frozen raw pressure forecast .5883 unchanged.
