# CERTIFIED CAUSAL PROPAGATION — signed physical error and first adaptive carry
25 December 2026. Scope: periodic smooth seed of the prior certificate; not R³ regularity.

## Exact signed direction ledger
Let v be a solenoidal differentiable numerical center with full projected residual r = v_t + P(v·∇v) − νΔv, and choose its pressure by the full Poisson equation. Set e=u−v, G=∇v, S=sym G, p_e=p_u−p_v. On the common smooth interval,
D_u e = −G e − ∇p_e + νΔe − r,
−Δp_e = tr((G+∇e)^2−G²).
Hence (1/2)(||e||₂²)' = −∫eᵀSe − ν||∇e||₂² − ⟨e,r⟩ exactly. The pressure and both advective transports cancel globally, not individually in direction evolution. For E_e=||e||₂>0, z=e/E_e, g=−⟨z,Sz⟩, d=ν||∇z||₂², λ=E_e'/E_e,
E_e'=(g−d) E_e−⟨z,r⟩.
For every subinterval without zero error the exact integrating factor gives
E_e(b)=exp(∫_a^b(g−d))E_e(a)−∫_a^b exp(∫_s^b(g−d))⟨z(s),r(s)⟩ds.
At zero use the energy identity or an upper Dini estimate; the variation-of-constants upper bound extends by continuity on positive components. This uses actual sign and history, but is not a usable enclosure until g and d are enclosed; worst-direction pointwise replacement is not an identity.

Pointwise when |e|>0, n=e/|e| evolves by
D_u n=(I−nnᵀ)[−Gn+(νΔe−∇p_e−r)/|e|].
This is coupled with
D_u S=−sym(G²)−∇²p_v+νΔS+sym∇r+e·∇S.
For a simple eigenvalue s_i and unit eigenvector a_i, D_u s_i=a_iᵀ(D_u S)a_i, and a_j·D_u a_i=(a_jᵀ(D_u S)a_i)/(s_i−s_j), j≠i. At coincident eigenvalues use S itself, not singular eigenvector coordinates. D_u(n·a_i) follows the two displayed equations; neither pressure nor rotation has a fixed favorable sign. A gap estimate alone cannot prove reorientation.
The gap-free integrated orientation identity is
g' = −⟨z,(D_u S)z⟩ +2⟨Sz,Gz⟩ +2⟨Sz,∇p_e⟩/E_e −2ν⟨Sz,Δz⟩ +2⟨Sz,r⟩/E_e −2λg.
It follows by differentiating g and using incompressible transport; retain ν cross terms, pressure and rotation together. This does not spend the physical D₃ reserve.

## Computable directional correction, not a guess of actual direction
Approximate e by a full solenoidal g_c (e.g. linearized correction), and certify eta=||e−g_c||₂ from the corrected center v+g_c. Its exact full residual is r_c + P(g_c·∇g_c) where r_c=(g_c)_t+P(v·∇g_c+g_c·∇v)−νΔg_c+r. No omitted quadratic outputs; corrected error initial bound is inherited, not reset. If ||g_c||>eta, z_c=g_c/||g_c|| and ||z−z_c||₂≤2eta/||g_c||=:δ. For B=P(−S+νΔ) restricted to solenoidal vectors, the quadratic form gives
g−d ≤ ⟨z_c,B z_c⟩ + 2δ||B z_c||₂ + δ² max(μ,0),
where μ is any verified upper form bound for B. This retains the actual central signed strain/diffusion balance and applies the worst direction only to the smaller uncertainty. At error zeros or failed direction enclosure remain with a conservative bound. This is a proved conditional enclosure procedure, not evidence that the actual seed is contracting.

## Higher derivative commutators and spectral block
For integer s>5/2, every ∂^α equation has exact integrated transport cancellation for (v+e)·∇∂^αe. Its signed strain term is −⟨∂^αe,S∂^αe⟩. Keep the sum of all [∂^α,(v+e)·∇]e and the lower Leibniz terms ∑_{β<α} binom(α,β)(∂^βe)·∇∂^{α−β}v, as well as ∂^αr. The exact sum is not their separate absolute values. In H^s the linear signed symmetric form is bounded by the actual linearized operator logarithmic norm, and nonlinear commutator is ≤ C_s||e||_s³ by Sobolev multiplication and divergence-free transport. With Fourier weights m_k=⟨k⟩^s, the advection's paired coefficient is proportional to (m_k²−m_q²)(q·v_p)/(m_k m_q), k=p+q, because p·v_p=0 and reality. Its absolute bound is C_s |p|(1+|p|)^s |v_p|: if |q|≤2|p| use weight ratio and otherwise the mean value bound on log m. Stretch term has same summable coefficient bound. Positive ν adds diagonal −ν|k|². For finite-support center, split the symmetric operator into low and high blocks; let low upper λ_L be verified by interval symmetric-matrix form, cross operator norm β (finite buffer), high ≤−δ_H where δ_H=νK²−C(v). Then its upper form is at most (λ_L−δ_H+sqrt((λ_L+δ_H)^2+4β²))/2. This rigorous bound permits signed low-block cancellation and actual high-mode diffusion. It may still be positive. Numerical evaluation not yet carried out. Thus no claim that computations on v alone rule out Zeno error growth or prove critical feedback.

## Actual full analytic propagation
Previous independent audit: 9cd2bda6a32bd4d2f4792b43ae226010482ba708 (144 exact checks). Same quadratic center v(t)=a0+t a1+t²a2, same analytic Fourier norm and full unprojected residual upper, same σ(t)=.1−18t. Use exact rational recurrence R_b=ceil_1e−12(exp_upper(30h)(R_a+∫_a^b residual_upper)), maximal integer microtime endpoint with increment ≤2e−8 and b≤.001. No error is set back to zero. The guard M+R≤18 and all gradient norms used by the prior certificate are individually verified. Nonnegative exp upper is via finite rational series plus geometric tail. This is a single exact solution throughout, not a succession of reinitialized approximate solutions. 62 accepted intervals, through .001; final σ=.082, final R=1.164755e−6. H>0 on all intervals and H′>0 through .000533. On last interval H roughly [0.2215773,0.2875678], H′ roughly [−21.5237,31.1807], so the latter sign is unresolved, not a physical event. Sign comparisons use exact rational lower bounds (all claimed positive lower bounds strictly >0). JSON previews are decimal only. Source residual and initial polynomial are the previously independently audited exact rational input. Since exp(30*.001)≈1.03045, cubic truncation residual rather than long time exponential amplification is presently dominant. Increasing polynomial order is a meaningful next step; splitting the same center without changing the model does not remove its defect.

## Status of physical feedback
Cumulative critical source R_rem is still open; error-feedback and physical energy-feedback are distinct identities. This local periodic certificate neither reaches .35772/.38119 nor establishes an event on arbitrary R³ data. The reserve ¾D₃ and all previous physical signed allocations remain unchanged.
