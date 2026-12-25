# Signed exact net-Hessian spectral lifecycle: gap-safe matrix calculus, gradient covariance and actual near-boundary sector
25 Dec 2026. **Exact signed evolution of the actual full-h K0 net Hessian and actual gradients, including smooth negative-projector regularization, and a new sufficient actual near-boundary source selector.** No proof that the full residual is cumulatively finite. Keep original matching half-square ownership and 3/4 D3; no separate spectral diffusion reserve.

## 1. Diagnostic regularization of actual physical fields
Use original actual pair U=u(X+y/2),V=u(X−y/2), y=rho n,d=U−V,q=n·d, d_perp=d−qn, pair material D2=∂t+((U+V)/2)·∇X+d·∇y, L=D2−nu Delta_X. Actual u,p solve full unforced NS, pressure Poisson −Delta p=∂i∂j(u_i u_j). Diagnostic regularization h_e(u)=sqrt(|u|²+e²)u with e>0 (not a modified NS), endpoint speed r_e,s_e and w_e=(r_e+s_e)/2; Dh_e eigenvalues between r_e and 2r_e. Hence actual normalized geometry matrices defined via S= sym(K(Dh_U+Dh_V)/2)≥w_e K/2 and previous exact H6=G−Q/2 coupled relative/common Hessian formulas with diagnostic h_e, actual endpoints. Set M_e=H6,e/w_e symmetric. At e=0 nonzero speeds these agree with original h, not an extra allocated square; at zero velocity use original a.e. or regularized limits. All claims below exact first for e>0 and smooth finite strips, with limits only as specified.

Geometry is a true function of U,V,n; no independently prescribed eigenvectors. Because LU=−g_U,LV=−g_V (g=grad p), Ln=D2n=d_perp/rho and ∇X n=0, ordinary chain rule:
L M_e=−D_U M_e[g_U]−D_V M_e[g_V]+D_n M_e[d_perp/rho]
       −nu Σ_i D²_(U,V)M_e[(a_i,b_i),(a_i,b_i)].
Here a_i=∂Xi U,b_i=∂Xi V, and M includes all w_e derivative terms and S inverse derivatives. No division by eigenvalue gap, no frozen geometry. L w_e=−(N_U·g_U+N_V·g_V)/2−nu[(|G_U|²−|∇r_e|²)/r_e+(|G_V|²−|∇s_e|²)/s_e]/2 where N_U=U/r_e,N_V=V/s_e. These are actual diagnostic weight derivatives, not a new physical damping assumption.

## 2. Actual gradient covariance evolves with full material matrices
For each coordinate i, B_i=a_i−b_i,m_i=(a_i+b_i)/2, z_i=(B_i,m_i) in R⁶, Gram R=Σ_i z_i z_i^T≥0 (this R is gradient covariance, not radius/record). For G_U=grad u at U endpoint, K_U=Hess p there, actual material derivative of gradient:
L a_i=−G_U a_i−K_U e_i, L b_i=−G_V b_i−K_V e_i.
Thus L z_i=T_i where relative component =−G_U a_i+G_V b_i−(K_U−K_V)e_i and mean component =−[G_U a_i+G_V b_i+(K_U+K_V)e_i]/2. Preserve full strain, rotation, pressure Hessian. Then
L R=Σ_i(T_i z_i^T+z_i T_i^T)−2nu Σ_{i,j} (∂Xj z_i)(∂Xj z_i)^T.
Physical exact net Hessian summed over directions is w tr(M R), and actual positive/negative spectral contractions are P=w tr(M_+ R)≥0, N=w tr(M_- R)≥0, with M=M_+−M_-; signed net H=P−N. No substitution by worst global eigenvalue necessary.

## 3. Spectral regularization without eigenvalue-gap divisions
For symmetric M and δ>0, f_δ(x)=(sqrt(x²+δ²)−x)/2, g_δ(x)=f_δ(x)+x. Both nonnegative smooth, converge to x_- and x_+. Weighted negative projector approximation p_δ(x)=−f_δ'(x)=(1−x/sqrt(x²+δ²))/2 tends to 1 on strictly negative, 0 positive, 1/2 zero; if strictly-negative projector desired use smooth ψ(x/δ) equal1 for x≤−δ,0 x≥0, limit zero at zero. Neither projection derivative is claimed uniformly bounded as δ→0 at genuine crossings. The weighted negative *matrix* f_δ has |f_δ′|≤1 and f_δ″≤1/(2δ); smooth functional calculus avoids eigenvector tracking. For spectral decomposition M=Σ_α λ_α P_α (projectors onto entire distinct eigenspaces),
Df(M)[V]=Σ_αβ f^[1](λ_α,λ_β) P_α V P_β,
D²f(M)[V,W]=Σ_αβγ f^[2](λ_α,λ_β,λ_γ)[P_α V P_β W P_γ+P_α W P_β V P_γ].
Here f^[1](x,y)=∫₀¹ f′((1−s)x+sy) ds; f^[2] is integral of f″ over the 2-simplex of barycentric combinations (area 1/2 convention), continuously defined at every coincident eigenvalue. No quotient by gap or derivative of chosen eigenvector. Same formulas for smooth p_δ and g_δ, including at multiple eigenvalues. Schur directions and full relative/common gradient contractions retained by R. Exact
L f(M)=Df(M)[LM]−nu Σ_j D²f(M)[∂Xj M,∂Xj M].
This is matrix chain rule with actual diffusion, not simply scalar f″ times gradient squares.

## 4. Full signed material stock laws and moving boundaries
Write E_f=tr(f(M_e)R). Product gives exact
L E_f=tr(Df(M_e)[L M_e] R)+tr(f(M_e) L R)
 −nu Σ_j tr(D²f(M_e)[∂Xj M_e,∂Xj M_e] R)
 −2nu Σ_j tr(Df(M_e)[∂Xj M_e] ∂Xj R).
Thus actual weighted P_δ=w_e E_g, N_δ=w_e E_f satisfy
L(w_e E_f)=w_e L E_f+E_f L w_e−2nu Σ_j (∂Xj w_e)(∂Xj E_f),
and same for g. In tr(f L R), genuine tensor-gradient term −2nu Σ⟨∂z_i,f(M_e)∂z_i⟩ nonpositive because f PSD; actual gradient production and Hessian terms signed. But matrix curvature and product cross terms above have no common required sign.

For nonnegative radial shell kernel k(t,rho), independent X, pair material divergence free, exact spatial integral
d/dt ∫ k w_e E_f = ∫k L(w_e E_f)+∫(k_t+q∂rho k) w_e E_f
on smooth strips. Moving adaptive/record radial selectors included in k_t. If one also differentiates an actual active amplitude/gradient/eigenspace selector θ, use smooth approximation, adding (w_e E_f)Lθ−2nu∇θ·∇(w_e E_f), with θ times all prior terms. For spectral or gradient masks their time/space derivative is not zero; moving level flux and possible weak interface measures kept. Previous source partitions did not differentiate masks; introducing a new stock cannot hide these terms. Orientation Dn already in LM. Boundary at spatial infinity handled by smooth cutoffs; no tail uniformity near possible singular horizon assumed.

Exact signed cancellation before estimates: g_δ−f_δ=x, Dg−Df identity, D²g−D²f=0. Thus P_δ−N_δ=w_e tr(M_e R) exactly; all spectral curvature and artificial projection crossing terms from these matched stocks cancel in the difference. Their remaining actual signed evolution is the direct product law of M_e,R,w_e, with full physical sources. This is not a new positive square, and cannot use P_δ or its artificial derivative independently as dissipation while already retaining the actual signed H. Positive/negative regularization limit on a fixed smooth strip follows by bounds |f_δ−x_-|≤δ/2 and finite actual gradient integrals there. No uniform bound through potential singular horizon follows from this compact-strip convergence.

## 5. Exact obstruction to treating spectral diffusion as scalar convex dissipation
Purely algebraic (not an asserted NS geometry trajectory), take M=diag(−1,1), V=[[1,1/2],[1/2,1]], f(x)=x_-. Eigenvalues remain separated from zero for all sufficiently small parameter t in M+tV. Exact second divided differences mixed ±1 equal1/4, all same-eigenvalue triples zero. Hence
D²f(M)[V,V]=[[1/8,1/2],[1/2,1/8]].
For actual-type rank-one positive Gram R=zz^T, z=(1,−1), tr(D²f R)=−3/4. Thus scalar convex negative part does NOT guarantee nonnegative matrix Hessian under contraction by arbitrary positive Gram; even away from crossings. This counterexample rules out a generic functional-calculus sign trick, not a specific NS initial-data counterexample. To prove favorable sign for actual M_e,R would require their specific coupled dynamics, not scalar convexity. At crossings second divided differences of f_δ can be O(δ^-1); no uniform dominance by known energy/weighted palinstrophy proved. Since positive and negative spectral parts share the same matrix curvature term, their exact cancellation in the physical signed difference is valid even when individual terms problematic. No independent negative-action or positive-variation estimate established.

## 6. Genuine actual disjoint near-spectral-boundary selector using unused positive Hnet
This part uses original unregularized actual M and R in the exact source identity, not differentiated spectral stock. Let physical sumG=sum_i G_i, sumQ=sum_i Q_i. Then sumG=sumQ/2+P−N exactly. On still-unpaid ORIGINAL full-h source coefficient after all older radial/weak/velocity/relative/clipped/partner and exact positive-Hessian cone allocations, take only fresh actual subset where
**N≤eta P+T_j Σ_i(|a_i|²+|b_i|²), 0≤eta<1 fixed**,
with r_j>R_nu and T_j=(R_nu/r_j)^delta0(1+a/Z) as previously, or Tlog=(1+a/Z)/(1+N_nu) using finite actual outer shell count. Use exclusive additional selector; never spend matching half of Q already used elsewhere. On this actual subset:
sumG≥sumQ/2+(1−eta)P−T_j Σ_i(|a_i|²+|b_i|²).
Thus retain actual half matching common Q AND remaining positive Hnet fraction, charge only ordinary kinetic gradient clock. Fixed annular kernel mass bounded, so total selected cost ≤C Σ_j T_j Z ≤C(Z+a), with either geometric or logarithmic shell profile. Time integral uniformly finite over all prefixes. No extra D3. This is sufficient source selection, not assumed universal or forced to recover.

Explicit geometry-only sufficient condition: w||M_-||≤T_j/2 (constant factor accounts trR=Σ(|B|²+|m|²)≤2Σ(|a|²+|b|²)). This covers actual near-PSD but possibly indefinite normalized matrices, all gradients. Actual gradient alignment can enlarge it: let lambda_- =||M_-||, lambda_+ smallest strictly positive eigenvalue (0 if none), P_- and P_+ exact measurable strict sign projectors. If
w lambda_- tr(P_- R) ≤ eta w lambda_+ tr(P_+ R)+ (T_j/2)tr R,
then desired inequality follows. Undivided through zero eigenvalues, no forced alignment. In a compact nondegenerate endpoint geometry path from strict positive H6 (previous cone) to real negative H6 (previous explicit large-chord witness), continuity ensures normalized negative eigenvalue may be arbitrarily small and nonzero near first transition (generic algebraic distinction from exact PSD selection). This does not claim the actual still-unpaid mask is nonempty at every time or that any chosen trajectory enters it. All older allocation masks excluded in full. No spectral-mask derivative because partition of source, not a new stock.

## 7. Exact unresolved cumulative obligation
On remaining actual adverse complement N>eta P+T_j actual gradient density, neither above spectral evolution nor its exact signed difference gives a uniform bound of signed prefix ∫(N−P); in particular near/strong negative eigenvalue and real gradient alignment may coevolve with adverse pressure. Positive spectral action can offset part exactly but cannot be assumed sufficient. The generic negative diffusion example and actual negative Hessian R³ witness prevent pointwise universal sign shortcuts. One may use the complete pressure/strain/viscosity material equations and exact selectors above to test physical lifecycles; no proof that every loss of favorable geometry is recovered. Keep 3/4 D3, no repeated Q or spectral dissipative square. Global regularity remains open.

**Cross-branch ownership clarification:** section 6 is exactly the same signed near-boundary selector as the independent root-branch allocation N≤P/2+tau actual-gradient² (eta=1/2), including operator/gradient orientation sufficient masks. Use one version on the same actual source coefficient, NEVER add them as two closure receipts. The spectral material calculus and generic matrix curvature counterexample in sections 1–5 are independent analytic results, not an additional dissipation debit.
