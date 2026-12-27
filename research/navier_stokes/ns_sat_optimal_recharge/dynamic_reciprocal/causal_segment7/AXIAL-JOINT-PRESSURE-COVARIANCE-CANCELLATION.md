# Axial signed joint pressure–deformation covariance cancellation
25 Dec 2026. Preserve 3/4 D3, no pointwise or cumulative universal brake assumed. This is a new exact cancellation in the derivative of the actual net axial source, not a proof of R_rem.

On a material segment invariant under axial reflections in full 3D unforced NS, the gradient is diagonal and vorticity is zero on the axis. Write s=G11, h=G22−G33, k=K^0_11, a=avg k, b=−avg s, V=Var(s), T=avg h², Q=V/2+T/6, v=νavgΔs. Full 3D pressure Poisson yields K11=k−s²/2−h²/6. Let C=Cov(s,k). Exact line average derivative is avg(D_t f)+Cov(s,f). In particular
V′=4bV−μ3−2Cov(s,K11)+2νCov(s,Δs),
T′=−2bT+3Cov(s,h²)−2avg h(K22−K33)+2νavg hΔh,
a′=avg D_t k+C,
where μ3=avg(s−avg s)^3. Substitute the trace identity BEFORE any estimate:
Cov(s,K11)=C+bV−μ3/2−Cov(s,h²)/6.
Therefore the complete third central moment cancels exactly, giving
Q′=F−C,
F=bV−bT/3+(2/3)Cov(s,h²)−(1/3)avg h(K22−K33)+νCov(s,Δs)+(ν/3)avg hΔh.
The pressure covariance transfers opposite signs between a and Q. In the actual **net** source Xi=a−Q it appears TWICE, not canceled:
Xi′=avg D_t k+2C−F.
For a+Q it cancels: (a+Q)′=avg D_t k+F; this sum is not the physical net source and a has no prescribed sign. In transverse-exchange symmetry h=0 identically, F=bV+νCov(s,Δs) and (ρ² Q)′=ρ²(−C+νCov(s,Δs)); exact weighted transfer ledger, not standalone dissipation. All derivatives preserve full νΔ and full Poisson k; D_t k includes the nonlocal commutator.

On any compression interval, with w=√ρ b, w′=√ρ(Xi−v), w″=√ρ[Xi′−v′−(b/2)(Xi−v)]. Hence increasing Xi alone does not ensure the growth of w accelerates. For Zc=w²/2, W=2k_A Ce/ρ², S=WZc (k_A=13/4), on every time interval
∫ Wρb(Xi−v)dt = [S] − ∫ W′Zc dt.
For a union of disconnected intervals where Xi′>0 the identity is applied to each actual endpoint; discarding the weight term would falsely impose a cumulative bound. Retain the complementary intervals and exact moving weights. No assumption of completed cycles. This is the diagnostic for signed cost across all seven new same-trajectory witness lanes. Neither side supplies a new finite bound by energy alone.

Independent rational check on 512 arbitrary finite chord sample tuples, 1536 exact assertions, verifies line moment algebra for general diagonal tracefree G and arbitrary local pressure-tangent values. NOT a PDE-realization certificate. Independent actual full p_t three states of original accepted N48-half adaptive through N128 (cbf43aa76502cf861396ef61f092df00e17f1eef), same field and pair SHA, confirm Q′ and Xi′ identity with max residual 2.29e−13. At .43, .44, .5615: Q′=−.802862,−.866632,−1.464061; Xi′=−1.842336,−1.912341,−2.236597. C is +3.284211,+3.356969,+3.907810 and counteracts intrinsic loss. The mandatory bV term is +2.491490,+2.500618,+2.455586 in F, and enters Xi′ negatively. Thus intrinsic material pressure reorganization, not monotonic increase of Q, dominates these actual samples. Exact CORE joint audit 143d0a281a42027d6ec7959b8e2e2f4f385f4202 provides seven counterexamples with Xi′>0 at t0. This rules out universal instantaneous negative feedback, not cumulative closure. On that set Q′ can have either sign. NEMESIS must follow each actual solution and document replay/checkpoint provenance, quadrature and spatial/time discrepancy separately.

No axial identity alone covers positive-measure general pair-space sector. No new D3 debit. R_rem open. Frozen forecast unchanged.
