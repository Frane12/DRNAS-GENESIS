# Material pressure transport: exact centered-chord commutator and re-entry ledger
25 December 2026. Preserve actual pair trajectories, 3/4 D3, and all prior signed sectors. No asserted cumulative global bound.

Use s=n·Gn, k=n·K^0n, A centered chord average at fixed separation (ρ,n), overbar=A, C=Cov_A(s,k), V=Var_A(s). At fixed r the differential ∇ is full center translation ∇_m, which commutes with A. Let τ(u,f)=A(uf)−ū f̄, τ3=A[(u−ū)(s−s̄)(k−k̄)]. Because div u=div ū=0, the two full Eulerian spatial advection contributions together satisfy exactly
 T=Cov_A(s,u·∇k)+Cov_A(k,u·∇s)
  = ū·∇C + div τ3 + ∇s̄·τ(u,k)+∇k̄·τ(u,s).
Proof: A(u·∇(sk))−s̄ A(u·∇k)−k̄ A(u·∇s); use A(u·∇ f)=ū·∇f̄+div τ(u,f), combine products before differentiating τ. The triple central term is exactly τ(u,sk)−s̄τ(u,k)−k̄τ(u,s). No pressure derivative treated separately in the conservative transport.
For a true smooth weight Λ(m,r,t) with boundary retained/cutoff, integrate at fixed r:
 ∫ Λ T dm = −∫ ∇Λ·(ū C+τ3) dm +∫ Λ[∇s̄·τ(u,k)+∇k̄·τ(u,s)]dm.
Thus for radially-only Λ the center flux cancels exactly, leaving genuine cross-gradient transfer; not every material transport term vanishes. The signed transfer involves actual velocity increments within the chord, not artificial independent gradient estimates. Critical weight gradients still couple to the flux. No double-counting between Eulerian pressure response and transport.

For a general moving straight chord define w=u_l−u as in 0f763e703905273b60c7176a23ac4b9887499d70. The longitudinal mismatch w_n=0 at ends and ∂_n w_n=s̄−s. Exact integration by parts:
 Cov(s,w_n∂_n k)+Cov(k,w_n∂_n s)=μ21=⟨(s−s̄)²(k−k̄)⟩.
Therefore T + μ21 can be expressed using affine actual chord velocity u_l and retaining transverse mismatch separately:
 T+μ21 = Cov(s,u_l·∇k)+Cov(k,u_l·∇s)−Cov(s,w_perp·∇k)−Cov(k,w_perp·∇s).
This is an equality between two descriptions of the SAME transport; do not include both. The full C′ derived earlier incorporates ℰ, and uses material pressure via Poisson including Eulerian tangent, spatial advection, rotation, and transverse mismatch.

## Full radial history
At finite radial shell, ∫_{m,n} C=0 by exact Fourier angular reflection. For any radial Λ0(t,ρ), divergence-free pair flow D_pair:
 ∫ Λ0 D_pair C = −∫ C D_pair Λ0 = ∫ bρ(∂ρΛ0) C.
The ∂tΛ0 contribution vanishes via shell identity. Therefore the exact full C′ budget
 ∫Λ0[b C−Var(k)+μ21/2+Cov(k,B)+Cov(s,ℰk)] = ∫ bρ ∂ρΛ0 C.
A radial boundary flux is retained. Summing compatible adjacent shells cancels matching derivatives of partition weights. In particular −Var(k) is an actual signed response, but cannot be counted separately as a free dissipative budget after the cancellation. No statement about nonradial critical weight made here.

## Re-entry through positive covariance domains
For C_+=max(C,0), smooth pair flow, any nonnegative actual transported Λ, D_pair C_+=1_{C>0} D_pair C a.e. No spurious interface delta when moving threshold C=0. Thus for every finite time prefix, after cutoff integration on product space,
 ∫∫Λ 1_{C>0}[b C−Var(k)+μ21/2+Cov(k,B)+Cov(s,ℰk)]
 = [∫Λ C_+]_0^t − ∫∫ (D_pairΛ) C_+.
All material exits and re-entries included; no reset at each positive interval. This is signed **net** storage, not total positive variation. Any cumulative bound must retain the actual critical multiplier derivative, the pressure-response and cross-gradient terms. Neither finite energy alone nor signed radial cancellation proves an unweighted bound for positive occupancy on arbitrary fine scales. Restrict to finite smooth intervals and justified cutoffs; the global unweighted R_rem stays open. Do not spend 3/4 D3.
Independent seeded rational product-rule audit 512 tuples, 1024 exact assertions on the fixed-chord and weighted transport identities. A further exact centered-covariance Poisson panel was actually run: CORE 8/8 without CDCL, 23/59 initial fields C>0,C′>0; all 23 material Cov(s,D_t k)>0, overriding −Var(k) on net. This is finite initial evidence with no implication of indefinite recurrence. User requested all 23 actual trajectories, not synthetic resets; pending exact list and NEMESIS dispatch.
