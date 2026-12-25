# Strong compact pressure: trajectory-adaptive L4 source radius
Seventh disjoint allocation of the same matched pressure remainder; no extra dissipation debit. This enlargement can be strict on history segments with sufficiently low palinstrophy relative to the record, but no universal improvement of the previous worst-case Q exponent is claimed.

Keep all definitions, masks and operators of ANCHORED-STRONG-SOURCE-SOBOLEV-RECEIVER-EXTENSION.md. For fixed z, r=|z|, the full source increment satisfies ||δ_z u||₄≤r||∇u||₄ by translation and Minkowski. Interpolation of L²,L⁶ (weight 1/4 on L² and 3/4 on L⁶) gives
||δ_z u||₄²≤C r² Z^(1/4) A2^(3/4).
The actual adjoint receiver satisfies ||δ_z Ψ̄||₂≤C r Z^(3/4) A2^(1/4), as before. Use the same signed exchange identity first, and then apply Hölder in x to these two factors, with 0≤χ_s≤1. For a smooth compact kernel difference Kμ_B−Kμ_A, A≤B, the exact radial bound is ∫₀ᴮ max(r,A)^−4 r⁵ dr≤B²/2. Hence its source pairing in the original receiving functional is bounded by C B² Z A2. No maximum velocity derivative enters this alternative estimate.

Let a=A2/M² and L_next=min(R_c,L_*s^δ Q^-3/2) be the previous allocated radius. Define the measurable instantaneous radius
L_ad=min(R_c, max(L_next, L_*s^δ sqrt[(Z+a)/(Z A2)])).
When Z A2=0 define candidate infinity so that L_ad=R_c; finite-energy smooth divergence-free fields with Z=0 or A2=0 are zero and the source is zero. Otherwise the expression is ordinary continuous in the norms (shell selectors remain as before). The scale factors are nondimensional in the fixed original normalization; fixed dimensional reference factors may be absorbed into L_*.

Split only the currently remaining strong source:
(Kμ_Rc−Kμ_Lnext)χ_s d_i d_j
=(Kμ_Lad−Kμ_Lnext)χ_s d_i d_j +(Kμ_Rc−Kμ_Lad)χ_s d_i d_j.
On times where L_ad=L_next, the first source is identically zero. Where L_ad>L_next, L_ad is at most the candidate radius L_*s^δ sqrt[(Z+a)/(Z A2)]. The exchange estimate applied ONLY on these times therefore yields
|ℛ_j(new)|≤C s^(2δ)(Z+a).
Summing geometric coefficients before integration proves a uniform time bound C (E0/ν+P*) using the original independent energy and weighted palinstrophy clocks only. There is NO differentiating the new radius or selector because this is an instantaneous linear pressure source partition, not a time derivative of an energy storage. All shell selectors and source masks are those originally present and unchanged; exact allocation retains the complete signed sum.

The matched pressure functionals retain only (Kμ_Rc−Kμ_Lad)χ_s d_i d_j followed by their original input projection and receiver. It can vanish on stretches where the cap reaches R_c. Else it remains open; this lemma does not impose that such stretches occur or that A2 stays small. No additional closure outside the named matched pressure component; no global regularity claim.