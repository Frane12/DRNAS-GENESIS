
# True gradient-source divergence and full-annulus pressure cancellation
26 Dec 2026. Refinement of b32f5f0 (unweighted W/record lower price). No new D3 credit. This is the actual relative-gradient diagnostic Γ, not original weighted critical R_rem.

## 1. Exact full common-translation pressure cancellation, and its actual owner interface
T=δG, T_{ij}=∂_{X,j}δu_i. Since div u=0, ∂_{X,i} T_{ij}=0 (sum i). For any fixed displacement z, pressure source
 P=−Σ_ij T_ij ∂_{X,i}∂_{X,j}δp.
Hence ∫_X P=0 by integration by parts in i. This holds for arbitrary relative-only shell shape, angular weight, radius or time-dependent radial scale, provided common-X weight is constant. Pressure still locally feeds/brakes and rearranges gradients; this is global signed redistribution, not disappearance of its role in the full NS evolution or in weighted critical source.

For the actual owned μ=μ_r(z) θ(x,y,t), without replacing θ by 1:
 P_θ=∫∫ μ_r Σ_ij (∂_{X,i}θ) T_ij ∂_{X,j}δp.
No sign. This is the exact owner gradient interface (for smooth masks, weak limit only when justified). It is not necessarily negligible. Similarly pressure in W production,
 P_W=−νΣ_lij (∂_{X,l}T_ij) ∂_{X,i}∂_{X,j}∂_{X,l}δp,
 integrates to zero on full relative shell; on actual θ equals
 ν∫∫ μ_r Σ_lij (∂_{X,i}θ)(∂_{X,l}T_ij)(∂_{X,j}∂_{X,l}δp).
This is an additional exact cancellation in the full W-production law. Pressure influence is not removed from T, Gbar, transport or geometry, and the original h-weighted pressure contraction is NOT this operator. All original pressure budgets preserved.

## 2. Source as divergence and necessary W cost
At each physical endpoint, G²_ij=∂_l(u_i G_lj), since ∂_l G_lj=0. Let B_lij=u_i G_lj+δ_li ∂_j p (δ_li Kronecker). Then F_ij=−δ(G²+K)_ij=−Σ_l ∂_{X,l}δB_lij exactly. Full Poisson gradient is actual ∇p=−(I−P_Leray)(u·∇u), so ||∇p||₂≤||u·∇u||₂≤||u G||₂. Thus ||B||₂≤C||uG||₂≤C Z^(3/4) A^(1/4), using ||u||₆≤C√Z and ||G||₃≤C(ZA)^(1/4).
For each fixed z, integration by parts in common X yields the full shell signed identity
 f_r=∫∫ μ_r T:F = ∫∫ μ_r Σ_l∂_{X,l}T:δB_l.
On full shells the pressure part is zero as above. With actual θ,
 f_θ =∫∫ μ_r θ Σ_l∂_{X,l}T:δB_l
      +∫∫ μ_r Σ_l(∂_{X,l}θ) T:δB_l.
This is the actual mask-gradient term, not assumed controlled. The pressure part of second term agrees with §1. First term estimates W_θ using actual same owner's ∇T; no reuse of other squares. A positive or negative f_θ can be dominated by owner flux rather than W.

For μ_r mass m uniformly in radius, Cauchy and ||δB||₂≤2||B||₂ give
 |f_r|²≤(2W_r/ν)∫∫ μ_r|δB|² ≤ C(m/ν) Z^(3/2) A^(1/2) W_r.
Thus large integrated signed nonlinear+pressure source (in full relative shell) requires genuine W, quantitatively
 W_r ≥ c ν |f_r|²/[m Z^(3/2) A^(1/2)].
No instantaneous sign or delay guarantee. Also integrate F against its own divergence representation:
 ∫∫ μ_r |F|²=∫∫ μ_r Σ_l ∂_{X,l}F:δB_l
 ≤ C√m Z^(3/4)A^(1/4)(∫∫ μ_r |∇_X F|²)^(1/2).
Thus one cannot maintain arbitrarily large full-shell L² F with arbitrarily small full-shell ∇F while Z^(3/4)A^(1/4) is fixed. This is a spatial exact integration-by-parts identity with actual pressure. It does NOT contradict point-pair CORE counterexamples (where F nonzero, W and ∇F vanish). Actual θ adds ∇θ boundary term here too; no bound on it assumed.

## 3. Uniform absolute normalized action, stronger than earlier signed source prefix
Let M running record, a=A/M². At any smooth time with Z≤M,
 (Z^(3/2)A^(1/2))/M² = Z^(3/2) a^(1/2)/M ≤ Z^(1/2) a^(1/2).
Also W_r≤2m ν A by translation. Then Cauchy in time gives
 ∫₀ᵗ |f_r|/M² ≤ C sqrt(m/ν) [∫₀ᵗ W_r/M²]^(1/2) [∫₀ᵗ Z^(1/2)a^(1/2)]^(1/2)
 ≤ C_m (∫₀ᵗ a)^(3/4)(∫₀ᵗ Z)^(1/4).
Actual radius can vary arbitrarily for this source estimate (no derivative of stock), angular relative profile mass fixed, uniform in reactivation count. It improves normalized signed prefix to absolute action of integrated signed source f_r, *not* absolute local pressure or nonlinear integrands. Sum fixed summable shell weights only. No claim ε→0 or M removal. All existing clocks used only as estimates; W not charged as new dissipation.
For unweighted f_r, Young would require ∫Z^(3/2)A^(1/2) or an equivalent actual correlation plus W_r. These quantities are not known integrable by finite energy and ∫a. For actual θ even the signed interface is not controlled by this bound. This is the exact boundary of what was proved, not another assumed closure. Original R_rem retains velocity/Hessian weighting, common-gradient block and unmatched scalar/helical pressure terms. No automatic transfer.
