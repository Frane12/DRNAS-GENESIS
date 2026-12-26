# Joint off-diagonal high input on LOW scalar receiver dyads
Further real scalar-middle subdivision after the uniform upper input cap. Uses receiver multiplier smallness when the receiving wavelength is large compared with the pair radius. All previous SOURCE overlap estimates are explicitly summable over receiver dyads; no multiplication by the number of dyads. Only retained FULL scalar increment receiver; no high constant extrapolation. No D3 debit.

## 1. Exact ratio support and new band
Keep actual remaining pair shell r_j>R_pair and source kernel (Kμ_Rc−Kμ_Lad)χ_s, original matched homogeneous high pressure input and low/intermediate FULL scalar increment receiver, previously remaining Λ_j<|k|<K_new. Partition the receiving complement into disjoint dyadic bands κ≤|k|<2κ (with original further masks unchanged). Only consider bands 2r_j κ≤1; write ρ_jκ=r_j κ≤1/2. For fixed ε∈(0,2) define
H_jκ=max(4κ,K_new ρ_jκ^(1−ε/2)).
New INPUT subband is H_jκ≤|ξ|<min(H_j,2K_new) and above B_j and original retained input mask. If empty no allocation. For true full unmasked pressure projected to this input band, second ⟨h,T_jκ g⟩=0 by disjoint Fourier supports; first pairing only Dh(u) frequencies ≥H_jκ/2 can contribute, since H_jκ≥4κ. Same convolution support proof as previous off-diagonal note; only full unmasked pressure at this stage.

The full scalar increment multiplier has uniform bound C (r_j |k|)^2 on the selected receiving band, so both ∇T_jκ u and ∇²T_jκ u derivative L² norms acquire factor C ρ_jκ². Fourier Agmon then yields
||T_jκ u||∞≤C ρ_jκ² Z^(1/4) A2^(1/4).
Using high Dh H¹ tail and pressure-gradient H¹ tail at H_jκ,
|P(T_jκ,g_band)|≤C H_jκ^-2 ρ_jκ² Z A2
≤C K_new^-2 ρ_jκ^ε Z A2.
Active K_new=K_*s_j^-δ/d_eff, d_eff² ZA2≤C(Z+a) from previous cap proof; hence this bound ≤C s_j^(2δ) ρ_jκ^ε (Z+a). The dyadic sum of ρ_jκ^ε over κ with ρ≤1/2 is finite uniformly, as is the shell sum. Thus the FULL pressure pairing on this joint high-input/low-receiver portion is uniformly absolutely integrable.

## 2. Source subtraction, no hidden dyad count
To identify the actual still-strong source in this joint band, subtract all previously closed source pieces restricted to these same input/receiver masks. Unlike a single further contractive projection, multiple dyads would need a summable receiver factor. We now show every previous estimate gains such a factor on these LOW receiving dyads.

**Basic projected dyadic gains.** Let P_rec include the dyad and all actual receiving masks. By Parseval and Sobolev,
||δ_y u_rec||₂≤C r√Z, ||δ_y u_rec||₆≤C r κ√Z,
so ||δ_y u_rec||₃≤C r^(1/2)(rκ)^(1/2)√Z and ||δ_y u_rec||₄≤C r^(1/4)(rκ)^(3/4)√Z, r=|y|∼r_j. For the L6 estimate, use Sobolev on δ_y u_rec and ||∇² u_rec||₂≤2κ√Z; no Bernstein Lp assumption. For h, full actual increments obey ||δ_y h||₂≤C ||w||₆||δ_y u||₃≤C |y|^(1/2) Z. Choose a smooth dyadic Fourier bump equal 1 on [κ,2κ], supported away from zero, whose Schwartz kernel has mean zero. Convolution of h with it is the integral of actual h increments, hence ||P_rec h||₂≤C κ^(-1/2) Z (apply the actual further L² projection afterwards). Therefore
||δ_y P_rec h||₂≤C r κ κ^-1/2 Z = C r^(1/2)(rκ)^(1/2) Z.
All assertions hold for arbitrary further scalar L² contractive masks in the dyad, independent of their time dependence.

**Far source and smooth outer-near source.** Their original two-part estimates use ||δ_y g||₂≤r||∇g||₂ and ||g||₂. The first paired term δ(Dh g) δu_rec gains at least (rκ)^1/2 by the L3/L4 bounds just proved; all other source factors unchanged by new input contraction. For second paired term move receiving projection onto h using self-adjointness, so |⟨δ_y P_rec h,δ_y g⟩| gains (rκ)^1/2 over its original C r^(3/2) Z ||∇g||₂ estimate. Thus both prior far/outer-near estimates multiplied by summable C ρ_jκ^1/2.

**Compact micro source and weak compact middle.** Original source L² force bounds are unchanged under the new input projection. The first paired term δ(Dh g) δu_rec similarly gains ≥ρ^1/2 using ||δg||₂≤2||g||₂. Second term uses projected δh just above, with same gain, and ||δg||₂≤2||g||₂. Hence their original C r^(1/2) Z||g||₂ bounds acquire ≥ρ^1/2. This also covers any exact restricted weak-source subtraction of the later compact difference; its direct radial L² estimate remains unchanged.

**Enlarged strong micro exchange source (19af82e9...).** Its original adjoint receiver Ψ̄=I_hi* [Dh(u)T_j u+T_j h]. On this dyad ||T_jκ u||₂≤C r_j ρ√Z, ||∇T_jκ u||₂≤C ρ²√Z, ||∇T_jκ h||₂≤C ρ² G0√Z. Thus its derivative bound improves from C(r_j G1+G0)√Z to C ρ(r_j G1+G0)√Z. Extra input projection is L² contractive, unchanged odd-kernel exchange. Every time/shell bound gains ρ.

**First weighted-palinstrophy strong extension (494d6adf...).** Same as preceding dyad, ||T_jκ u||₃≤C r_j^(1/2)ρ^(3/2)√Z by interpolating L² bound r_jρ√Z and L6 bound ρ²√Z; all other derivative factors gain ρ². Thus original C(r_j^(1/2)√A2+G0)√Z derivative estimate gains at least ρ, with the same existing weighted time clock.

**Uniform Sobolev strong extension (523b42cf...).** Every T_j derivative L2 norm and Sobolev/interpolation norm used to prove ||∇Ψ̄||₂≤C Z^(3/4)A2^(1/4) acquires ρ², because multiplier is uniformly ≤Cρ² on this dyad. The same applies to the **trajectory-adaptive L4 extension (53c7bc1...)**, whose exchange proof uses that exact receiver derivative bound, so both old source absolute bounds gain factor ρ².
The original far + seven anchored allocations thus admit the same time and shell envelopes multiplied by at least ρ^1/2 on these low dyads. Sum this geometric factor over all dyads BEFORE applying the existing time clocks. There is no reallocation of old source costs; these improved restricted bounds justify subtracting their exact overlaps from the new full-pressure bound. Old ultra-high INPUT, expanded low INPUT, upper off-diagonal input, previous low/high RECEIVER and pair-radius assignments are excluded from the start; no signed estimate restricted to arbitrary time indicators.

## 3. Actual remaining pressure after this subdivision
For the selected low receiving dyads (2r_j κ≤1), the surviving matched scalar source now retains only input |ξ|<H_jκ, as well as previous lower B_j, upper min(H_j,2K_new) and original high-input mask. For larger receiving dyads and high CONSTANT receiver no new closure here. Still-open phase-coherent scalar pairing includes comparable input/receiver frequencies and any remaining ratio bands. Source compact smoothing support remains within Rc, not a sharp z≥Lad restriction. We used the diagonal zero only on the disjoint full pressure-input/receiver support, and then exact source subtraction; no high mask applied to masked stress in the support argument. No claim of full critical pressure closure, a sign for comparable bands, or global regularity. Existing ¾D3 whole.