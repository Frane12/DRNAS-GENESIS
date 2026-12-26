# Joint off-diagonal LOW pressure input on HIGH scalar receiver dyads
Complements the disjoint low-receiver/high-input estimate. Genuine additional bounded subset of remaining matched homogeneous scalar pressure. Covers original FULL scalar increment or retained high scalar CONSTANT, but only high receiver dyads. All source overlap bounds are explicitly summed over dyads, preserving ¾D3.

## 1. New actual joint band
Keep original remaining pair complement r_j>R_pair and source residual (Kμ_Rc−Kμ_Lad)χ_s, receiver middle Λ_j<|k|<K_new within actual original scalar receiver (full increment or high constant), input remaining B_j<|ξ|<min(H_j,2K_new) with original high-input mask. Partition receiver into disjoint dyadic bands κ≤|k|<2κ, and here only r_j κ≥1. Write ρ=r_j κ≥1. The preceding low-receiver off-diagonal allocation uses 2r_jκ≤1, so it is disjoint. Fix 0<ε<2 and D_*>0 in original fixed units. Define
D_jκ=min(κ/2, D_* κ^(1/2) s_j^δ ρ^(−ε/4)).
Only allocate the previously remaining INPUT frequencies |ξ|≤D_jκ, above B_j and within all previous input complements. This band may be empty; its exact receiver/input masks are retained. The second pairing ⟨h,T_jκ g_low⟩=0 because pressure INPUT and receiver supports are disjoint. In first pairing only Dh(u) components |k|≥κ/2 can contribute, since low Dh×low input cannot reach receiver |k|≥κ. As with other support arguments, use actual full unmasked pressure before source subtraction. For the full pressure input projection to this band the Fourier velocity-stress L1 bound gives ||g_low||∞≤C E D_jκ^4. Both high tails satisfy ||P_{≥κ/2}Dh(u)||₂≤Cκ^-1√Z, ||T_jκ u||₂≤Cκ^-1√Z. Thus
|P_jκ(full pressure, new band)|≤C E Z κ^-2 D_jκ^4≤C E Z s_j^(4δ)ρ^−ε.
Sum over high dyads (ρ≥1) and shells, geometric, then integrate existing ∫EZ. This is a true lower INPUT extension dependent on high receiving frequency, not an assumed high-frequency sign.

## 2. Source overlap estimates on this exact band
For each still-strong source subdivision, first derive full-pressure bound as above, then subtract all old source shares restricted to exactly the same new input/receiver masks. Unlike a single projection, dyad-dependent cutoffs require proving summability of these restricted estimates. We do so now, explicitly including the early source shares.

For ANY projected source vector in this INPUT band, regardless of whether it is itself a gradient, the second pairing is exactly zero because its actual *post-input-projection* support is |ξ|≤D_jκ≤κ/2 while receiver support is ≥κ. We do NOT infer frequency support for the masked vector before projecting it. The first paired term obeys direct bound
|⟨Dh(u)g_source,T_jκ u⟩|≤C||u||₆||g_source||₂||T_jκ u||₃≤C κ^-1/2 Z ||g_source||₂,
by projected u₂≤Cκ^-1√Z, L6≤C√Z and interpolation. Relative to the earlier r_j^(1/2) Z ||g_source||₂ first-pair bound this gains exactly ρ^-1/2 and uses no derivative of source. Thus:
* Old far SOURCE, smooth outer-near source: their prior ||g||₂≤CE R_far^-5/2 bounds and original r_j^1/2 receiving cost now have geometric factor ρ^-1/2. No need their derivative term; this is a summable subset of previous cost.
* Original compact micro source and weak compact middle: same direct g₂ receiving bound with ρ^-1/2, their prior L² force bounds unchanged under extra low input projection.
These cover both original scalar receiver pieces. This already handles every early source estimate, without assuming orthogonality of different masked stresses.

For the later signed exchange allocations use the actual adjoint receiver
Ψ̄=I_band^* [Dh(u)T_jκ u+T_jκ h].
The second term is zero after input adjoint by the same separated Fourier support. The remaining low output (pressure input band) projection of Dh(u)T_jκ u only sees Dh frequency ≥κ/2. Therefore by Parseval, Hölder, Sobolev and high receiving tails,
||∇Ψ̄||₂≤C D_jκ ||(P_{≥κ/2}Dh(u))T_jκ u||₂
≤C D_jκ sqrt Z × min(κ^-1/2 sqrt Z, κ^-3/2 sqrt A2).
Here ||P_hi Dh||₆≤C√Z via H¹ and Sobolev after projection; for T_jκ u in L3 interpolate its high-receiver L²/L6 bounds, either from H¹ (κ^-1√Z,√Z) or H² (κ^-2√A2,κ^-1√A2). The projection is used only in L² derivatives. Taking the two alternatives separately or their geometric mean gives
||∇Ψ̄||₂≤C D_jκ κ^-1/2 Z ≤ C s_j^δ ρ^-ε/4 Q√Z,
||∇Ψ̄||₂≤C (D_jκ/κ) Z^(3/4) A2^(1/4),
where first uses D bound and √Z≤C Q, second uses geometric mean. Also D_jκ/κ≤C s_j^δ ρ^-ε/4 since κ≥1/r_j≥1/R0.

For the **enlarged strong micro, weighted-palinstrophy extension, and uniform Sobolev receiver extension** (19af82e9...,494d6adf...,523b42cf...), each assigned kernel difference has upper source radius L_upper≤C s_j^δ Q^-3/2. The exact odd exchange with two source increments and the receiving derivative was bounded by C L_upper² G1√Z ||∇Ψ̄||₂. This remains valid. Insert new first derivative estimate and G1≤CQ²:
C L_upper² G1√Z ||∇Ψ̄||₂ ≤ C s_j^(3δ)ρ^-ε/4 Z.
This directly proves uniform time integrability of each restricted old source allocation (even where not directly comparable to old norm bound), with summable high-dyad factor.
For the **adaptive L4 strong source extension** (53c7bc1...), the allocated kernel difference is zero if L_ad=L_next, otherwise L_ad² Z A2≤C s_j^(2δ)(Z+a) by its actual candidate cap. Its signed exchange bound is C L_ad² Z^(1/4)A2^(3/4)||∇Ψ̄||₂. Insert second new derivative bound to obtain
C L_ad² (D_jκ/κ) Z A2≤ C s_j^(3δ) ρ^-ε/4 (Z+a).
Thus also this old adaptive share has a summable restricted exact bound, with no division by a gradient norm or extra D3. All these estimates retain original χ_s and odd kernel difference, after input projector moved only to test field.

Every old far+seven source overlap is now bounded with high-dyad geometric factor ρ^-1/2 or ρ^-ε/4, using only already existing energy and weighted palinstrophy integrals. Sum dyads and shells BEFORE time bounds. No multiplication by total number of dyads/episodes and no old source allocation added back to master. The new scalar portion is the full-input estimate minus these exact old source overlaps. Prior low/input/receiver/pair allocations are excluded through their actual masks from the outset; no signed time bound is restricted to uncontrolled disconnected times.

## 3. Remaining scalar after two-sided refinement
On high receiver dyads r_jκ≥1, surviving pressure input must now exceed D_jκ in addition to old expanded B_j and original high-input mask, and lie below min(H_j,2K_new). On earlier low receiver dyads 2r_jκ≤1, input must lie below H_jκ=max(4κ,K_new(r_jκ)^(1−ε/2)). Intermediate receiver dyads not in either condition remain as before. Thus both off-diagonal refinements are exact complements. Comparable input/receiver configurations and any remaining ratio bands are not controlled by these proofs; second pairing may be nonzero there, and scalar diagonal pressure cannot be assigned to local Y'+D3 without matching stock/viscosity. All unmatched variable-center/nonhomogeneous and geometric/mixed terms unchanged. Exactly one reserved ¾D3 whole. No regularity claim.