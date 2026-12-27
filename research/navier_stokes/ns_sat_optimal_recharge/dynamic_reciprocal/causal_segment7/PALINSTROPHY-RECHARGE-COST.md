# Palinstrophy recharge cost: finite nonlinear velocity action and its coupling to extreme joint storage
24 December 2026. **Exact smooth-prefix R³ bounds for full unforced NS, ν>0. Not a proof of global regularity.** Retain all previous signed terms and the joint heat allocations. In particular EXTREME-Q-HIGH-ADVECTOR-PALINSTROPHY-SECTOR separated the adverse causal set where the high-advector pressure commutator is not absorbed; this note gives an additional actual-source bound there.

## 1. Palinstrophy controls the complete nonlinear velocity tangent, not only a selected shell
Write a=−Δu, b=ℙ(u×ω), u_t=b−νa, D=ν||a||²₂, Z=||ω||²₂, M running maximum of Z, L=log(M/Z₀). Previously
```
I_D=∫₀ᵗ D/M²≤Z₀^−1+Cν^−4 E₀,   I_E=∫₀ᵗ Z≤E₀/ν.
```
These are bounds from the actual signed energy/enstrophy equation (not separately subtracted dissipations). The homogeneous Fourier split in the preceding note applied to the full u gives ||u||∞²≤C(ZD/ν)^(1/2). Since the full Leray projector is contractive in L²,
```
||b||₂² ≤ ||u||∞² Z ≤ Cν^−1/2 Z^(3/2) D^(1/2).
∫₀ᵗ ||b||₂²/M² ≤ Cν^−1/2 ∫ sqrt(Z) sqrt(D/M²)
                 ≤ Cν^−1/2 I_E^(1/2) I_D^(1/2) = C_b(u₀,ν).
```
The second line uses Z/M≤1. Consequently ∫M^−2||u_t||₂²≤2 C_b+2ν I_D as well. This is a finite **actual time-tangent action** for the same untruncated nonlinear field, independent of how many recharge episodes occur.

More strongly, let θ_j(k,s) be ANY measurable nonnegative disjoint spectral partition (or overlapping weights with Σ_jθ_j≤1), including time-dependent boundaries. The exact signed nonlinear enstrophy transfer into shell j is Π_j^Z=Re∫θ_j āhat·bhat. Then at each time
```
Σ_j |Π_j^Z| ≤ ∫ |ahat||bhat| ≤ ||a||₂ ||b||₂,
∫₀ᵗ M^−2 Σ_j |Π_j^Z| ≤ sqrt(I_D/ν) sqrt(C_b).
```
This is an absolute **summed transfer** bound after defining each actual signed shell flux, not merely cancellation of the total. Countably many scales and disjoint time intervals can be included by Tonelli; no bound on their number. It weights transfers by M^−2 and does not claim unweighted enstrophy transfer is finite in a possible singular limit. In particular any family of disjoint reactivation episodes with a fixed positive lower bound on THIS weighted action would require infinitely much budget; there is no proof of such a fixed lower bound for arbitrary reactivations.

For a monotone record-based high-pass mask θ_h=1−θ(|k|/r(s)), retain exact physical spectral energy and enstrophy:
```
E_h′=Π_h^E−νZ_h +(1/2)∫θ_h′ |û|²,
Z_h′/2=Π_h^Z−D_h +(1/2)∫θ_h′ |k|²|û|²,
```
where Π_h^E=Re∫θ_h û* bhat, E_h=∫θ_h|û|²/2, Z_h=∫θ_h|k|²|û|² and D_h=ν∫θ_h|k|⁴|û|². The same boundary increments occur oppositely in the complementary low family. For smooth cutoffs supported in a fixed ratio annulus, r=r_* (M/Z₀)^α (1+L)^β with α,β≥0, the weighted enstrophy boundary integral is controlled by C∫ M^−2 Z dL≤C/Z₀. Signed energy influx satisfies ∫Π_h^E=ΔE_h+ν∫Z_h−(1/2)∫θ_h′|û|²; its boundary loss is ≤CE₀(1+L) (and can be uniformly finite for α>1/2 by E_annulus≤C Z/r²). Thus there is no implicit reset of the high-frequency stock. For the actual causal cutoff r(W/w), which need not be monotone, keep both signed boundary terms explicitly; do not borrow the monotone-cutoff bound. The absolute nonlinear enstrophy transfer estimate above is still valid for that moving partition.

## 2. Connect actual velocity tangent to joint pressure–strain birth, retaining all projections
Let V=B⁰=ℒq+(S²)^0, q=tr G², G=∇u, S=sym G. As a functional of u its exact variation for any solenoidal velocity tangent v is
```
DV[u](v)=ℒ[2tr(G∇v)]+{S,sym∇v}^0.
F₀′=⟨V,DV[u](u_t)⟩, F₀=||V||²/2.
⟨V,N_B⟩=⟨V,DV[u](b)⟩.
```
The last equality is the full-domain pairing of the Eulerian inviscid tangent (at the SAME u), since the material transport of |V|² integrates to zero. The actual pressure projection remains in b and ℒ in DV. Viscous tangent accounts for d and mixed terms as in the original joint ledger. This is a signed whole-domain equality, not a component-by-component equality with previously canceled internal transfer terms.

On the adverse time set from EXTREME-Q-HIGH-ADVECTOR-PALINSTROPHY-SECTOR use the exact alternative decomposition b=b_l+b_h with a smooth receiving low-pass b_l=P_{≤R(s)}b. This partitions the **nonlinear velocity tangent** (not the same as cutting strain inputs or the fluid). Using homogeneous Sobolev on V and ℒ*V, Holder exponents 6,2,3 and Bernstein on the selected tangent output,
```
|⟨V,DV[u](b_l)⟩|
 ≤ C G_B^(1/2) Z^(1/2)||∇b_l||₃
 ≤ C G_B^(1/2) Z^(1/2)R^(3/2)||b||₂.
2W_t |⟨V,DV[u](b_l)⟩|
 ≤ ε W_t d + C_ε ν^−1 W_t R³ Z ||b||₂².
```
This explicitly bounds simultaneous pressure Hessian and deformation birth on the selected actual tangent, even if raw Gram and ∇u amplitudes are large. At τ=W_t/w_t>0, take R³=c_* (1+L)²/(τ Z), in consistent fixed units. If Z=0 the fluid tangent is zero, and W_t=0 has no exposure. Since w_t≤1/(4M²),
```
∫ W_t R³ Z ||b||₂² ≤ C(1+L(t))² ∫ M⁻²||b||₂²
 ≤ C(u₀,ν)(1+L(t))².
```
This is a new bounded source component from the actual finite palinstrophy/tangent clocks on arbitrary adverse episodes, **not** a requirement that they end or transfer to a long-response regime. On the still-adverse subregion where the complete tangent instead satisfies ||∇b||₃²≤R³||b||₂², the SAME estimate holds for the entire exact ⟨V,N_B⟩ (without filtering). Thus even failure of the old pressure-commutator absorption is not by itself a barrier if the actual nonlinear tangent remains sufficiently spread at low receiving frequencies. High b-output deformation birth outside that region is not controlled by this estimate.

## 3. Avoid overlapping previously allocated source sectors
Previous source closures used local G,K/q masks and advector splits in the material equation; Eulerian tangent splits are generally NOT disjoint from those. They must not be added as if each bounded a separate summand. On the chosen adverse time set use the above as an **alternative exact split of the WHOLE nonlinear scalar source**, not an additional correction to the same previous selected terms. On its complement keep the preceding material masks and allocations. If retaining the material selected terms in a displayed identity on the adverse set, the corresponding remainder is explicitly ⟨V,DV[u](b_h)⟩ minus those selected terms, and they are not also declared paid separately there. No new exploitation of q² or the pressure-only cancellation. With ε small enough the whole alternative selected pairing spends at most 1/32 of the original W_t d on its assigned times; the conservative global bookkeeping starting from 7/32 still leaves at least 3/16 unallocated, and the 5/8 negative pressure term is untouched. Replaced allocations on those times may give more available heat, but we make no such extra claim.

This is a proof of the displayed true weighted velocity action, spectral transfers and selected joint-source upper bound, plus the conditional full-source time sector. It does NOT prove that every extreme recharge necessarily enters the selected output band, that the bad set has finite unweighted positive reactivation count, or that its remaining high tangent is paid by the finite kinetic energy clock. The unresolved high-output birth, mixed viscosity and cross history still need the O(1+L²) bound on J_r. The old adversarial counterexamples and exact lower energy price for actual records remain valid.
