# Extreme feedback growth law — actual N224 and exact spectral shape budget
24 December 2026. **Same accepted full-field N224 trajectory, temporal control only; no physical shutdown and no proof of global regularity.** Preserve all previous allocations. No additional use of the joint heat reserve in this note.

## 1. Exact relative growth decomposition
Let V=B⁰=K⁰+(S²)^0, F₀=||V||²₂/2, G_B=||∇V||²₂. Let U=((GG^T+G^TG)/4)^0 be the full-field Gram anisotropy tensor (the high-input variant obeys the previously derived exact filtered equation). Define κ=G_B/(2F₀), Q_U=||U||²₂. Whenever the denominators are positive,
```
(log G_B)' = (log F₀)' + (log κ)',
(log(G_B/Q_U))' = (log(F₀/Q_U))' + (log κ)'.
```
This is an exact relative growth attribution, not an instantaneous dissipation sign. The centroid κ measures average squared receiving wavenumber (before any additional diagnostic cutoff). A growing gradient at faster rate than the raw Gram may be due to positive κ evolution, to the joint pressure/Gram stock ratio, or both. Pressure can constructively or destructively interfere with deformation; the signed joint source must be inspected to distinguish physical cause from a normalized ratio.

Similarly, the earlier after-quarter response r=(3/4)ν G_B−m, m=⟨V,M_B⟩, satisfies on its positive set
```
log r = log(νG_B) + log(3/4−m/(νG_B)).
```
This partitions actual signed mixed reaction from growth of the joint gradient. r labels the historical after-quarter response diagnostic, not spare unallocated heat; later allocations must not be added as independent physical dissipation.

## 2. Exact shape excitation and signed pressure/transport attribution
Write the full material equation (D_t−νΔ)V=Q=N_B+M_B. Define T=(−Δ−κ)V and Q_perp=Q−⟨V,Q⟩V/(2F₀). Then ⟨T,V⟩=0 and ||T||²=||ΔV||²−κG_B. The already-derived F₀ and G_B equations give
```
F₀ κ′ = ⟨T,Q_perp⟩ − ν||T||² − C_S,
C_S=Σ_ij∫(∇V_ij)^T S ∇V_ij.
```
Transport contributes the actual gradient compression −C_S; the amplitude-parallel part of Q cannot independently change κ. Each previous signed source term (cubic pressure, deformation, rotation, joint pressure, full transport commutator, mixed viscosity) contributes its actual pairing with T, equivalently its difference between −ΔV and κ V pairings. In particular no pointwise sign on the pressure component is imposed.

Completing the square is exact,
```
F₀ κ′ + C_S + ν||T−Q_perp/(2ν)||²
 = ||Q_perp||²/(4ν).
```
Thus whenever F₀ κ′+C_S>0, the actual shape-changing part of the coupled source obeys ||Q_perp||²≥4ν(F₀ κ′+C_S). Increasing spectral concentration cannot be produced by uniform scalar amplification of V alone. A signed transport compression can also increase κ; this prevents identifying κ growth with a universal loss of kinetic energy. The square is the same spectral heat/variance from the shape equation, a **diagnostic**, not spare heat in the record ledger. Degeneracy F₀=0 is handled by the nonsingular raw equations or a fixed positive denominator regularization; no division by a vanishing stock is required.

A new finite bound for the previously closed short-response moderate nonlinear source Q_sel: its selected local/projection products had L∞≤CΛ³, L¹≤CΛZ (before the pressure multiplier), hence ||Q_sel||₂²≤CΛ⁴Z by L² boundedness of the multiplier, where Λ=Λ_* (M/Z₀)^(8/9)(1+L)^(7/9). Orthogonal projection onto V^⊥ can only reduce the norm. In the actual short-response set W_t≤Cν^-1 M^(-8/3)(1+L)^(-4/3), and on the additional raw stock region F₀≥F_* (M/Z₀)^(8/9),
```
∫_{short,stock} W_t ||(Q_sel)_perp||²/F₀
 ≤ C(u₀,ν,F_*,Λ_*) ∫ Z(1+L)^(16/9)
 ≤ C(u₀,ν,F_*,Λ_*) (1+L(t))².
```
This genuinely controls the moderate selected source in the normalized *shape* budget on this region without a new heat allocation. Below this stock threshold even the linear exposure w_t F₀ is bounded on any finite time prefix by w_t≤1/(4M²) and F₀≤F_* (M/Z₀)^(8/9). The shape bound is not a bound for the entire J_r: Q_perp of the generic extreme source, its cross with the selected source, mixed diffusion and signed gradient transport remain. One cannot infer repeated kinetic energy costs from the shape-source norm alone. The local CORE nonmonotone witnesses remain obligatory.

## 3. N224 numerical attribution on the accepted same path
Primary and half-step from the verified anchor t=.06765 both stopped at t=.074175 on the actual stage-2 tail guard. No new continuation is implied by these figures. All 18 state SHA checks and full-grid pressure/Gram/mixed reconstructions passed; pad 294 >4×73. Primary/half maximum relative discrepancies over all 9 paired times:
- F0: 7.060323e-14
- gradient_B0_norm2: 1.079832e-13
- mixed_visc_pair: 1.556055e-13
- remaining_visc_after_quarter: 1.189721e-13
- gram_anisotropic_norm2: 9.707623e-14
- gram_misalignment: 9.807437e-14
Maximum heat residual across the paired samples 8.882e−16 absolute. The actual raw factors on t=.06765→.074175:
- F₀ ×1.3688874354; Gram Q_U ×1.5094214559; joint G_B ×1.8939678569.
- κ ×1.3835818840, F₀/Q_U ×0.9068954401, hence G_B/Q_U ×1.2547641015. The log growth of κ is +49.7587 per unit time while log(F₀/Q_U) is −14.9775; their sum +34.7812 exactly equals the excess joint-gradient log rate relative to Gram, to sampled numerical precision.
- historical r ×2.0053362915; r/G_B ×1.0588016498. Mixed m stayed negative on all sampled accepted primary and half fields; this SAME-field numerical fact is not assumed for general solutions.
- The first/last interval-consistent estimates of N=F₀′+νG_B−m (finite difference plus trapezoidal sampled heat, NOT direct instantaneous source) are 22,412,577.14 and 33,696,094.49. The averaged r is 1.476628→2.787825: factors N×1.503446, r×1.887967, r/N×1.255760 (from 6.58839e−8 to 8.27344e−8). Compare interval means with interval means, not endpoint factor versus interval factor. The relative response grew but remained extremely small versus actual nonlinear source.
- H remains positive 31,297.33→37,727.39; E loss ≈2.15554e−7. Numerical stopping is spectral; no physical crossover proven. The full signed source/gradient derivative audit is the next actual-field diagnostic, necessary to attribute κ growth to pressure/strain/transport instead of fabricating a mechanism.

Source: actions runs 51632873032 and 51637285352, completed native and audit logs, paired raw samples archived in companion JSON/CSV/plot. Timestep agreement does not imply further spatial convergence. No proof of the required uniform O(1+L²) for the complete signed record action.
