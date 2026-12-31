# DRNAS — postojeća difuzija, prošireno tlačno sito svih donatorskih parova
31.12.2026. **GLOBAL REGULARITY — OPEN.** Follow-up to [PRESSURE-DOWNSHIFT](PRESSURE_DONOR_DOWNSHIFT_SUMMABLE_RECORD_COST.md) and [DOUBLE-STRETCH](DOUBLE_STORAGE_SIGNED_HIGH_DONOR_BARRIER.md). An additional disjoint pressure sector can be absorbed pointwise by a prescribed fraction of the existing negative curvature square. The proof covers comparable AND unequal donor pairs. It neither assumes negative pressure work nor spends protected ¾D₃.

## 1. Conventions and unchanged paid regions
On the same smooth nonzero unforced R³ strong history, E=||u||₂²/2, Z=||ω||₂²/2, n=ω/√(2Z), σ=〈n,Sn〉, λ=||∇n||₂², μ=σ+νλ, α=σ−νλ, B=μ/Z, J={B>h₀}. Let U=P_{>K}u at the previous velocity cutoff. Use its disjoint dyadic shells U_p, and apply the SAME masks to n to obtain n_p. Let X_p=||Δn_p||₂; Σ_p X_p²≤||Δn||₂² by orthogonality. On each shell, exact solenoidality |ω̂|=|ξ||û| implies
    ||U_p||₂ ≤ √(2Z) p^(-3) X_p,
    ||∇U_p||₂ ≤ √(2Z) p^(-2) X_p.                         (1)
There is no differentiation of adaptive masks. These are instantaneous identities/estimates on actual fields, not independent spectral amplitudes.

Retain the two already energy-paid pressure sectors exactly as in PRESSURE-DOWNSHIFT, disjointly: all grouped outputs q≤q₀=(aμ)^(1/3); and, for q>q₀, ordered pairs with m=max(p,r)≥8q and q⁵≤aμm². No term in either old sector is charged again. The old joint high residual has negative squares −(ν²/2)||Δn||²−ν²||d||² with d=Δn+λn.

## 2. Two equivalent exact pressure symbols; take their MIN, not their sum
For each ordered donor pair p,r let H_{q;p,r}=P_q∇²(−Δ)^−1 ∂_i∂_j(U_{p,i} U_{r,j}), Q_{q;p,r}=−〈n,H_{q;p,r}n〉. Since U_p,U_r are separately divergence-free,
    ∂_i∂_j(U_{p,i}U_{r,j})=∂_j U_{p,i} ∂_i U_{r,j}.
The corresponding Fourier multipliers have order 2 on the output of the velocity-product representation, and order 0 on the gradient-product representation. Fourier Cauchy–Schwarz bounds the transform of either product; output shell volume is Cq³. With ||n||₂=1 and (1), this gives BOTH estimates
    |Q_{q;p,r}| ≤ C Z q⁵/(p³r³) X_p X_r,
    |Q_{q;p,r}| ≤ C Z q³/(p²r²) X_p X_r.
Thus for a common fixed constant C,
    |Q_{q;p,r}| ≤ C Z A(q;p,r) X_p X_r,        
    A(q;p,r)=min(q⁵/(p³r³), q³/(p²r²)).                  (2)
Full receiver n throughout, including all receiving frequencies. The pressure Hessian here is the true pressure; no extra force, no pointwise Riesz L∞ claim. The first representation captures the cancellation of distant comparable donors; the second improves it for unequal input scales with output q comparable to m. C includes Fourier normalization, tensor contractions, and shell volume; no optimal constant claimed.

## 3. Absolute absorption across ALL dyadic pairs, with one controlled fraction
Fix θ>0 and 0<ε<1/2, e.g. θ=1/2, ε=1/8. Define the symmetric weight
    w_{p,r}=(min(p,r)/max(p,r))^θ.
Write A as above and let the NEW paid set consist only of terms from the old unpaid complement satisfying
    Z A(q;p,r) ≤ c_θ ε ν² w_{p,r}.                        (3)
This includes unequal pairs, not just comparable pairs. The factor w prevents an illicit infinite multiplicity of unequal donor shells. In the dimensional conventions, Z has units length³/time², and A has units length (both q⁵/(p³r³) and q³/(p²r²)); hence Z A and ν² have units length⁴/time². X_p has units length⁻². No μ denominator used in this absorption decision.

At fixed p,r, A(q/2;p,r)≤A(q;p,r)/8, since both candidate estimates decay by at least 1/8. Hence the sum over admitted dyadic q, even after deleting the old sectors, is ≤(8/7)c_θ ε ν² w_{p,r}/Z. The gradient estimate is essential to use factor 8/7 rather than 32/31 for the combined MIN. (If only the q⁵ estimate is used, factor 32/31 is valid.) Now index p=2^i, r=2^j. The matrix w=2^(-θ|i−j|) has row and column sums
    M_θ=(1+2^(-θ))/(1−2^(-θ)).
By 2X_pX_r≤X_p²+X_r² and symmetry, including ordered pairs,
    Σ_{p,r} w_{p,r} X_p X_r ≤ M_θ Σ_p X_p².
For θ=1/2, M_θ=3+2√2=5.82842712474619; choosing c_θ≤7/(8 C M_θ) suffices. Summing (2) over (3) therefore proves
    Σ_new |Q_{q;p,r}| ≤ ε ν² Σ_p X_p²
                      ≤ ε ν² ||Δn||₂².                  (4)
All countably many admitted contractions have an absolute bound at each smooth time. The old-paid low outputs were grouped before pair decomposition, so there is no overlap or repeated charge. Define the signed new paid Q_diff by the original contraction signs, not by their magnitudes. Define Q_left=Q_hh−Q_energy−Q_diff, with Q_energy the original two disjoint sectors. (4) is a pointwise absorption in the existing identity; it assumes no time integrability of ||Δn||², and is not an ordinary-energy summability assertion for Q_diff alone.

## 4. What physical scales now survive
For comparable p,r≥m/2, q<4m by Fourier support. The gradient estimate in (2) gives A≤256/m (using p²r²≥m⁴/4). Also w≥2^(-θ). Thus for
    m≥ [256·2^θ/(c_θ ε)] Z/ν²
all remaining comparable outputs satisfy (3). The product-only estimate alone also gives a sufficient comparable upper cutoff of the same order, but worse constant. This is a sufficient absorption scale, not a physical minimum length or an assertion of no smaller-scale structures.

For arbitrary p,r, put s=min(p,r). From A≤q³/(m²s²)≤64m/s², ALL remaining outputs for that pair are absorbed whenever
    s^(2+θ) ≥ (64/(c_θ ε)) (Z/ν²) m^(1+θ).               (5)
For θ=1/2 this requires s≥[64 Z/(c_θ ε ν²)]^(2/5) m^(3/5). This explicitly covers a region of genuinely unequal pairs at arbitrarily large m. Compare using ONLY the product estimate: A≤4⁵m²/s³ would instead require s≥[4⁵ Z/(c_θ ε ν²)]^(2/7) m^(5/7), a narrower asymptotic range at large m. The gain comes from using the two actual incompressible pressure representations, not replacing pressure by a chosen sign. All these conditions are sufficient, not necessary.

The exact remaining pressure sector is the complement of the old two sets and (3), with actual convolution support. It can contain intermediate comparable donors and very disparate donors not satisfying (5). In particular no claim that all high pressure, deformation variance, or transport commutator is absorbed.

## 5. Updated shared signed upper barrier
For the previous R_new in PRESSURE-DOWNSHIFT use
    R_next = Q_left + ||b_h||² − 2ν C_h
                  − (1/2−ε)ν²||Δn||² − ν²||d||².
No extra term and no separate positive pressure-energy accounting: (4) is used only once, explicitly reducing the existing coefficient. For ε=1/8, the remaining coefficient is 3/8, and the entire d-square stays. The same full time ledger (including the signed −3α term outside the front) gives
    L_B ≤ [∫_J R_next/μ dt − 3∫_(J\F) α dt] − 3ρ/2 + C_data(T).
The sufficient logarithmic upper bound is unchanged:
    W_next ≤ 3ρ/2 + log[(2+ρ)log(2+ρ)] + C_data
on a first-front subset of divergent logarithmic weight. **OPEN.** All 28 formal recurrence signatures have exactly the same obligation. Comparing pressure alternatives requires using their min, not counting them as two independent dissipations. The old energy-paid pieces are still paid by the ordinary energy; the new sector uses only the explicitly allocated curvature fraction. No D₃ reserve used.

## 6. Audit / reproducibility
Independent audit of the comparable-only proposal: Fourier relation (1), order-two output multiplier, shell geometry, geometric sum and ordered-pair multiplicity verified. Extension to all pairs is proved by the explicit summable dyadic matrix above; numerically M_(1/2)≈5.82842712474619 and (8/7)M≈6.66105957113850 (arithmetic checks, not numerical evidence for continuum). For the second estimate, div-free on both donor masks is required and holds; p,r unequal poses no extra commutator here. No sign assumed, no cutoffs differentiated, and full n in the receiver at every contraction. NEMESIS implementation should label the three disjoint paid sectors (old low output, old distant pairs, new curvature-paid) and exact signed complement, preserving all signs plus the two retained squares, checking the original sum before testing any estimate. Use a valid explicit conservative Fourier tensor constant for finite threshold evaluation. This report does not claim optimal constants, numerical continuum certification, or global regularity; further independent review welcomed. ¾D₃ netaknuto.
