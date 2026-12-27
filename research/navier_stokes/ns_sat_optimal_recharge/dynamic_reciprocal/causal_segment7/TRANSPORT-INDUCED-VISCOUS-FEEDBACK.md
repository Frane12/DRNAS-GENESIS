# Transport-induced viscous feedback: signed compression law and two short-response sectors
24 December 2026. **Exact smooth-prefix identities and partial continuum bounds for unforced 3D NS on R³, ν>0. Not a global regularity proof.** Preserve the actual pressure projection, earlier sectors and reserve ledger. Periodic identities can be checked on the actual finite simulations, but periodic finite numerics do not certify R³ regularity.

## 1. Complete signed evolution of compression and the spectral centroid
Let V=B⁰=K⁰+(S²)^0, Q=N_B+M_B, F₀=||V||²₂/2, G_B=||∇V||²₂, κ=G_B/(2F₀), T=(−Δ−κ)V. Here G=∇u, S=sym G, Ω=skew G, K=∇²p, q=tr G²=−Δp. For each matrix component V_ij let Y=∇V_ij. Its actual material equation is
```
D_t Y = −G^T Y + ∇Q_ij + ν ΔY.
```
This follows by differentiating the complete equation D_t V=Q+νΔV. Define C_S=Σ_ij∫Y^T S Y. It can have either sign. Differentiating and retaining the full deformation equation D_t S=−S²−Ω²−K+νΔS, integrating incompressible transport and integrating diffusion by parts gives
```
C_S′ = Σ_ij∫ [ |G Y|²−4|S Y|² − Y^T K Y + 2Y^T S∇Q_ij ]
       −ν Σ_ij,l ∫ [ 4(∂_l Y)^T(∂_l S)Y
                      +2(∂_l Y)^T S(∂_l Y) ].
```
The first combination comes from −3|SY|²+|ΩY|²+2(SY)·(ΩY). Neither rotation nor the mixed derivative terms are nonpositive separately. The direct pressure Hessian term −Y^TKY and pressure projection inside ∇Q MUST both be retained; this does not prescribe a pressure sign. This is the actual rate of the transport-deformation pairing, not a sign lemma or a derivative of a normalized proxy.

Exact full budget:
```
F₀′ = ⟨V,Q⟩−νG_B,
G_B′/2 = ⟨−ΔV,Q⟩−C_S−ν||ΔV||₂²,
F₀ κ′ = ⟨T,Q_perp⟩−C_S−ν||T||₂²,
Q_perp=Q−⟨V,Q⟩V/(2F₀).
```
Thus pure amplitude amplification parallel to V does not change κ. Transport compression (−C_S), pressure/deformation and the other orthogonal sources change its spectral shape. Heat removes shape variance. On an interval of positive F₀ all of these are exact, and the raw equations or a fixed positive denominator regularization handle F₀=0. In particular a sufficient and necessary condition for instantaneous joint gradient increase is ⟨−ΔV,Q⟩−C_S >ν||ΔV||². After a decrease, the same joint rate must become positive to refill. The identities permit negative intervals; no future positive strain or gradient growth is inferred from a snapshot. The gradient heat term is a higher derivative of the same original physical heat, not another debit.

## 2. New short-response nonlocal transport commutator closure (original pressure-storage ledger)
Let ℒ=(∇²−IΔ/3)(−Δ)^−1, the trace-free pressure Hessian multiplier, and let χ(s,x)∈[0,1] be a smooth cutoff supported where |q|≤CΛ(s)². Split q=q_c+q_e exactly, q_c=χ q. This cuts the **source pairing only**, never the physical field or the PDE. For arbitrary q_c, incompressibility and translation-invariance of ℒ give
```
[u·∇,ℒ]q_c=∂_j[u_j,ℒ]q_c.
⟨V,[u·∇,ℒ]q_c⟩=−Σ_j⟨∂_j V,[u_j,ℒ]q_c⟩.
```
The formula retains every cutoff spatial derivative in the exact commutator. Its complement gives the original full commutator exactly. The old pressure-only cancellation holds in the total, not necessarily in a selected part; no separate negative credit is assigned here.

Choose the conjugate product exponents p=30/13 and r=15 so 1/p+1/r=1/2. With the actual E=||u||²₂/2 and Z=||ω||²₂, interpolation and the L¹ bound ||q||₁≤CZ give
```
||u||_(30/13)² ≤ C E^(4/5) Z^(1/5),
||q_c||_15² ≤ C Λ^(56/15) Z^(2/15).
```
Indeed the velocity interpolation parameter between L² and L⁶ is 1/5, and ||q_c||_∞≤CΛ²; ℒ is bounded on L² and L15. It follows directly (no need for a pointwise kernel sign)
```
Σ||[u_j,ℒ]q_c||₂²
 ≤ C E^(4/5) Z^(1/3) Λ^(56/15).
|⟨V,[u·∇,ℒ]q_c⟩|
 ≤ ε ν G_B + C_ε ν^−1 E^(4/5) Z^(1/3) Λ^(56/15).
```
This is an estimate on the complete transport commutator of the selected actual q; there is no independently imposed transport or pressure field.

Use precisely the earlier short-response criterion W_t/w_t<C_* ν^−1(Z/A)^(2/3), with A=a_* M²(1+L)². Thus W_t≤Cν^−1 Z^(2/3) M^−(10/3)(1+L)^−(4/3). Set
```
Λ=Λ_* (M/Z₀)^(25/28)(1+L)^(25/28).
```
Since (56/15)(25/28)=10/3, the residual time integrand satisfies
```
W_t ν^−1 E^(4/5) Z^(1/3) Λ^(56/15)
 ≤ C(u₀,ν) Z(1+L)².
```
The energy clock ν∫Z≤E₀ closes this further **nonlocal transport source component** on all short intervals through arbitrary reactivations. This includes all q of moderate magnitude up to Λ², despite the unbounded output spectrum, and both favorable and adverse signs. No long-response transition is required. The extreme q remainder stays in the exact original signed commutator.

Allocation: the one partial joint heat replacement has factor 2 before ∫W_t(N−d/4+m). After prior high/long/short sectors the last explicit unallocated fraction was at least 3/8 of d=νG_B. Choose ε so the new grouped commutator with its existing factor 2 uses at most (1/16)∫_short W_t d. At least 5/16 of the original weighted joint heat remains in that bookkeeping. Do NOT also apply the previous whole-commutator estimate to this selected part. The canceled K-only terms and pressure, as well as all previous source deals, remain accounted once.

## 3. Additional quantitative transport shape sector; not a new gradient expenditure
Sobolev and Gagliardo–Nirenberg on R³ yield
```
|C_S|≤||S||₂ ||∇V||₄²
     ≤ C Z^(1/2) G_B^(1/4) ||ΔV||₂^(3/2).
||ΔV||₂²=||T||₂²+κG_B.
```
For F₀>0, Young's inequality then yields, for arbitrary small ε>0,
```
|C_S|/F₀ ≤ ε ν||T||₂²/F₀
          + C_ε ν^−3 Z²κ + C Z^(1/2) κ^(7/4).
```
On the short-response subset where κ≤κ_* (M/Z₀)^(5/3)(1+L)^(10/3), the latter two terms integrated against W_t are ≤C(u₀,ν)(1+L(t))²:
- W_t Z²κ ≤ C Z M^(−5/3) κ (1+L)^−4/3.
- W_t Z^(1/2)κ^(7/4) ≤ C Z M^(−19/6) κ^(7/4)(1+L)^−4/3. At the stated threshold this is C Z M^−1/4(1+L)^(9/2), bounded by C(u₀) Z(1+L)^2 because M=Z₀e^L.

This controls the **signed transport contribution to centroid forcing** on that explicit spectral-shape sector, including negative compressions or decompression. The αν||T||² term is the same variance in the centroid equation; if used there it is a diagnostic allocation only and gives NO extra reserve in the original J_r heat ledger. It cannot by itself be called a bound for the full source or J_r. The extreme-centroid regime and cross history remain open.

An event-wise necessary energetic cost follows from the actual shape/transport Cauchy–Schwarz:
```
|∫_I W_t C_S/F₀|²
 ≤ C (∫_I Z) (∫_I W_t² ||∇V||₄⁴/F₀²).
```
For disjoint actual episodes I_j where the pairings are finite, write a_j=∫_I_j W_t C_S/F₀ and b_j=∫_I_j W_t²||∇V||₄⁴/F₀². If b_j=0 the contribution is zero. Then Σ a_j²/b_j ≤ C E₀/ν through any number of episodes. This is a true finite budget for a **normalized** transport action. It includes both signs; it does not supply a bound for Σ|a_j| or assert that b_j is uniformly summable. Gradient increases/decreases are not by themselves kinetic-energy expenditures. This explicitly identifies what would have to be controlled for a stronger cost claim without replacing the open uniform J_r inequality by a purportedly solved alternative.

## 4. Actual N192/N224 signed audit values (continuous fields reconstructed from accepted periodic Fourier snapshots)
The full N192 audit completed, N224 half audit completed. On the N224 half trajectory at t=.06765,.07125,.074175 respectively, κ′ = 7907.9715, 9386.8576, 10740.4530; transport-strain contribution = +5388.8141, +6657.7977, +7853.5364. Transport comm = +1340.2638, +1516.0466, +1651.1084; joint pressure = +1395.0833, +1740.4615, +2025.6966; nonlinear deformation shape = −1696.5660, −3145.1425, −4625.2557; nonlinear rotation shape = +1480.3770, +2617.6955, +3835.3687. These actual sign changes and distinct roles agree with the exact identity, not a monotone single-source claim. H′ remains positive 897324.8→1078105.9; true F₀ nonlinear source increases 21.7357M→33.9555M; joint physical heat grows −1.5272→−2.8924, mixed strain negative −0.2637→−0.6542, mixed pressure positive ~0.0016. No physical shutdown observed. Absolute centroid identity residual ≤2.365e−11, gradient half-dot residual ≤7.63e−6 on terms of order 1e10. These are floating-point reconstructions, not interval certificates. Source run 51639775981; matching primary full-source audit still in progress at writing. All earlier 18 field stock/heat reconstructions already succeeded; the N256/N320 continuation from verified common t=.07305 runs separately (51639966885).

The exact bounds in §§2–3 are independent of these empirical signs. The generic extreme commutator, remaining nonlinear/mixed sources and complete short-response record action are still OPEN. Neither the negative shape episodes nor the pressure contribution can simply be declared paid by the finite kinetic energy clock; the finite normalized transport-action inequality makes that limitation explicit.

Local exact integer compression polynomial check: 96 traceless matrices; 45 positive and 49 negative compression pairings (two zero), all identities passed. This is algebraic, not a physical trajectory certificate.
