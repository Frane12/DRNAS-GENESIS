# Global signed redistribution: logarithmic energy storage and moving-record spectral chain
24 December 2026. **Exact cumulative spectral transfer bounds for full smooth unforced 3D NS on R³, ν>0. Not a proof of global regularity.** No restriction on direction of cascade, helicity signs, number of active scales, or reactivation count. Keep the existing pressure–deformation/Gram/transport source ledger and every physical heat allocation unchanged.

## 1. Exact signed triads and all shell energies on one field
Let e(k)=|û(k)|²/2, b=ℙ(u×ω)=−ℙ(u·∇u), T(k)=Re(û(k)*·bhat(k)), with unitary Fourier convention (fixed normalization constants in convolutions). Then
```
∂_t e(k)=T(k)−2ν|k|² e(k),
∫T(k)dk=0,
E′=−νZ, E=∫e, Z=2∫|k|²e, D=2ν∫|k|⁴e.
```
The pressure projector does no work on the velocity at each k because k·û=0. It is not discarded from the actual source/dynamical identities. For arbitrary nonnegative partition θ_j of unity (fixed or moving in time),
```
E_j=∫θ_j e, Z_j=2∫θ_j|k|²e, Π_j=∫θ_j T,
E_j′=Π_j−νZ_j+∫(∂_tθ_j)e.
ΣΠ_j=0, Σ∫(∂_tθ_j)e=0, ΣZ_j=Z.
```
These signed balances include every interior scale/spectral exchange and return flow. Their sum recovers the one physical energy law; summing positive parts instead would destroy the cancellation.

At a complete Fourier triad a+b+c=0, solenoidal complex vectors U_i, the two orderings with shared advecting i yield the signed transfer pair, up to common Fourier factor and ordered normalization,
```
−i (h(k_l)−h(k_j))(k_j·U_i)(U_j·U_l),
```
for a real even receiving weight h. Indeed k_l·U_i=−k_j·U_i. All three exchanges are included before estimating. For helical inputs i k×U_i=λ_i U_i, λ_i=σ_i|k_i|, the full projected inner symmetric pair is (λ_l−λ_j)ℙ(U_j×U_l)/2 in the ordered integral. Summing the three outer positions on the same helical triad multiplies Δ=U_a·(U_b×U_c) by
```
h(a)(λ_c−λ_b)+h(b)(λ_a−λ_c)+h(c)(λ_b−λ_a).
```
With the same common ordered normalization this vanishes for h=1 (energy) and for h(i)=λ_i (signed Euler helicity). No polarization or angular configuration is removed. For h=|k|² the signed Vandermonde is the previously derived cubic enstrophy production factor. A general increasing radial weight has no universal transfer sign; inverse and forward transfers remain. Each shell/threshold flux below is the complete signed sum of these interactions, not sum of individual absolute triad amplitudes.

The physical strain/projection connections remain exactly the earlier whole material equations:
```
D_tG=−G²−K+νΔG,   D_tS=−S²−Ω²−K+νΔS,
D_tω=Sω+νΔω,
(D_t−νΔ)V=N_B+M_B,    V=K⁰+(S²)^0,
G_B′/2=⟨−ΔV,N_B+M_B⟩−∫S:Σ∇V⊗∇V−ν||ΔV||².
```
They are not independent tensor reservoirs: V, S, Ω, K and u all come from one field. Weighted energy transfer identities below do not claim a new cancellation of these local source pairings.

## 2. A nonnegative common storage that telescopes all fixed-scale net transfers
Fix frequency unit K_*>0. Define f(x)=(1+log(1+x))²−1, x≥0; f(0)=0, f′>0, f″=−2 log(1+x)/(1+x)²≤0, f(x)≤2x. Let h(r)=f(r²/K_*²) and
```
S_log(s)=∫ h(|k|) e(k,s) dk≥0,
Π(K,s)=∫_{|k|>K} T(k,s)dk.
```
By layer cake h(|k|)=∫₀^{|k|}h′(K)dK. The exact weighted energy equation is S_log′=∫hT−νZ_log, Z_log=2∫|k|² h e. Equivalently for any threshold,
```
∫₀ᵗ Π(K,s)ds = E_{>K}(t)−E_{>K}(0)+ν∫₀ᵗ Z_{>K}.
```
The time integral here must be performed with its actual signs FIRST. Taking the absolute value of this *net* threshold transfer only afterwards and integrating over all thresholds gives
```
∫₀^∞ h′(K) |∫₀ᵗ Π(K,s)ds| dK
 ≤ S_log(t)+S_log(0)+ν∫₀ᵗ Z_log(s)ds.
```
This uses the SAME physical viscosity νZ weighted for analysis; it is not an extra source of dissipation. It gives a common nonnegative storage whose interior transfers telescope through an arbitrary sequence of disjoint time segments/recharges, including reverse fluxes.

Now prove the right-hand side has the required order, **without bounding number of scales or episodes**. By concavity of f and Jensen with probability measure e/E,
```
S_log(s) ≤ E(s) f(Z(s)/(2K_*² E(s)))
         ≤ C(u₀,K_*)(1+L(t))²   for s≤t.
```
This needs no E≥E_min>0: writing e_ratio=E/E₀∈(0,1], log(1+C M/e_ratio)≤log(1+C M)+|log e_ratio| and e_ratio(log e_ratio)² is bounded. Trivial zero-energy case follows by continuity. For the weighted dissipation apply Jensen instead to probability |k|²e/(Z/2):
```
Z_log≤Z f(D/(ν K_*² Z)).
```
Put A=D/M²≥0. Since log(1+xy)≤log(1+x)+log(1+y), log²(1+y)≤C y for y≥0, and M=Z₀ exp L,
```
Z f(D/(ν K_*² Z))
 ≤ C Z [1+log(1+M²/(νK_*²))]² + C A.
ν∫₀ᵗ Z_log ≤ C(u₀,ν,K_*)(1+L(t))²
```
by the same actual energy clock ν∫Z≤E₀ and previously proved ∫D/M²≤C(u₀,ν). Thus
```
∫₀^∞ h′(K)|∫₀ᵗ Π(K,s)ds|dK ≤ C(u₀,ν,K_*)(1+L(t))².
```
This is a genuine bound on cumulative NET nonlinear energy redistribution across **all** fixed wave-number thresholds, after exact signs cancel in time and all triad fluxes are grouped. A finite cutoff is unnecessary. The energy chain can cycle back, but its net spectral redistribution in this logarithmically growing weight stays within the stated bound. This is not a bound for ∫₀ᵗ|Π| before time cancellation, or for the positive work of an arbitrarily oscillating single triad.

## 3. Stronger uniform moving-record scale ledger and absolute weighted flux
Let K(s)=K_* M(s)/Z₀ and let h_rel(r)=f(r²). Define common adaptive storage S_rel(s)=∫ h_rel(|k|/K(s)) e(k,s). For each relative radius r≥0 its actual moving-threshold energy E_{>rK(s)} obeys
```
d E_{>rK(s)}/ds = Π(rK(s),s)−ν Z_{>rK(s)}−boundary_loss_r
```
in the distribution/approximation sense. The boundary loss is nonnegative because K is nondecreasing. This is a changing classification of stock, not physical dissipation. The opposite sign occurs in the complementary low family. Integrating across r, the weighted boundary correction B_rel is exactly
```
B_rel=−∫₀ᵗ∫ e ∂_s h_rel(|k|/K(s)) dk ds.
```
As h_rel(x)≤2x², and f′≤2, using Z≤M and the actual weighted D clock:
```
0≤S_rel(s)≤Z/K²≤C/M(s),
ν Z_rel≤2D/K²,
0≤ B_rel≤2∫ Z/K² dL≤C(u₀,K_*).
```
Here dL integrates from the running record, including flat stretches (zero boundary increment); ∫ dL/M≤1/Z₀. Thus the same layer-cake/telescoping argument yields a **uniform** bound
```
∫₀^∞ h_rel′(r)|∫₀ᵗ Π(rK(s),s)ds| dr≤C(u₀,ν,K_*).
```
In fact the previous Palinstrophy Recharge Cost proof supplied ∫ M⁻²||a||₂||b||₂≤C, where a=−Δu. Therefore
```
∫ h_rel′(r)|Π(rK,s)|dr ≤ ∫ h_rel(|k|/K)|T(k,s)|dk
                       ≤ 2 K(s)^−2 ||a||₂||b||₂.
∫₀ᵗ∫₀^∞ h_rel′(r)|Π(rK(s),s)|dr ds ≤ C(u₀,ν,K_*).
```
This second estimate takes magnitude only AFTER grouping the actual instantaneous signed flux at each threshold, then sums all relative thresholds and times. It strengthens the previous weighted separated-shell action by an explicit spectral chain integration; no cascade direction assumed. The adaptive stock and fixed-log stock are alternative mathematical weights of the same fluid energy, not extra physical reservoirs or extra heat to spend on V.

## 4. What is and is not closed for the global regularity target
The new common nonnegative energy storage S_log provides an actual O(1+L²) **global cumulative NET redistribution** bound across all fixed scales. The relative-record ledger additionally bounds a truly time-absolute, but record-weighted, chain flux. Both allow arbitrary internal reversals, intermediate reservoirs and overlapping recharges, and neither uses the remaining V-heat or negative q² pressure credits a second time. These are not new independent energy sources. In particular these bounds plus ν∫Z≤E₀ constrain the physical kinetic energy flux. They do not prove that the *extreme tensor source* ⟨V,N_B+M_B⟩ or the actual J_r is bounded by the same weighted action. The pressure projection, strain and rotation can still create an extreme gradient concentration while cycling small amounts of kinetic energy. As a basic algebraic caution (not an NS trajectory), a packet of energy 1/R at frequency R has log-square stock tending to zero but enstrophy of order R. Thus no inequality that controls the entire extreme action by S_log alone follows merely from finite energy, even though its actual net transfer is now bounded. The record energy lower price and fractional palinstrophy clock remain unchanged; the remaining high-output joint nonlinear source and mixed history still need a signed bound in the original J_r ledger. No claim of global regularity.

## 5. Verification
The Fourier triad algebra must be checked on actual complete helical channels, not a directional model. An independent read-only audit of existing fields is being prepared for this purpose; it must verify the global energy/helicity transfer residual, full retained pressure projection, shell sums and actual provenance. No additional physical trajectory is generated by this analytic result. Periodic finite-sequence numerical verification is distinct from the full R³ inequalities above.
