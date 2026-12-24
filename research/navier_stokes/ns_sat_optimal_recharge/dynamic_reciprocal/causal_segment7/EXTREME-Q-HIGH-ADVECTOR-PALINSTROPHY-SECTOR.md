# Extreme high-advector pressure commutator: actual short-age / palinstrophy sector
24 December 2026. **Exact additional partial closure on smooth finite-energy unforced NS prefixes on R³, ν>0.** No new condition is imposed on the solution. Partition actual times and retain the complement. Together with the previous moderate-q and low-advector closures this uses the same signed pressure term and joint heat once.

Use V=B⁰, d=ν||∇V||²₂, E,Z,D=ν||Δu||²₂, and the original partial record ledger and pairings. Previous result EXTREME-Q-LOW-ADVECTOR-TRANSPORT-CLOSURE split q=q_c+q_e and u=u_l+u_h, leaving precisely the extreme q_e transported by u_h. The velocity cutoff is a divergence-free real multiplier at the same actual time (bounded by one), not an altered fluid. Define E_h=||u_h||²₂/2, Z_h=||∇u_h||²₂, D_h=ν||Δu_h||²₂. These are components of the original quantities, not extra energy or heat.

## 1. A direct spectral-energy estimate without a new norm assumption
For every smooth divergence-free high-input field, splitting its Fourier integral at an arbitrary radius R gives
```
||u_h||∞ ≤ C[r^(1/2) Z_h^(1/2)+r^(−1/2)(D_h/ν)^(1/2)],
||u_h||∞ ≤ C[r^(3/2) E_h^(1/2)+r^(−1/2)(D_h/ν)^(1/2)].
```
These follow respectively from ∫_|k|≤r |k|^−2≤Cr, volume Cr³ and ∫_|k|>r |k|^−4≤Cr^−1, all in dimension 3. Optimizing each independently (when a denominator vanishes the corresponding field is zero) yields
```
||u_h||∞² ≤ C A_h,
A_h=min( (Z_h D_h/ν)^(1/2), E_h^(1/4)(D_h/ν)^(3/4) ).
```
The actual high-input norms suffice. No estimate of ||u||∞ for the whole evolution or presumed suppression of high-frequency transport is used.

The divergence-form pressure commutator identity and L² boundedness of ℒ give exactly as a signed decomposition
```
|⟨V,[u_h·∇,ℒ]q_e⟩|
 ≤ C G_B^(1/2) ||u_h||∞ ||q_e||₂
 ≤ ε d + C_ε ν^−1 A_h ||q_e||₂².
```
This concerns the whole remaining pairing under the original one pressure projection, retaining both signs. The already-closed q_c and u_l q_e portions are not present.

## 2. A new directly absorbable high-advector set
At actual causal age τ=W_t/w_t, w_t>0, take only those remaining times for which τ A_h≤c_ε ν (positive small fixed constant from Young's inequality). w_t=0 has no exposure. Then
```
2W_t |⟨V,[u_h·∇,ℒ]q_e⟩|
 ≤ 2ε W_t d + (1/8)w_t||q||₂²
```
because ||q_e||₂≤||q||₂, with c_ε chosen accordingly. This closes the whole complementary extreme-pressure/high-advector pairing on this actual set, regardless of amplitude q_e or output frequency. Shorter causal age admits a larger actual high-velocity amplitude. It does NOT assert that every trajectory reaches or stays in this set. The earlier partitions and opposite signs remain exactly in the complement.

Bookkeeping: EXTREME-Q-LOW-ADVECTOR-TRANSPORT-CLOSURE left at least 1/4 of original weighted joint heat and 3/4 of the one negative record pressure term −∫w_t||q||₂². Allocate only 1/32 of the original heat (factor 2ε≤1/32), and 1/8 of that pressure term, on the newly selected times. At least 7/32 heat and 5/8 negative pressure remain. No use of the same term twice, no additional physical heat. The selected contribution is absorbed rather than paid from an independent energy budget.

## 3. Quantified physical necessary cost on the bad complement
Where τ A_h>c_ε ν, both alternatives in the minimum exceed the threshold. Thus if Z_h,E_h>0,
```
D_h > c₁ ν³/(τ² Z_h),
D_h > c₂ ν^(7/3)/(τ^(4/3) E_h^(1/3)).
```
The full unforced enstrophy equation Z′=2(P−D) and the standard Sobolev/Young bound Z′+D≤Cν^−3Z³ imply, with M running record and M⁻² nonincreasing,
```
∫₀ᵗ D/M² ≤ 1/Z₀+Cν^−4E₀.
```
Therefore the entire actual bad set B within the still-uncontrolled short-response intervals obeys
```
∫_B M^−2 max[c₁ν³/(τ² Z_h),c₂ν^(7/3)/(τ^(4/3) E_h^(1/3))] ds
 ≤ ∫_B D_h/M² ≤ 1/Z₀+Cν^−4E₀.
```
All disjoint bad episodes and arbitrarily many reactivations are included; no monotonicity of D_h, Z_h or Newtonian strain was assumed. This is a genuine necessary palinstrophy/energy-clock cost to fail the displayed commutator absorption criterion, not a lower count per recharge independent of the scale. In particular it does not bound the unsigned nonlinear remainder on B or establish J_r≤C(1+L²). It explains exactly which combination of high-input velocity amplitude, causal time and gradient burden remains to control. Existing counterexamples to instantaneous damping are unaffected; the actual high-mixed pressure and full nonlinear source still carry both signs.

No new DNS, and no global regularity claim. This result is independent of the numerical Taylor–Green and extreme trajectories.
