# Extreme short-response: clipped joint nonlinear feeding and mixed-viscosity source sectors
24 December 2026. **Uniform partial closure on smooth finite-energy unforced NS prefixes on R³, ν>0. Not a proof of global regularity.** No assumed transition to long response. Preserve all earlier signed cancellations and the 50% minimum joint gradient reserve remaining after the long-response split.

## 1. Exact extreme-storage rate, raw vs classification
Let B⁰=K⁰+(S²)^0 and write b=B⁰, d=ν||∇b||₂². The already established full equation is (D_t−νΔ)b=N_B+M_B. Let A(s)=a_*M²(1+L)² be the same increasing physical amplitude threshold as in ANISOTROPIC-GRAM-CAUSAL-FEEDBACK. The radial excess map X=(1−A/|b|)_+ b is the gradient of (|b|−A)_+²/2 with respect to b. Its exact whole-domain rate for sufficiently regular fields (or smooth convex approximation) is
```
d/ds ∫ (|b|−A)_+²/2
 = ⟨X,N_B+M_B⟩ − ν∫∇X:∇b − A′∫(|b|−A)_+ .
```
Advection integrates to zero by incompressibility. The matrix derivative of the radial excess map is symmetric with eigenvalues in [0,1], hence ∇X:∇b≥|∇X|². This is a portion of the one joint heat, NOT a new heat resource. The last term is precisely movement of the threshold, not physical dissipation. The corresponding Gram rate is obtained by pairing the already derived material Gram tensor equation with its radial excess; its heat cannot be independently used to pay b. The pure left/right skew rotation leaves the singular values invariant and affects Gram through the relative orientation square only. This gives the raw extreme rate without discarding pressure and mixed viscosity.

## 2. A general endpoint estimate for signed localized source pairings
Let Y=b or Y=ℒ* b, where ℒ=(∇²−IΔ/3)(−Δ)^−1. The pressure projection identity ℒ*ℒ=(2/3)I gives ℒ*b=(2/3)q+ℒ*(S²)^0. Since q,S² are L¹ with norm ≤CZ, each Y satisfies ||Y||_{1,∞}≤C Z. Also ||Y||₆≤C||∇b||₂ by the homogeneous Sobolev inequality and L² boundedness of the multiplier. On R³ these are actual continuum estimates.

Suppose a scalar or tensor source F, arising by a bounded cutoff of the actual local nonlinearity, satisfies
```
||F||∞ ≤ C Λ³,       ||F||₁ ≤ C Λ Z
```
for some Λ>0. The signed pairing remains the exact original pairing on its selected part. For any ε>0 choose b0=Λ² and b1=max(b0,C_ε ν^(−3/5) Λ^(9/5) Z^(2/5)). Split only the proof of its magnitude into |Y|≤b0, b0<|Y|≤b1, |Y|>b1. Low: b0||F||₁≤CΛ³ Z. Middle: weak-L¹ layer cake gives ∫|Y|1_{b0<|Y|≤b1}≤C Z(1+log(b1/b0)). High: Hölder with the support measure ≤CZ/b1 and Sobolev yields
```
|∫_{|Y|>b1} Y:F| ≤ C Λ³ (Z/b1)^(5/6) ||∇b||₂
 ≤ ε ν ||∇b||₂² + C_ε ν^(−1) Λ⁶ (Z/b1)^(5/3)
 ≤ ε d + C Λ³ Z.
```
Consequently the finite combined selected pairing satisfies
```
|⟨Y,F⟩| ≤ ε d + C_ε Λ³ Z [1+log(b1/b0)].
```
No use of the already-spent quarter; the epsilon budget will be assigned only below. This weak-L¹ endpoint avoids losing an extra power of the record when bounding this clipped source. The estimate is for the selected source, not a bound for uncut arbitrary nonlinear feeding.

## 3. Apply to physically simultaneous strain, rotation, and pressure sources
Use a smooth scalar mask χ∈[0,1] supported where |G|≤CΛ and |K|≤CΛ², equal to one on the corresponding smaller thresholds. This selects the actual local cubic products (all signs) together, rather than prescribing independently bounded tensors. For the cubic/rotation terms, |χ G³|≤CΛ³ and their L¹ norms ≤CΛ Z. For the pressure products,
```
||χ S K||∞≤CΛ³,
||χ S K||₁≤||S||₂ ||1_{|K|≤CΛ²}K||₂≤CΛ Z
```
because entire K is weak L¹ with bound CZ. The same holds for contractions and anticommutators. Apply §2 to both exact tests b and ℒ*b, for the four local/projection groups −2tr G³, −2 S:K under ℒ, and −{S,S²+Ω²+K}^0. Thus the original pressure exchange is selected with **one common mask** in both its pairings; the previously proven K⁰-only cancellation is an exact cancellation in their TOTAL including the complement, not a separate credit to spend on χ. Advection/transport commutator is not discarded or asserted small; it stays in the remaining full source. Keep all earlier full-domain signed identities. No artificial PDE cutoff is introduced.

Set Λ=Λ_* (M/Z₀)^(8/9)(1+L)^(7/9). Since Λ≥Λ_* and Z≤M, log(b1/b0)≤C(u₀,ν,ε)(1+L). The short-response set from the preceding paper has W_t/w_t<C_* ν^−1 (Z/A)^(2/3); thus W_t≤Cν^−1 Z^(2/3) M^(−10/3)(1+L)^(−4/3), and on this set
```
W_t Λ³ Z(1+L)
 ≤ C(u₀,ν) Z(1+L)²,
```
since Λ³∼M^(8/3)(1+L)^(7/3) and Z^(2/3)≤M^(2/3). This exponent arithmetic is decisive: it closes actual local/projection nonlinear source amplitudes up to Λ~M^(8/9)(1+L)^(7/9), even if the receiving b is extremely large. It does NOT rely on a later long response. The whole source pairing selected by χ, integrated with W_t over the short-response set, is bounded by an arbitrarily small fixed fraction of the joint gradient plus C(u₀,ν,ε)(1+L(t))² via ν∫Z≤E₀.

Allocation: the one partial pressure-square ledger has factor 2 before ∫W_t(N−d/4+m). After high receiving and long-response sectors ≥(1/2)∫W_t d remains. Choose ε small for the entire selected bundle so that factor 2 spends exactly AT MOST (1/8)∫_{short}W_t d. At least (3/8)∫W_t d remains unallocated; no repeated treatment of that bundle by the previous generic commutator estimate. The original signed term and complement are kept as the exact decomposition. No physical loss is counted twice.

## 4. A separate mixed-viscosity sector with NO additional joint heat allocation
The full mixed pairing is −2ν⟨ℒ*b,Σ_j tr((∂_j G)²)⟩−2ν⟨b,Σ_j((∂_j S)²)^0⟩. Select the same space-time mask on both tests supported where |b|+|ℒ*b|≤B_*(s), with B_*=b_* (M/Z₀)^(2/3)(1+L)^(10/3). The selected signed term satisfies
```
|m_sel|≤C B_* D,  D=ν||∇ω||₂²=ν||∇G||₂².
```
No sign of this mixed term is assumed. The omitted complement remains exactly in the ledger. The existing enstrophy equation Z′=2(P−D) and usual Sobolev/Young bound P≤D/2+Cν^−3 Z³ give Z′+D≤Cν^−3 Z³. Because M^−2 is nonincreasing,
```
∫₀ᵗ M^−2 D ≤ Z₀^−1+Cν^−3∫₀ᵗ Z ≤ Z₀^−1+Cν^−4 E₀.
```
This follows by integrating the Z′ term by parts: −∫ Z d(M^−2)≥0 and its initial boundary is −1/Z₀. On the short-response set W_t B_*≤C(u₀,ν) M^−2(1+L)². Hence
```
|∫_{short} W_t m_sel| ≤ C(u₀,ν)(1+L(t))².
```
This controls the actual moderate-test mixed-viscosity source, independent of resolution, number of recharges, and without buying it with another portion of d. The bound on ∫M^−2D is a mathematical consequence of the actual energy clock and enstrophy inequality, not a subtraction of a second physical dissipation from the already signed ledger. The original Ddμ term is unchanged.

## 5. Precise status
These are two additional genuine short-response sectors proven bounded, and the exact moving-threshold rate distinguishes physical extreme storage production from classification. They do not prove that the *extreme* uncut source or the high-test mixed source can always be paid. The generic nonlocal transport, the remaining high-amplitude coupled nonlinear source, high-test mixed diffusion, and extreme linear exposure in short-response times remain open. The record energy lower bound is retained unchanged. No new conditional criterion is claimed to resolve the original question, and no universal delayed self-brake is inferred. The prior 50% joint reserve is accounted once; after the new chosen 1/8 allocation at least 3/8 of the original joint weighted heat remains. The exact matrix and CORE finite tests remain mandatory regressions; this partial bound follows analytically from the full equations and standard functional inequalities, not simulations.

Exact rational exponent audit: all six identities for M, log, and endpoint Young exponents passed using fractions. The accompanying read-only N224 postprocessor was smoke-tested on a known periodic helical shear, yielding Gram anisotropy squared 1/24 and orientation residual ~1.4e−17; this does not certify the forthcoming full-field audit.
