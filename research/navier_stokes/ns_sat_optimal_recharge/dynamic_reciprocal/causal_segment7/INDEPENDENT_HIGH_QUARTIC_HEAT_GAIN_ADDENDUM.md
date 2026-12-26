# Addendum: sharp temporal heat gain for very-high quartic channels

26 Dec 2026. **DOKAZANO** stronger conditional very-high channel removal than d8466329f1b974d06ad2055354333540f33b365a. **OPEN** full high quartic upper, no regularity claim. Same disjoint ownership and full J_E/A, ¾D3.

Use prior notation on each actual earlier-to-record window: M=M_i,U=U_i,c_i=M/U, H_i=b_i−a_i≤C (U/M)L_i, L_i=1+logX_i+logY_i; globally bounded K_rec≤K*. Λ=Λ_hi,i=Λ1(c_i/c0)^β, eventually Λ≫√c_i. Heat elapsed τ=s−r≥0. Actual Q integration over a_i≤r≤s≤b_i and last interval s≥d_i. All thresholds fixed on each window. Earlier low-external and low-intermediate groups removed first. No additional use of their costs.

## 1. Outer very-high external leaf or inner very-high leaf with output ≥Λ/2

Prior tail estimates:
```
V∞≲M^(3/4)U^(−1/4), G≲√M,
H∞≲M U^(−1/2)Λ^(−1/2), HG≲M U^(−1/2)/Λ,
q_i=(√c_i/Λ)^(1/2)≤1.
```
High external v_H=e^(-νL_opτ)u_H(r) satisfies the same tail L∞ and H¹ bounds times e^(-νΛ²τ); Fourier L¹ makes this true also with the receiver multiplier w_s≤1. For inner pair with at least one very-high leaf, first-high decomposition yields ||N_insert-hi||₂≲M^(5/4)U^(−1/4)q_i. Its output restriction |k|≥Λ/2 after heat has additional factor e^(-νΛ²τ/4). Use skew transport to move derivative off inserted z as in all prior estimates. Consequently actual quartic magnitude for these disjoint cases ≤C M^(5/2) U^(−1/2) q_i e^(-νΛ²τ/4).

The true double time triangle now satisfies
∫_{a_i}^{b_i} ∫_{max(d_i,r)}^{b_i} e^(-νΛ²(s−r)/4) ds dr ≤4H_i/(νΛ²)
rather than H_i²/2. Therefore normalized contribution ≤
```
C M^(5/2)U^(−1/2)q_i H_i/(U Λ²)
 ≤ C U_i c_i^(7/4)Λ^(−5/2)L_i →0 for β>7/10.
```
No energy-floor assumption, U_i≤U0. High receiver w_s may vanish on very-high support, which only helps.

## 2. Inner very-high external leaf with collapsed output <Λ/2

If one inserted external leaf has |p|≥Λ and intermediate output |k|<Λ/2, then the other has |k−p|≥Λ/2 by triangle inequality. Define exact first-very-high inner partition, then split its output at Λ/2; all previously owned groups disjoint. Both relevant leaf L² tails satisfy ||u_H||₂≤√A/Λ² and ||u_{≥Λ/2}||₂≤4√A/Λ². Full divergence-free Fourier contraction gives pointwise inserted source
```
|Nhat_insert-hi,output-low(k)| ≤ C |k| A/Λ^4, |k|<Λ/2.
```
Here low means below half very-high cutoff, not the previously removed deep-low output; the latter remains excluded if present. Pressure projection pointwise norm≤1. Heat gives
```
||z||₂≤C A Λ^−4 min(Λ^(5/2),(ντ)^−5/4).
∫₀^∞ min(Λ^(5/2),(ντ)^−5/4)dτ ≤ C Λ^(1/2)/ν.
```
Split at τ=1/(νΛ²) to verify (Λ^(5/2)/(νΛ²)=Λ^(1/2)/ν and tail integral same order). Other full v slots use V∞G≤CM^(5/4)U^−1/4, transport integration by parts removes derivative from inserted z. After full time triangle, divide by U:
```
|G_i(this group)|≤C M^(5/4)U^−1/4 · A Λ^−7/2 · H_i/U
 ≤ C U_i c_i^(9/4) Λ^−7/2 L_i→0 for β>9/14.
```
A≤K*M²/U throughout actual window was used. No higher norm/positive floor.

## 3. Very-high inserted intermediate on remaining mid external leaves

All four external leaves now between cutoffs. The actual restricted inner pair N_mid=B(u_mid,u_mid) has true ∇N bound ≤C Z^(1/4)A^(3/4), by projected product rule and H¹/H² interpolation. For |k|>Λ inserted output, heat z tail ≤C M^(7/4)U^−3/4/Λ · e^(−νΛ²τ). Full other v slots bounded V∞G. Time integral H_i/(νΛ²) yields normalized
```
|G_i(very-high inserted)|≤C U_i c_i² Λ^−3 L_i→0 for β>2/3.
```

All constants may depend on fixed ν,K*,initial energies and reference cutoff, not i. Combining the three estimates, common β>7/10 suffices for o(1) per late complete record, hence o(J) cumulative absolute. Previously proved growing deep-low cutoff θ<1/6 and low collapsed intermediate remain disjoint. Thus remaining actual signed linear requirement lies with all external and inserted wave numbers between Λ0(c_i/c0)^θ and Λ1(c_i/c0)^β, θ<1/6, β>7/10. Receiving wave number ~√c_i; this is genuinely sharper temporal localization but still not a proof of comparable-scale interaction or sublinear total. Actual full quartic source in remaining range open. No double-counting or new dissipative debit.
