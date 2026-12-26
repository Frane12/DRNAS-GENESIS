# Joint signed actual-coefficient and energy-clock selector (26 Dec 2026)

Scope: one smooth, unforced, divergence-free three-dimensional Navier–Stokes trajectory on R³, ν>0, on its existing smooth strip. Not a global regularity theorem. Use the same normalizations as CORE_relative_boundary_cumulative_selector.md: U=2E, Z=||∇u||₂²=||ω||₂², A=||Lu||₂²=||∇ω||₂², L=−Δ, m=A/Z, M(t)=sup_{s≤t}Z(s), a=A/M², X=M/M0; P=⟨N,Lu⟩=∫ω·Sω, S=(∇u+∇uᵀ)/2, G_A=⟨∇N,∇Lu⟩. The previously established clocks ∫Z and ∫a are finite uniformly on finite prefixes; use only their already proved upper bounds. The entire previous J_E/A account and ¾D3 reserve are unchanged.

## 1. Preserve the joint signed source

With R as the earlier orthogonal residual and S_o=⟨N,R⟩, G_A=ell P+S_o. Wherever ell P>0 let r=−S_o/(ell P), η=(1−r)ell/m. On P>0 with nondegenerate Gram (ell≥m>0), exactly
```
G_A/A = (ell P+S_o)/A = η P/Z .
```
In particular η≤0 is favorable without debit. No separate absolute value of either ell P or S_o is introduced. At zero denominators preserve the undivided original source and use the previously proved degeneracy handling; this selector asserts nothing there.

## 2. A second explicit sufficient selector using actual η, not separate source caps

Write C_S for any homogeneous vector Sobolev constant ||f||₆≤C_S||∇f||₂ on R³. Using Frobenius |S|≤|∇u|, incompressibility and Plancherel, ||S||₂≤sqrt Z and ||∇ω||₂=sqrt A. Hölder and the L²–L⁶ interpolation of ω give, directly for the full pressure-projected NS enstrophy source,
```
|P| ≤ ||S||₂ ||ω||₄²
     ≤ sqrt Z · ||ω||₂^(1/2) ||ω||₆^(3/2)
     ≤ C_S^(3/2) Z^(3/4) A^(3/4).
```
Thus with the actual signed coefficient η,
```
G_A/A ≤ C_S^(3/2) η_+ A^(3/4) Z^(−1/4)       (P>0).
```
For a fixed C≥0 define the **fresh** selector (intersect only with the still unpaid ownership complement and with the required prior record gate):
```
η_+ A^(3/4) ≤ C Z^(1/4)(Z+a).
```
On this set the true signed common source is ≤ C C_S^(3/2)(Z+a); integrating over *any* measurable subset of a prefix gives the same finite upper bound C C_S^(3/2)∫₀ᵀ(Z+a). No time regularity of selector boundary or count of visits is required. The selector acts only on the source, not on a differentiated storage. No mask derivative, no endpoint reset, no new physical dissipation, no C4, no minimum wave number, no L∞ Leray bound. It also covers continuous residence and arbitrary accumulated switches. Retain the exact source on the genuinely uncovered remainder.

On the continuous growing-record set M=Z, where P>νA, the selector is equivalently
```
η_+ a^(3/4) Z^(1/4)/(1+a/Z) ≤ C .
```
The exact scalar threshold can be compared with the earlier η_+≤C'/X. For fixed a>0, Z=M→∞ this new threshold for η scales like Z^(−1/4) instead of Z^(−1); this is only an algebraic comparison of sufficient thresholds, NOT proof that the actual flow visits an extra sector or that the new one covers all old selectors. At each point use the union of alternative sufficient tests, with disjoint ownership: the old weighted selector, the older joint Bessel tests, then this new sufficient test only where still unpaid. In particular do not sum overlapping receipts or infer complete coverage.

## 3. Exact continuous record accounting, arbitrary measurable selector

For a smooth trajectory on a compact prefix, M is locally absolutely continuous and nondecreasing. Almost everywhere on {M'>0}, Z=M and M'=Z'=2P−2νA. Hence in the real growing-record set (not the entire sufficient invariant record mask),
```
P/Z dt = ½ dlog M + ν (A/M)dt,
(G_A/A)dt = (η/2)dlog M + νη (A/M)dt.
```
The same identity holds restricted to every measurable subset of this set, including the fresh complement. It has no endpoint cost for switching: the mask is applied to the source measure after the exact signed cancellation. At nodes/plateaux with M'=0 do not assume Z=M or the second identity on the larger mask. Preserve the full NS source there.

This identity also makes the outstanding issue precise: the prior finite clocks ∫Z and ∫A/M² do not directly control the unweighted remainders η dlog M and η A/M. The sufficient selector in section 2 bounds the entire actual joint source on its own domain, not either of these unclosed terms separately. The remaining intersection requires a new proof from the same fluid history. No inference of mandatory return, monotonicity of η, finite number of episodes, or finiteness of D3. The previously established exact outward crossing example remains valid. No claim that a numerical sample proves uniform coverage on R³.
