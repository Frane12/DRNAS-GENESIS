# Off-diagonal high pressure input versus scalar receiver: exact comparable-band closure
A genuine new bounded subshare of the actual remaining homogeneous scalar strong pressure source. It removes pressure INPUT frequencies at least twice the current receiver upper threshold, using exact Fourier support separation and two derivative tails. This is stronger than the old Schwartz high-input cutoff when its threshold exceeds twice the receiver cutoff. No D3 debit.

## 1. Actual masks and exact frequency separation
Keep all previously allocated scalar/traceless, pair-radius, source-radius, low/high RECEIVER and low/ultrahigh INPUT sectors. On the actual remaining homogeneous scalar component, receiver T_j (either original full increment or retained high constant) is additionally restricted to Λ_j<|k|<K_new. Let g_band be the true full Poisson gradient projected to original surviving high input with |ξ|≥2K_new, within the previously remaining |ξ|<H_j and above its newly expanded low input B_j. If no such band, nothing is allocated. All projections scalar even and contractive on L²; T_j uniformly bounded and commutes with spatial derivatives. Since receiver support lies strictly below K_new, the second pressure pairing is EXACTLY zero:
⟨h,T_j g_band⟩=0.
For the first pairing, split the actual matrix Dh(u) into Fourier frequencies below K_new and at/above K_new. Product of the low-frequency Dh with g_band has no frequencies strictly below K_new (triangle inequality for convolution support). Thus
⟨Dh(u)g_band,T_j u⟩ = ⟨(P_{≥K_new} Dh(u)) g_band,T_j u⟩.
Boundary sets measure zero; justify by smooth Fourier truncations in L² and products in L1. No claim of sign or vanishing of the surviving high-high product.

## 2. Two derivative tails plus genuine projected-field Agmon bound
The original h=|u|u has |Dh(u)|≤C|u| and bounded weak D²h, hence Dh(u)∈H¹ with ||∇Dh(u)||₂≤C√Z. Thus ||P_{≥K_new}Dh(u)||₂≤C K_new^-1√Z. The actual Poisson Hessian gradient norm, before masks and then by L² projection, obeys ||∇g_band||₂≤C Z^(1/4) A2^(3/4); therefore ||g_band||₂≤C K_new^-1 Z^(1/4) A2^(3/4).

For receiver f=T_j u its derivative norms are ||∇f||₂≤C√Z and ||∇²f||₂≤C√A2 by Parseval. The R³ homogeneous Agmon inequality
||f||∞≤C ||∇f||₂^(1/2)||∇²f||₂^(1/2)
follows directly by splitting Fourier absolute integral at frequency R: low part ≤C R^(1/2)||∇f||₂ (integral |k|^-2 on ball), high part ≤C R^-1/2||∇²f||₂ (integral |k|^-4 outside ball); optimize R, trivial zero cases. Thus ||T_j u||∞≤C Z^(1/4)A2^(1/4) with no sharp cutoff Lp assumption. Apply Hölder to the exact surviving product:
|⟨(P_{≥K_new}Dh(u))g_band,T_j u⟩|≤C K_new^-2 Z A2.
This bound applies to each of the retained scalar receiver components and their original fixed coefficients.

## 3. Shared adaptive clock, exact actual allocation
On nonempty actual surviving band, the adaptive cap identity of ANCHORED-JOINT-SCALAR-MIDDLE-CAPS.md gives K_new=K_*s_j^-δ/d_eff, d_eff=max(Q^-3/2,d), d²=(Z+a)/(ZA2), a=A2/M². If d_eff=d, d_eff² ZA2=Z+a. If d_eff=Q^-3/2, then d_eff² ZA2=Z0² (Z/Q)a≤C a. Hence in either case
|P_j(off-diagonal input)|≤C s_j^(2δ)(Z+a).
Sum j before applying known finite energy and weighted palinstrophy clocks. This is an absolute bound on the new band, not an assumed future compensation, no separate use of D3.

This bound was derived on FULL true input pressure g_band. To isolate exactly the same new off-diagonal input share of the actual remaining strong source, subtract old far SOURCE and seven anchored source allocations restricted to identical input selector, actual middle receiver and pair complement, all previously absolute bounds valid after further L² projections. Previous newly closed low and ultra-high INPUT bands are excluded by construction (not double counted). Adaptive receiving pair and output bands are excluded likewise; previously signed low receiver is not restricted or estimated again. No masked source is treated as bandlimited before the source subtraction and no multiplier commutation with its stress mask. The diagonal zero and convolution support argument apply only at the unmasked full input stage where those are actual Fourier supports.

## 4. Updated middle obligation
After this removal, actual remaining matched scalar pressure input satisfies B_j<|ξ|<min(H_j,2K_new), with original high-input mask, receiver Λ_j<|k|<K_new, pair shell r_j>R_pair and source kernel (Kμ_Rc−Kμ_Lad)χ_s. In particular on nonzero remaining source, L_ad K_new=L_*K_* gives L_ad |ξ|<2L_*K_*; pressure input now has an actual comparable cap tied to the source smoothing scale and receiver upper threshold (not literal source support). This does not impose that |ξ| and |k| are comparable pointwise; that remaining phase-coherent scalar pairing is open. Other nonhomogeneous/variable-center masks, geometric and mixed obligations untouched. No global proof; exactly one reserved ¾D3 whole.