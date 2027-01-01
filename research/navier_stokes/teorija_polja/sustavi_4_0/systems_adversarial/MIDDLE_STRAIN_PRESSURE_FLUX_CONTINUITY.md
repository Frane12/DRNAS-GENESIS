# Shared pressure and viscous flux: exact continuity of the local three-direction production difference
2027-01-01. Full smooth unforced incompressible R³ NS, ν>0. Follows 1348c4c9, bf32d630, 349b5f57 and refined temporal NEMESIS 3265f8d1. ¾D₃ untouched. GLOBAL REGULARITY OPEN.

## 1. Pressure work in the two local representations is the same globally
A=∇u, S=sym A, O=skew A, H=∇²p, q=tr A²=−∆p, B=A²−(q/2)I, ∂_iB_ij=0. Let P=ωᵀSω and C=−4det S=4λ₂(−λ₁λ₃). Exact algebra O²=(ωωᵀ−|ω|² I)/4, q=|S|²−|ω|²/2 gives
 4 cof S+ωωᵀ = 4 sym B.
With the *same* H, pressure part of D_t C minus pressure part of D_t P is therefore
 4 cof S:H+ωᵀHω = 4 B:H = 4 div(B∇p).
The entire trace of H is kept. R³ integrated under smooth finite-energy decay or periodicity, this divergence cancels exactly, so ∫4cof S:H=−∫ωᵀHω. They are NOT two separate reserves of pressure-driven regeneration. In a true material zone χ, the difference is −4∫∇χ·B∇p. Since div B=0, any spatially constant vector can be subtracted from ∇p, so uniform acceleration cannot contribute to this zone difference. Four masks of de7c6348 sum the exchange to zero; any separate source mask must retain derivatives and the actual canonical p.

## 2. A signed local continuity law with full viscosity
Define G=P−C=(4/3)tr A³=(4/3)div[B(u−c)] for constant-in-space c. Both material derivative laws have identical intrinsic term |Sω|²:
 D_tP=|Sω|²−ωᵀHω+ν(2∆ω·Sω+ω·∆Sω),
 D_tC=|Sω|²+4cof S:H−4νcof S:∆S.
Hence D_tG=−4 div(B∇p)+νV_d, with V_d=2∆ω·Sω+ω·∆Sω+4cof S:∆S. There is also an exact explicit divergence representation of V_d. Differentiate the pointwise Betchov identity by the solenoidal heat variation δu=∆u; then δA=∆A, δB=(∆A)A+A∆A−tr(A∆A)I=:B_h. Because the divergence identity holds for every solenoidal variation, div B_h=0. Therefore
 V_d=(4/3)div[B_h u+B∆u].
Combining, without dropping transport:
 ∂_t G+div[uG+4B∇p−(4ν/3)(B_h u+B∆u)]=0.
This is a genuine signed conservation-law representation of the DIFFERENCE of two nonlinear-production descriptions, not an additional positive energy density. It holds at eigenvalue collisions. It does not forbid large positive and negative signed contributions or prove regularity.

For a real material/active zone χ,
 d/dt ∫χ G =∫G D_tχ+∫∇χ·[4B∇p−(4ν/3)(B_h u+B∆u)].
This is an exact measure of the physical pressure and heat redistribution plus recruitment across a zone. Sum the four material/active masks: all zone boundary/recruitment terms cancel, ∫G=0 at every regular time. No independent physical stock hidden by signed relabeling.

## 3. Actual evolution of the flux tensor, including full 3D geometry
Let L_m=D_t−ν∆. From L_m A=−A²−H, product rule and Cayley–Hamilton (tr A=0), A³=qA/2+(tr A³)I/3:
 L_m B=−qA+(tr A³/3)I−HA−AH+tr(AH)I
       −2ν∑_k(∂_k A)²+ν∑_k tr((∂_k A)²)I.
Thus the true flux F=B(u−c(t)) evolves by
 L_m F=(L_m B)(u−c)−B(∇p+c')−2ν∑_k (∂_k B)∂_k u.
All matrix products and the trace are retained; changing material centers does not reset F. No term has a priori favorable sign. This is a direct place to examine whether a local favorable production discrepancy can be repeatedly renewed by other zones. Summed pressure and viscous exchange are not themselves a cumulative deficit.

Far-source limitation: with actual stress-supported donor separation d>0 from the receiver mask support, |H_far|≤C E_0/d⁵ by b320535f. Hence the instantaneous zone pressure difference |∫4χ B:H_far|≤C E_0 Z/d⁵, and its time integral over any regular prefix ≤C E_0²/(ν d⁵) for fixed d. This uses the same kinetic energy, not extra dissipation. Relative shrinking separation may allow regeneration; this bound does not resolve it.

## 4. Exact local mismatch of pressure action on the same initial field
At (π/2,π/2,π) of 1348c4c9, P=−7, C=+1. Pressure contribution D_tP is −196/9 and pressure contribution D_tC is −16/3. Their difference C−P in the derivative =148/9, exactly 4B:H at that point. Full H trace=6. This is a signed local spatial flux difference, not another pressure or source. Strict signs transfer to compact R³ cutoff fields as before.

DOKAZANO: gap-free continuity law, flux tensor evolution, exact pressure equivalence and material zonal difference. Conditional far-distance sector controlled. OPEN: independent same-fluid bound of near-source regeneration/cumulative signed C; no pointwise or finite-cycle result supplies global regularity. ¾D₃ untouched.
