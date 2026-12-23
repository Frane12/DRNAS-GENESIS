# YOYO high-pressure cross with delayed viscous response

Exact partial closure of the surviving high-output pressure term by spatial IBP against the FULL vorticity. Independent NEMESIS review, full smooth unforced NS on R³, same data class and history reference as earlier notes. Local only, pending consolidated commit. No new DNS and no global regularity claim.

Notation: E=||u||²/2, Z=||ω||²/2=||∇u||²/2, D=||∇ω||²=||Δu||², M=sup_{s≤t} Z(s), A=M^−4/3 Z^−2/3, ∫Z≤C_E, ∫AD≤C_D. a=α_+, r=|ω|, s=r², W4=∫r²a⁴. Same K-only clipped ledger as previous notes: χ C_K dτ≤δ^-2 M^-4dt. Prior remaining W4/24 and half of ν∫sa|∇a|² inside χ C_K. Pressure P here is physical field p, and retains exact pressure Poisson identity. For current remainder p_R below, specifically the leftover c×c high-output pressure after previous disjoint low-output/remote/angular masks. **Do not add the original Hessian residual to its IBP expansion.**

## P. Actual material acceleration and pressure-gradient clock

Elementary homogeneous Fourier splitting / Agmon gives ||u||∞≤C||∇u||₂^1/2||Δu||₂^1/2: split ||û||₁ at R, upper by C(R^1/2||∇u||₂+R^-1/2||Δu||₂), choose R=||Δu||₂/||∇u||₂. Hence
||u·∇u||₂²≤C Z^(3/2) D^(1/2).
A times that equals (AD)^1/2 Z^1/2 (Z/M)^(2/3) up to C. Time Cauchy gives
∫ A||u·∇u||₂² dt≤C √(C_D C_E).
Since the Leray projection and its orthogonal complement have norm one in L², the exact pressure gradient −(I−P)(u·∇u) obeys the same bound. Also
u_t=νΔu−P(u·∇u),   D_tu=νΔu−∇p,
so ∫A||u_t||₂²≤2ν²C_D+2C√(C_D C_E), and the pressure gradient is orthogonal to Δu. The actual Lagrangian material acceleration has exact squared budget
∫A||D_tu||₂² =ν²∫AD+∫A||∇p||₂² ≤ν² C_D+C√(C_D C_E).
This is uniform before any candidate first singularity; does not bound maximum acceleration at a point or imply regularity. For volume-preserving smooth flow map X, any disjoint intervals I_j=[s_j,t_j] obey the actual particle-velocity increment cost
Σ ||u(t_j,X(t_j,·))−u(s_j,X(s_j,·))||_{L²(da)}² / [(t_j−s_j) M(t_j)^2] ≤ ν² C_D+C√(C_D C_E).
Indeed A^−1=M^(4/3) Z^(2/3)≤M²; apply weighted Cauchy along same trajectories and volume preservation; sum disjoint intervals only. This controls a whole-fluid acceleration history (not pointwise extreme or independent shell cost), and weight M can increase.

## Q. The actual high-output masked pressure gradient has a finite weighted clock

Use the prior fixed physical lag reference for pressure/turn, c=P_high(u−v), where v is the exact affine propagated reference with current proved direct source split. Let Z_c=||∇c||²/2, D_c=||Δc||². The preceding fixed-lag estimates yield Z_v≤C M pointwise (late from Z(t−h0) plus h0^-1∫Z; early from initial norms), ∫Z_v,∫D_v finite. Consequently Z_c≤C M, ∫Z_c≤C(C_E+∫Z_v), ∫M^-2D_c≤2C_D+2Z0^-2∫D_v (M^-2≤A). The p_R source is the exact complement of disjoint symmetric Fourier masks and p_R is real. It need not obey a standard Calderón–Zygmund Lp estimate as a masked convolution; we do NOT use one.

Divergence-free structure q_cc=∂ij(c_i c_j), followed by |k|^-2 and gradient, gives
|∇p_R_hat(k)|≤(2π)^−3 |k| (|ĉ|*|ĉ|)(k).
Let scalar g=F^-1|ĉ|, real even, with derivative L² norms identical to c by Plancherel. Then ||∇p_R||₂≤||∇(g²)||₂≤2||g||6||∇g||3≤C Z_c^(3/4)D_c^(1/4) by homogeneous Sobolev and interpolation. Therefore
∫ M^-2||∇p_R||₂² ≤ C(∫M^-2 D_c)^(1/2)(∫M^-2 Z_c³)^(1/2)
≤ C (2C_D+2Z0^-2∫D_v)^(1/2)(∫Z_c)^(1/2)
with fixed initial-data/reference-dependent factor from Z_c≤C M. All-time, infinite modes, no rate of high-frequency tail assumption; does not control Hessian pointwise.

## R. Close one actual historical cross of the surviving high-pressure residual

Let ℓ=Δu. The exact vector identity (ω·∇)ω=∇(s/2)+ω×ℓ follows from curlω=−Δu and divω=0. Spatial IBP without masks in physical space yields
−∫a² ωᵀ H_{p_R} ω
=∫ s a ∇a·Jξ ∇p_R − (1/2)∫s a² Δp_R + ∫ a²(ω×ℓ)·∇p_R,
where Jξ=2ξξᵀ−I, ξ=ω/r on r>0, and Jξ is a reflection of norm one (define arbitrarily at r=0, weighted contributions vanish). Derive first term by differentiating a², using divω=0, then integrating ∇s/2 against a²∇p_R; the −a s∇a·∇p_R part combines with 2a(ω·∇a)(ω·∇p_R) exactly. Weighted quantities are locally Lipschitz in smooth (ω,S), interpreted in weak chain/IBP, zero-sets contribute a.e.; strong Sobolev data and cutoff approximation justify no boundary term. No time derivative of pressure mask/reference.

Use now the separate adaptive gradient reference b_g and recent c_g from prior exact gradient ledger. These need not equal the fixed-lag c used for p_R, because only one original pressure term is being expanded. Split ℓ=ℓ_b+ℓ_c exactly, ℓ_b=Δb_g. As in earlier g_b estimate, ||ℓ_b||∞²≤C_b(M/Z0)² (Fourier second derivative). Then
|∫ a²(ω×ℓ_b)·∇p_R|≤√W4 ||ℓ_b||∞ ||∇p_R||₂.
The original K rate contains χ C_K/2 times this integral. With x=√W4, y=||ℓ_b||∞||∇p_R||₂,
xy/2≤x²/96+6y², exactly (x/√96−√6 y)²≥0.
Spend only W4/96 of the already remaining W4/24. The extra cumulative debit is
6∫χ C_K ||ℓ_b||∞²||∇p_R||₂² dτ
≤ 6δ^-2 C_b Z0^-2 ∫M^-2||∇p_R||₂² dt,
finite by Q. Thus this cross is actually removed from the high-pressure remainder even when its pressure output is arbitrarily high, by viscous control of the historical/low Δu factor. Remaining stock loss W4/32, which retains j_rec/64 on advancing records by earlier W4/6→j_rec/12 coercivity. The previously retained half-angle term is entirely unspent here. No duplicate spending of the older W4/8 and no inferred sign of the actual cross.

The other terms of this exact replacement, ∫s a ∇a·Jξ ∇p_R, −∫s a² Δp_R/2, and ∫a²(ω×ℓ_c)·∇p_R, remain signed and open. Turning and both recent high gradient tensors remain open. No original p_R Hessian term should be counted in addition to this expansion. In particular Δp_R is NOT the full local Poisson source; the tempting negative rotational reserve −a²r⁴/4 from full p is not available in this masked remainder. A full-p alternative would require replacing the previous pressure partition, and proving a new ledger before using that reserve. No claim that these closed pieces guarantee eventual compensation of generic high-frequency residual through arbitrary recharges.

## S. Recover the exact negative rotational reserve with the correction explicitly paid

Further independent NEMESIS refinement. Contrary to simply treating masked Δp_R as the full Poisson source (which is invalid), one CAN use the full local physical rotation term by recording the correction. Define p_cl=p−p_R as the sum of all already paid pressure pieces: b-containing source of fixed-lag reference, low output, remote wedge, angular wedge. All are exact disjoint pressure pieces. Write q=−Δp=|S|²−s/2, q_cl=−Δp_cl and −Δp_R=q−q_cl exactly. Then the Poisson term of R including its original χ C_K/2 coefficient is
+(χ C_K/4)∫ s a² |S|² − (χ C_K/8)∫s² a² − (χ C_K/4)∫ s a² q_cl.

The last correction is a new, distinct term in the exact identity; **charge it explicitly**. For the already bounded low-output/far/angular pieces |q_cl,i|=|tr Hp_cl,i|≤3||Hp_cl,i||op, giving a correction cost at most 3/2 times those pieces' prior absolute pressure Hessian caps (since original χ C_K/2 becomes χ C_K/4 times trace). For the b-containing source use its original direct L9/2 bound C B_b[Z^(1/12)D^(5/12)+Z_v^(1/12)D_v^(5/12)] and same cutoff-independent K Hölder clocks; no need to identify the constant with the Riesz Hessian bound. All additional correction costs finite without spending W4, angle, or rotational reserve. The already paid original pressure Hess contributions stay in the identity. Paying the correction separately accounts for the two distinct factors; it is not claiming the prior cap pays both for free.

Now split |S|²=|S_b|²+2 S_b:S_c+|S_c|² using the same fixed-lag reference as pressure. The b-containing strain-square terms have absolute bound C B_b(|S_b|+|S_c|) in L9/2, exactly the prior turning mixed estimate with the orthogonal projection omitted; Hölder and existing clocks give another finite, explicitly separate debit. Leave the pure recent |S_c|² term. Thus a genuine nonpositive rotational quartic reserve −(χ C_K/8)∫a²r⁴ is recovered in the exact remaining signed budget. No assumed universal relation between strain and vorticity is used; local linear solenoidal jets allow arbitrary trace-free symmetric strain at fixed ω, so this reserve cannot simply be declared dominant pointwise.

Final post-IBP ledger retains W4/32, half the true ∇a loss, and this explicit rotational loss, and has additionally paid all pressure-history Δu cross and mixed strain-square/correction terms as above. Open recent terms: (χ C_K/2)∫sa∇a·Jξ∇p_R, (χ C_K/2)∫a²(ω×ℓ_c)·∇p_R, (χ C_K/4)∫sa²|S_c|², plus remaining turning and recent viscous tensor terms. All original pressure Hess terms have been either paid or replaced; no duplicate of the original p_R term. This is an exact new reserve, NOT yet an absorption of the open recent terms. The price of recovering reserve is finite extra correction debit, not an unexplained sign or free energy. The tempting proof of dominance remains open.
