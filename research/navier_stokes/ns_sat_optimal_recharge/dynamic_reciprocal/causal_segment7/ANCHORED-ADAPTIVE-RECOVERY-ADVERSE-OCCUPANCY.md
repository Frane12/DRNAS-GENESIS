# Adaptive pressure recovery: exact adverse-set characterization and limitation
A quantitative consequence of the seventh bounded allocation. This bounds adverse occupancy, not its full remaining pressure production. No new D3 debit, no assumption of recovery.

## Exact radius ratio (including caps)
Work in the fixed nondimensionalization of the prior note; reference units in its candidate radius must be kept fixed. Write B=L_* s_j^δ Q^-3/2, L_next=min(R_c,B), a=A2/M², M=Z0 Q. At positive Z,A2 the new candidate is B R, where
R²=Q/Z0² (1/a+1/Z).
Hence L_ad=min(R_c,B max(1,R)). If B≥R_c, the old and new radii both equal R_c and the matched strong source vanishes. Otherwise
L_ad/L_next=min(R_c/B,max(1,R)).
At Z A2=0 the fluid is zero and the source vanishes.

For Λ≥1 define the adverse active set A_j(Λ) by B<R_c, L_ad<R_c, L_ad/L_next≤Λ. The cap is inactive there, so
a≥Q/(Z0²Λ²), Z≥Q/(Z0²Λ²).
On the UNION over any number of shells A(Λ), these are the same Q,Z,a and the same threshold. Thus
∫_{A(Λ)}Q dt≤Z0²Λ² min(P*,E0/ν).
In particular |A(Λ)∩{Q≥K}|≤Z0²Λ² min(P*,E0/ν)/K and ∫_{A(Λ)∩{Q≥K}}Q dt→0 as K→∞ by dominated convergence. This gives no prescribed rate for the latter convergence. No sum of shell clocks, no assumption that the time intervals are disjoint, and no inferred time of recovery. The genuinely recoverable cap condition (when B<R_c) is R≥R_c/B, equivalently (Z+a)/(ZA2)≥(R_c/(L_*s_j^δ))².

## Quantitative limit of the available absolute exchange estimates
Let A=L_ad and B_c=R_c on a currently remaining shell. The exact odd-kernel exchange from previous notes gives the complete signed difference in the receiver. After that cancellation, the saturated interpolation estimates are
||δ_z u||₄²≤C min(r² Z^(1/4) A2^(3/4), E^(1/4) Z^(3/4)),
||δ_z Ψ̄||₂≤C min(r Z^(3/4) A2^(1/4), E^(1/4) Z^(3/4)).
For the first saturation use ||u||₄²≤||u||₂^(1/2)||u||₆^(3/2) and energy. For second, ||Ψ̄||₂≤||Dh(u)T_j u||₂+||T_j h||₂≤C E^(1/4) Z^(3/4) by L6×L3 and L² bounded T_j, since ||T_j u||₃≤C E^(1/4)Z^(1/4). Use the old Sobolev derivative estimate for the other branch. The kernel bound |Kμ_Bc−Kμ_A|≤C max(r,A)^−4, its support r≤B_c, and the unchanged strong mask imply
|ℛ_j(still strong)| ≤ C ∫₀^{B_c} max(r,A)^−4 r² min(r² Z^(1/4)A2^(3/4),E^(1/4) Z^(3/4)) min(r Z^(3/4)A2^(1/4),E^(1/4) Z^(3/4)) dr.
This inequality does not discard the preceding exchange; it is a bound only after that signed identity. It is not a lower bound on the actual pressure force.

On a fixed candidate shell r_j>0 with E bounded above and below by positive constants, Z comparable Q, a comparable Q, A2 comparable Q³, the adverse ratio R stays comparable to a constant and A comparable Q^-3/2 (for Q large and fixed B_c). The two saturation radii are comparable Q^-7/8 and Q^-3/4, respectively. Split the positive scalar integral at A, Q^-7/8, Q^-3/4. The first two intervals give O(Q^4 Q^-7/4)=O(Q^(9/4)); the middle interval is O(Q^(9/4) log Q), since its integrand is C Q^(9/4)/r; the outer interval is O(Q^(3/2)Q^(3/4))=O(Q^(9/4)). In fact the middle branch of this scalar envelope is comparable to Q^(9/4) log Q. Consequently this available estimate need not be integrable just from ∫Z and ∫a. It does NOT prove that the actual signed integral diverges, and a sharper estimate exploiting correlations may bypass it.

The limitation can be witnessed in the scalar-clock relaxation: on 0≤t<1, Q=(1−t)^−2/3, Z=Z0Q, a=κQ (κ>0), A2=M²a. Set E(t)=E0−ν∫₀ᵗZ(s)ds, with E0>3νZ0. Then E bounded above and below, ∫Z=3Z0, ∫a=3κ, record monotone, Z'=O(Q^(5/2))≤C Q³. Even the stronger prior weighted coefficient M^-4/3 Z^-2/3 equals M^-2 on this profile. Choose κ sufficiently small if retaining the upper enstrophy differential bound Z'≤−νA2/2+C_*ν^-3Z³ (and Z0 sufficiently large for its coefficient). The adverse ratio is constant and Q^(9/4) is nonintegrable. This is solely an obstruction to deriving integrability of the displayed norm envelope from these scalar clock constraints; this model is NOT an NS solution, not a local pressure witness, not a counterexample to the desired remaining signed bound. No claim is made that other actual fluid-history identities hold on it.

## Remaining source and precise status
On A_j(Λ) and elsewhere the same surviving vector source is I_hi,j applied to ∫(Kμ_Rc−Kμ_Lad)χ_s δ_z u_i δ_z u_j dz, fed through the actual matched receiver. The original source mask and the previously allocated seven pieces are untouched. Adverse occupancy is now rigorously controlled but the signed joint production on arbitrary adverse epochs is not. It cannot be inferred merely from occupancy or the above absolute envelope. Other components of R_rem remain open as before; no global regularity claim.