# Strong compact pressure: palinstrophy-paid extension of the exchange radius
25 Dec 2026. A fifth nonoverlapping bounded portion of the actual unweighted projected critical pressure source. The earlier four source allocations remain unchanged. No use of the reserved ¾D3.

## 1. Available time-integrated norm
Use the normalization and constants of ANCHORED-STRONG-SOURCE-EXCHANGE-ENLARGED-MICRO.md. Write A2=||Δu||₂², M=Z0 Q, Q≥1 and Z≤M. The already established WEIGHTED-PALINSTROPHY-CLOCK.md derives a finite integral of M^(−4/3) Z^(−2/3) A2 from the full enstrophy inequality and energy identity, before any D3 bound. Since Z≤M, this coefficient is ≥M^−2. Thus P*=∫ A2/M² dt is uniformly bounded on every smooth prefix by that existing clock. This is the same fluid history. At zero enstrophy the solution is trivial, as in the original proof. Constants for alternate factor-of-two enstrophy normalization merely change C.

## 2. New derivative estimate for the actual receiver
Keep the original shell-only scalar/traceless receiving T_j and high scalar constant T_j, the input-adjoint projection I_hi*, and Ψ̄=I_hi*[Dh(u)T_j u+T_j h(u)] exactly as in the preceding note. There is NO assertion about Lp boundedness of the sharp Fourier projection: all projections are used in L² only. From the actual multiplier inequality and Parseval,
||T_j u||₂≤C r_j√Z, ||∇T_j u||₂≤C√Z.
Homogeneous Sobolev on R³ then gives ||T_j u||₆≤C√Z, and interpolation yields ||T_j u||₃≤C r_j^(1/2)√Z. Also ||∇u||₆≤C||∇²u||₂=C√A2 by homogeneous Sobolev and Parseval. Since ||D²h||≤C a.e., the product derivative term obeys
||∇Dh(u) T_j u||₂≤C ||∇u||₆||T_j u||₃≤C r_j^(1/2)√(Z A2).
The other terms obey ||Dh(u)∇T_j u||₂+||∇T_j h(u)||₂≤C G0√Z. Therefore
||∇Ψ̄||₂≤C(r_j^(1/2)√A2+G0)√Z.
This replaces only the previous derivative estimate in the NEW still-open component. No D²h derivative beyond the earlier bounded weak D²h is required.

## 3. Exact extension of only the remaining strong source
As before s_j=r_j/R0≤1, δ>0, L*≥√2 l*, old source micro l=l* s^δ Q^−5/2, R_c≥l. The previous strong exchange radius is L=min(R_c,L* s^δ Q^−3/2 (1+sQ)^−1/2). Define
L_new=min(R_c,L* s^δ Q^−3/2 (1+sQ)^−1/4).
Then l≤L≤L_new≤R_c. Only split the STILL OPEN old strong source:
(Kμ_Rc−Kμ_L)χ_s d_i d_j
= (Kμ_Lnew−Kμ_L)χ_s d_i d_j +(Kμ_Rc−Kμ_Lnew)χ_s d_i d_j.
The mask χ_s is the original source-increment mask and is NOT recomputed. The old weak source, old micro, outer difference, and earlier enlarged strong part are untouched. Same original pressure-force sign, receiving projections and selectors. Apply the previous signed exchange (x,z)→(x−z,−z) to the FIRST new term only; the masked stress remains invariant, kernel odd, yielding the receiving difference. Its exact radial estimate is L²/6+(L_new²−L²)/2≤L_new²/2. With the new derivative bound, its cost is at most
C L_new² G1 Z (r_j^(1/2)√A2+G0).

Write a=A2/M². Use G1≤C Q², G0≤C Q, √A2=Z0 Q√a, and L_new²≤C s^(2δ) Q^−3 (1+sQ)^−1/2. For the first term,
C L_new² G1 Z r_j^(1/2)√A2
≤C s^(2δ) [s/(1+sQ)]^(1/2) Z√a
≤C s^(2δ) Q^−1/2 Z√a
≤C s^(2δ) √Z√a,
since Z≤Z0Q. For the second,
C L_new² G1 Z G0≤C s^(2δ) Z.
Sum in j BEFORE applying time Cauchy, using the same actual integrand a(t) for every shell:
Σ_j |ℛ_j(new)| ≤ C(Σ_j s_j^(2δ))(Z+√(Za)).
Hence ∫ Σ_j |ℛ_j(new)|≤C(E0/ν + (E0 P*/ν)^(1/2)). This uses the already independently bounded full weighted palinstrophy integral as a scalar time-integrability fact, not an allocation of multiple copies of dissipative terms. Nothing is subtracted from the physical dissipative budget and no additional use of the reserved ¾D3 occurs.

## 4. Remaining actual source
The matched pressure functionals now retain only I_hi,j applied to ∫(Kμ_Rc−Kμ_Lnew)χ_s δ_z u_i δ_z u_j dz. On fixed s>0 and Q→∞ the radius scales Q^−7/4 instead of previous Q^−2; on shells with sQ≤1 it remains of order s^δ Q^−3/2, up to fixed constants. When capped at R_c, the old remaining strong source vanishes for that shell. This is a true linear subdivision and bounded increment, not a local sign or full closure. Other pressure receiving terms, geometry, mixed viscosity and unmatched boundaries from the original ledger remain as before. No global regularity claim.