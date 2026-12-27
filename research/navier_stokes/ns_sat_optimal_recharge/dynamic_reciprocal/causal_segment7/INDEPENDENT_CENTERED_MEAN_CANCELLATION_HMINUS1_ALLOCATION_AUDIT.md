# Independent complete mean cancellation and projected H^-1 commutator allocation

27 Dec 2026. **DOKAZANO**: centered mean identities and full signed cancellation, exact pre-mean quadratic allocation curve (not an independent final budget), material centered storage derivative, projected H^-1 commutator square and explicit remaining cost, conditional high-K sector and BV activation transfer. **OTVORENO**: actual cumulative derivative/activation and joint projected source control; full all-mask closure. No extra J_E/A or reserved ¾D3 is spent.

Notation from INDEPENDENT_JOINT_SIGNED_TENSOR_ALPHA_SQUARE_AUDIT.md. Work on genuine smooth nonzero R³ NS preterminal compact prefixes. Raw U,Z,A,p=P/Z,c=Z/U,K=UA/Z², Y=P−νA=Z′/2, χ=UY/(ν Z²); q=Sω, v=q−pω, V=||v||², L=−Δ, physical pressure π. Clock s=log(U0/U), ds=2νc dt. Use r=UZ/ν⁴ actual (not a running maximum), d0=U²/(2ν²Z³), ζ=d0 V, X=r⁴ζ=d_X V, h=(1+X)^(1/3)−1. For threshold b≥1, ξ=1−b/χ on χ>b and 0 otherwise, with no division off mask. Write `I_b,s` for the actual original signed source. To avoid confusing pressure π, write `Pbar=K+χ=p/(νc)` on all states.

## 1. Complete mean centering — exact cancellation of I_b

Let z=L^(−1)ω, G=∇z, C=⟨z,q⟩, C_v=⟨z,v⟩ and Ctilde=C/(νZ), δ=C_v/(νZ). Since ||G||²=U and ⟨z,ω⟩=U,

    C_v=C−pU,   δ=Ctilde−K−χ=Ctilde−Pbar.

Homogeneous H^-1 pairings are sufficient; no L² norm of z at zero frequency assumed. Let V_v=⟨L^(−1)v,v⟩ and J_v=⟨[u·∇,L^(−1)]ω,v⟩, with original J_c defined by replacing v with q. Expand q=v+pω:

    V_−1=⟨L^(−1)q,q⟩−C²/U=V_v−C_v²/U.

Also, incompressible transport and exact original energy law imply

    ⟨[u·∇,L^(−1)]ω,ω⟩=−2⟨z,u·∇ω⟩=−2C,

since differentiating U=⟨L^(−1)ω,ω⟩ with full ω dynamics and comparing U′=−2νZ gives ⟨z,u·∇ω⟩=C. Therefore

    J_c=J_v−2pC.

The previously established exact scalar contribution is

    ξ(Ctilde−K)_s
    −ξ[(Ctilde−χ)²/2+χ(χ−1)+2χK+K²/2]
    −ξd0 c(V_−1+J_c).

Insert Ctilde=δ+K+χ, d0 c C_v²/U=δ²/2, and d0 c 2pC=(K+χ)Ctilde. All terms must be inserted before claiming negativity. Direct expansion reduces this entire contribution to

    ξ[δ_s+χ_s+χ+χδ−d0 c(V_v+J_v)]
      = I_b,s + ξ[δ_s+χδ−d0 c(V_v+J_v)].                 (1)

The last step uses χ_s+χ=(α−2)χ² on the active mask. This is the COMPLETE mean cancellation: the original I_b,s returns on the RHS of the joint equation and cancels that on the LHS. In particular the previously apparent negative 2ξχK does not survive as an independent final deduction after this substitution.

The shifted-square error E from the earlier audit is separately bounded by ξK²/8 with c0≤1/(18 C_err), C_err=r_min^(−4)+C_vconst^(2/3)r_min^(−1), but it must NOT first be allocated against the old scalar negative K² and then used again after mean cancellation. We retain E explicitly until a NEW verified bound for the full commutator is applied.

## 2. Pre-mean K,δ square and exact diagonal allocation curve

If one formally subtracts the old shift cost K²/8 from the two old uncentered K,δ quadratics, the expression is

    (δ+K)²/2 + K²/2 − K²/8
      =7K²/8+Kδ+δ²/2
      =3K²/8+(δ+K)²/2
      =3δ²/14+7(K+4δ/7)²/8.

For nonnegative a,d, its universal lower bound aK²+dδ² (K≥1, δ real) holds iff the remaining diagonal entries are nonnegative and

    (7/8−a)(1/2−d)≥1/4.

Necessity follows by minimizing over δ for any fixed K>0; sufficiency by PSD of the residual quadratic form. Its exact Pareto frontier is

    d=1/2−1/[4(7/8−a)],   0≤a≤3/8,

with d≤3/14 and example a=1/8,d=1/6 on the frontier. This curve is exact but ONLY a decomposition of the pre-mean expression. Identity (1) shows why neither these squares nor this allocation curve may be reused as independent final absorption after substituting V_−1 and J_c.

## 3. Material derivative of the centered mean and actual activation term

Use common F=∇π⊗ω+2νΣ_j ∂_j u⊗∂_jω, div F=H_pω+2νΣ_j(∂_j S)(∂_jω), and its already verified projected F_⊥. Then

    D_t z=L^(−1)q+[u·∇,L^(−1)]ω−νω,
    D_t v=−div F−p v−(p²+p′)ω−νLv.

Differentiate C_v=⟨z,v⟩ using material transport; ⟨v,ω⟩=0 eliminates both viscosity pairings, and the p C_v from L^-1q cancels the −p C_v. Thus

    C_v′=V_v+J_v+⟨G,F⟩−U(p²+p′),
    δ_s+χδ−d0c(V_v+J_v)=d0c[⟨G,F⟩−U(p²+p′)].

This validates (1) also directly through full centered dynamics.

If the final joint equation contains (h/c0)_s−ξδ_s, its genuine storage is S=h/c0−ξδ, giving

    (h/c0)_s−ξδ_s = S_s + δ ξ_s.

The missing signed term is −δ dξ on the RHS, including actual BV activation jumps: ΔS=−δ Δξ for continuous δ. On AC active parts

    ξ_s=b(α−2)−(b+b_s)/χ,

so the derivative is genuinely coupled to the same alpha source again. One cannot divide its coefficient by the excess to get a uniform comparison near χ=b. The storage S is not nonnegative globally without a separate bound. No assumed reset at threshold or geometric high-K sector transitions is permitted.

## 4. Exact projected H^-1 commutator tensor, before Young inequalities

By commutation with L=−Δ, and using divu=0,

    L [u·∇,L^(−1)]ω
       = [L,u·∇]z
       = −(Δu_l)∂_l z−2(∂_j u_l)∂_j∂_l z
       = −div(2 ∇z S).

The divergence identity follows by summing
−∂_j[(∂_j u_l)∂_l z]−∂_l[(∂_j u_l)∂_j z] (second extra derivative uses divu=0). Set M=∇z S and H_v=∇L^(−1)v, so

    J_v=2⟨M,H_v⟩,   V_v=||H_v||²,
    ⟨M,G⟩=−C,      ⟨H_v,G⟩=C_v.

All homogeneous pairings legitimate on smooth prefixes: q=div(u⊗ω), ω in H^-1 via curl u, v differs by scalar pω. The commutator tensor M is L² using the estimate below. Let Q_grad be the row-gradient orthogonal projection. Define the orthogonal centered tensors

    H_⊥=H_v−C_v G/U,      M_⊥=Q_grad M+C G/U.

Both orthogonal to G. No pressure projection has been treated as an L∞-bounded operator. Complete the joint H^-1 expression exactly for any 0<τ≤1:

    V_v+J_v
     =(1−τ)||H_⊥||² + τ||H_⊥+M_⊥/τ||²
       −||M_⊥||²/τ + C_v²/U−2CC_v/U.                  (2)

This is the actual joint commutator square, retaining its physical phase/projected geometry before estimates. Choosing τ only in an algebraic estimate needs no derivative of τ.

Because ||∇²z||²=Z by Plancherel, Sobolev and interpolation yield

    ||M||²≤||∇z||₆² ||S||₃²≤C_u Z^(3/2) A^(1/2),

where a common valid C_u (e.g. C_S³) also suffices for prior ||u⊗ω||². Project before subtracting C:

    ||M_⊥||²≤||M||²−C²/U,
    d0c||M_⊥||²≤M0 sqrt(r K)−Ctilde²/2,
    M0=C_u/2.

Also |Ctilde|≤sqrt(C_u)(rK)^(1/4), from |C|≤sqrt U ||L^(−1/2)q||≤sqrt U ||u⊗ω||. These are allowed genuine estimates of the actual tensor, not a free energy expenditure.

## 5. New scalar reaction with explicit cost and exact allocation curve

Normalize (2) by d0c. Set

    D_H(τ)=d0c[(1−τ)||H_⊥||²+τ||H_⊥+M_⊥/τ||²]≥0.

Then

    χδ−d0c(V_v+J_v)
      ≤−Pbar²/2−(1/τ−1)Ctilde²/2+χδ
        +(M0/τ)sqrt(rK)−D_H(τ).

Substitute δ=Ctilde−Pbar. For 0<τ<1, complete the scalar Ctilde square with χ Ctilde:

    χδ−d0c(V_v+J_v)
      ≤−K²/2−2χK−a(τ)χ²
        +(M0/τ)sqrt(rK)−D_H(τ),
    a(τ)=(3−4τ)/[2(1−τ)].

The optimal relation between the retained coefficient λ∈(0,3/2) of χ² and the minimum source prefactor at this step is obtained by largest permissible τ=(3−2λ)/(4−2λ); thus prefactor M0(4−2λ)/(3−2λ). If also prescribing retained centered norm fraction γ (1−τ≥γ), cap τ by 1−γ. For fixed r,K,χ>0 the sum of Young costs M0 sqrt(rK)/τ + τχ²/[2(1−τ)] is minimized at

    τ_opt = sqrt(2M0 sqrt(rK)) / (sqrt(2M0 sqrt(rK))+χ),
    min cost = M0 sqrt(rK)+χ sqrt(2M0 sqrt(rK)),

subject to any further desired coefficient restrictions; this is a pointwise algebraic optimization, not a bounded integrated cost. At τ=1/2 the exact safe coefficient is a=1, with source 2M0 sqrt(rK)=C_u sqrt(rK) and two retained H^-1 squares. Alternatively at τ=1 the bound |Ctilde|≤sqrt(C_u)(rK)^(1/4) and χ Ctilde≤χ²/2+Ctilde²/2 gives the same scalar negative coefficients and same explicit source, with the single full shifted H^-1 square. Either route is one joint accounting, not an additional copy of the old scalar negative terms.

Now AFTER (1) cancels I_b,s, use the previous actual retained quarter-gradient response c_ρζ/c0, c0≤c_ρ/2, and the shift bound E≤ξK²/8. Using τ=1/2 yields the actual inequality on a hypothetical finite singular history

    (h/c0)_s−ξδ_s + (c_ρ/(2c0))ζ
      +(a/2)||∇v−F_⊥/ν+κG1||²
      + ξ[χ²+2χK+3K²/8+D_H(1/2)]
      ≤ Q + C_u ξ sqrt(rK).                           (3)

Here the first projected square/weight uses previous definitions in the joint audit; a=h′ d_X/(c0 c), κ=ν ξd0/a, and Q=(a/(2ν²))||F_⊥||². The independent original I_b,s is no longer present. The positive scalar reactions in (3) have been recovered from the complete commutator only with the explicit new cost C_u sqrt(rK), not by reuse of the canceled pre-mean terms. No reserve reallocation.

For example K³≥(64 C_u²/9)r implies C_u sqrt(rK)≤3K²/8, so the high-K sector can pay this explicit cost; K³≥(256 C_u²/9)r leaves at least 3K²/16. These conditions do not cover general r,K,χ. The former high-K sector also satisfies K³≥C_u²r, so |Ctilde|≤K and δ≤−χ on the active mask; there S=h/c0−ξδ≥h/c0 nonnegative. At exits or mask switches this storage positivity does not hold automatically; all transfer and activation terms must be retained. No universal bounded derivative/commutator/shifted-source integral is proved.

## 6. Additional exact H^-1 process (scope only)

For completeness, write β=C_v/U=νcδ, w=v−βω, H=∇L^(−1)w=H_⊥, V_H=||H||². Then H⊥G and ||w||²=V+β²Z. Its material equation has drift −(p+β)w, common source −divF, viscosity −νLw, and an ω term annihilated in the L^-1w pairing. The material transport contributes ⟨HS,H⟩, by integration by parts of ⟨u·∇L^-1w,w⟩. Hence

    V_H′/2+(p+β)V_H+νV+νcβ²U
      =⟨H,F_⊥⟩+⟨HS,H⟩.

Set η_H=c d0 V_H. Its log coefficient derivative is −1−2χ, and the exact clock equation is

    η_H,s+(1+3χ+K+δ)η_H+ζ+δ²/2
      =(d0/ν)(⟨H,F_⊥⟩+⟨HS,H⟩).

Multiplication by r³ cancels the 3χ in this drift, leaving coefficient 4+K+δ=4+Ctilde−χ, NOT guaranteed positive. This separate exact storage law does not independently pay the same ζ a second time; any joint addition must preserve the actual coefficients, storage and sources. No closure derived from it alone.

**GLOBAL REGULARITY — OPEN.** Original J_E/A and ¾D3 intact. The genuine residual in (3) and storage/activation term remain open, and I_b has canceled rather than been independently absorbed.
