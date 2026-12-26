# Coupled two-point causal closure: compression-record memory and mixed-viscosity subestimate

25 December 2026. **Exact added nonnegative history-dependent stock and a genuinely closed sub-sector of the positive mixed-viscous remainder. Not universal regularity.** Continues TWO-POINT-GEOMETRIC-STORAGE-MIXED-VISCOSITY.md on a single smooth, sufficiently decaying R³ NS trajectory. Write Y=∫|u|³/3, D₃=ν∫ |u|(|∇u|²+|∇|u||²). Pair coordinates as before: U=u(x), V=u(x′), y=x−x′, ρ=|y|, n=y/ρ, d=U−V, q=n·d, m=(U+V)/2, r=|U|, s=|V|, w=(r+s)/2, δr=r−s, D₂=∂t+U·∇_x+V·∇_x′. Let χ=χ(ρ/ℓ(t)), smooth nonnegative supported ρ≤2ℓ. c=3/(8π). Keep F_geo=c∫∫χwq²/ρ³ and the exact pressure cancellation already proved.

## 1. Full material evolution of the mixed and pressure variables

At endpoints let L_U=∇u(x), L_V=∇u(x′), K_U=∇²p(x), K_V=∇²p(x′), accelerations A_U=−∇p(x)+νΔu(x), A_V analogously. Then

D₂d=A_U−A_V=δA, D₂ρ=q, D₂n=(d−qn)/ρ,
D₂q=(|d|²−q²)/ρ+n·δA,
D₂w=(ξ_U·A_U+ξ_V·A_V)/2.

Set G_j=∂_j u(x), H_j=∂_j u(x′), k_j=n·(G_j−H_j), w_j=(ξ_U·G_j+ξ_V·H_j)/2. Differentiating full momentum gives D₂G_j=(−L_U²−K_U)e_j+νΔG_j, and analogously for H_j. The unit direction derivative is D₂ξ_U=(I−ξ_Uξ_Uᵀ)A_U/r (analogous V). Therefore exactly,

D₂ w_j = [(I−ξ_Uξ_Uᵀ)A_U·G_j/r + ξ_U·((−L_U²−K_U)e_j+νΔG_j)
           + (I−ξ_Vξ_Vᵀ)A_V·H_j/s + ξ_V·((−L_V²−K_V)e_j+νΔH_j)]/2,
D₂ k_j = ((d−qn)/ρ)·(G_j−H_j)
          + n·[(−L_U²+L_V²−K_U+K_V)e_j+ν(ΔG_j−ΔH_j)].

Use squared-speed regularization of norms at zeros as in the previous note. The pressure fields are not independent variables: p_t=R_iR_j(u_t,i u_j+u_i u_t,j), and D_t∇p=∇D_t p−(∇u)ᵀ∇p. These identities retain pressure, rotation/deformation, and viscosity in the same velocity trajectory, including the complete high-frequency output.

For the previously completed square let B_j=k_j+q w_j/w, X_j=q² w_j²/w. Then

D₂B_j=D₂k_j+(D₂q)w_j/w+q D₂w_j/w−q w_j D₂w/w²,
D₂X_j=2q(D₂q)w_j²/w+2q²w_jD₂w_j/w−q²w_j²D₂w/w².

These exact derivatives display how the pressure and acceleration of the two ends generate the viscous mixed remainder, without treating its sign as free or prescribed. At zeros/near degeneracy the regularized whole identity is used, not separate fictitious tensor dynamics.

## 2. New nonnegative record-of-compression memory, exact cancellation of separation residual

Follow the *same* two distinct material labels from t=0. Define
g(t)=ρ(t)^(-3), M_pair(t)=max_{0≤σ≤t} g(σ), B_pair=M_pair−g≥0.
They are pulled back to the current pair positions through the true inverse material map. Since g′=−3q/ρ⁴, the running maximum satisfies a.e.

D₂M_pair=−3q/ρ⁴ 1_{g=M_pair,q<0}≥0,
D₂B_pair=D₂M_pair+3q/ρ⁴.

No reset at a crossing, repeat contraction or expansion. This identity is just the running maximum of an actual relative distance, not a model for how distance must evolve.

Define a second causal nonnegative stock

**F_sep=(c/3)∫∫ χ w |d|² (M_pair−ρ⁻³) dx dx′ ≥0.**

It has the same critical dimension as F_geo and initializes to zero. D₂χ=χ′(ρ/ℓ)(q/ℓ−ρℓ′/ℓ²) exactly. Product material differentiation gives

F_sep′ = c∫∫ χ w |d|² q/ρ⁴
 + R_comp
 + (c/3)∫∫ B_pair w |d|² D₂χ
 + P_sep + V_sep,

where the new *record-only* term is
**R_comp=(c/3)∫∫ χ w |d|² D₂M_pair≥0,**
and
P_sep=−(c/3)∫∫χ B_pair [ |d|²(ξ_U·∇p(x)+ξ_V·∇p(x′))/2 +2w d·(∇p(x)−∇p(x′)) ].
V_sep is written exactly below.

The first term cancels the entire previous separation residual −c∫∫χwq|d|²/ρ⁴. Ordinary expansion and contraction short of a previous closest distance no longer appear as this signed source; their exchange goes into F_sep and its other evolving factors. Only *new compression records of the same pair* appear in R_comp. This is a true telescoping kinematic cancellation rather than assuming contractions or recharging vanish. It does NOT prove R_comp integrable.

Finiteness on each compact smooth strip: set L(t)=∫₀ᵗ||∇u||∞. The material flow and inverse are bi-Lipschitz with factor exp(L(t)); hence M_pair≤exp(3L(t))ρ(t)⁻³. Using the previous |d|²w≤|δ(|u|^(1/2)u)|² and the translation estimate gives
F_sep≤C(exp(3L)−1)ℓ²||∇(|u|^(1/2)u)||₂².
The corresponding small-distance contribution ρ≤b is bounded by the same prefactor with b² replacing ℓ². Therefore the stock is finite on smooth strips independent of resolution. This is NOT a uniform bound near an unknown blow-up since L(t) can diverge. For a fixed smooth strip the common translation gradient of M_pair is locally bounded by Cρ⁻³: gradients of the two inverse flow maps differ by O(ρ), using bounded second derivatives of the flow on the strip; take suprema and the a.e. gradient of the locally Lipschitz maximum. Thus the memory gradient term below is genuinely integrable with the O(ρ²) differentiated relative-velocity stock. All chain rules can first be done away from ρ=0 with cutoff and norm regularization and passed to the limit retaining these terms. No spectral grid assumptions.

## 3. Viscosity of the memory term; do not throw away memory gradients

Using the common translation derivative ∂_X=∂_x+∂_x′ at fixed y, Δ_X U=Δu(x), Δ_X V=Δu(x′), and ∂_Xχ=0. Integrate by parts in X exactly as in the geometric stock. For f=w|d|²,

V_sep = −(cν/3)∫∫χ[
 B_pair∑_j (|d|²w_jj +4w_j d·(G_j−H_j)+2w|G_j−H_j|²)
 + ∇_X B_pair·∇_X f
].

The last term now contains ∇_X M_pair, an actual inherited spatial variation in the previous closest-distance record. Keeping it is mandatory; the memory is not a constant material weight under viscous spatial translation. Do not separately declare either the pressure term or this mixed viscosity negative. Positive squares and indefinite cross terms are preserved.

## 4. A genuinely closed geometrically weak part of the positive mixed-viscous remainder

Recall exact V_geo=−cν∫∫χρ⁻³∑_j[2w B_j²+q²w_jj−2X_j]. Keep both nonnegative quadratic terms with their actual negative signs; the positive term is R_visc=cν∫∫χρ⁻³∑_j2X_j. At r,s>0 weighted Cauchy–Schwarz in the **joint** speed gradient gives

(w_j)²=[(ξ_U·G_j+ξ_V·H_j)/2]²
 ≤(1/4)(1/r+1/s)[r(ξ_U·G_j)²+s(ξ_V·H_j)²].

Consequently exactly
**2X_j=2 q² w_j²/w ≤ [q²/(rs)] [r(∂_j r)²+s(∂_j s)²].**

This uses the actual geometric mean of the speeds, not an assumption that they are comparable. The mask is symmetric under exchange of endpoints. Let η_t(ρ) be any nonnegative radial envelope satisfying ∫₀^{2ℓ}η_t(ρ)² dρ/ρ≤ε/3. Choose the subset M={r,s>0, q²/(rs)≤η_t(ρ)²}; include the complement and any zero-endpoint limits in the unresolved part, without discarding them. By integration in y of ρ⁻³ and summing the two endpoint terms, Fubini yields

**R_visc,M ≤ 3ν(∫₀^{2ℓ}η_t² dρ/ρ)∫ r|∇r|² ≤ ε D₃,parallel,**
where D₃,parallel=ν∫|u||∇|u||² is only the actual speed-gradient part of D₃. An explicit example is η_t(ρ)=κ(ρ/(2ℓ))^α (α>0) with κ²/(2α)≤ε/3. The factor 3 is c·4π·2. This is a uniform closed sector even with arbitrarily many oscillations and scales. The full completed square and angular w_jj term remain untouched; we do not spend this same ε D₃,parallel again in the earlier weak-pressure partition. The combined-stock representation is used as an alternative to that overlapping debit.

## 5. One exact finite radial-action clock for the same material pairs

From the segment identity,
q/ρ = ∫₀¹ nᵀ S(x′+θy)n dθ,
where S is the full symmetric velocity gradient. For each fixed y, Jensen and spatial translation give ∫_x(q/ρ)²≤||S||₂². Hence for any time-dependent nonnegative translation-invariant displacement probability density κ_t(y) with ∫κ_t≤1,

**∫₀ᵀ∫∫ κ_t(y)(q/ρ)² dxdy dt ≤ E₀/(2ν).**

This holds including the subset of actual compression records and any number of reactivations. It is the same existing unweighted strain dissipation ∫2ν||S||², not a newly payable energy source. It controls normalized radial deformation action regardless of a chosen displacement scale. It does not bound the pressure-storage compression record weight χw|d|²/ρ³ without a further coupled estimate. That weighted version remains genuinely open.

## 6. Unified critical stock identity and precise state

Adding the two nonnegative stocks to the critical account yields exactly

(Y+F_geo+F_sep)′+D₃ = W_far
 + B_cut,geo + G_speed + P_geo + V_geo
 + R_comp + B_cut,sep + P_sep + V_sep.

All terms are explicitly derived above or in the preceding note. The former separation residual is gone. Far is controlled by CZY with the existing energy clock and the same radial cutoff choice; ε of the actual D₃,parallel closes the geometrically weak mixed positive remainder, leaving the full square, angular loss, and remaining D₃ untouched. The other signed joint contributions, especially the record compression weight, strong mixed gradient and spatial memory derivative, have not been proved to be cumulatively bounded. They are not new independent stocks or extra sources; they are the exact carried remainder of the full dynamics.

No assumption of monotone q, orientation, mean speed or record refeeding. No result here proves the requested J₊+F inequality or universal regularity. This is a real additional positive causal stock and one closed mixed sector, with all associated pressure/viscous/window terms explicit. The next step is to bound the actual shared remainder in this representation, not to assert an unproved sign or replace the remaining obligation by equivalent notation.
