# Joint scalar radial geometry and filtered transport: uniform exact mismatch
A true uniform bounded difference between the original physical scalar radial transport and the actual smooth adaptive comparable receiving transport, in the original homogeneous current ledger. Also a direct bounded scalar radial geometry allocation on adaptive small pair radii. This is not a full comparable pressure/storage or viscosity closure. Preserve the one reserved ¾D3.

## 1. Exact coefficient, same original physical kernel
Original c=3/(8π), κ=1/4, K0=ρ^-3(κI+3nnᵀ)=ρ^-3[(κ+1)I+(3nnᵀ−I)]. With U,V actual endpoints, d=U−V, q=n·d, H=δh, J=H·d, h=|u|u, the scalar current stock is
F_scalar=(c/3)(κ+1) Σ_j ∫∫ K_j(y) J dXdy, K_j=χ_j(y)ρ^-3.
The original χ_j smooth radial annular partition, ∑χ_j=χ fixed cutoff, is unchanged. Set m_j=∫K_j, T_j=m_j I−K_j*, exactly its full scalar increment Fourier multiplier (bare scalar coefficient). Then F_scalar=2(c/3)(κ+1)Σ⟨h,T_j u⟩. For any fixed even scalar kernel as derived in ANCHORED-COMPARABLE-SCALAR-STORAGE-PRODUCTION-AUDIT.md,
C(T_j)=⟨h,u·∇T_j u⟩+⟨∇T_j h,u⊗u⟩=(1/2)∫∫ ∇K_j(y)·d J.
Consequently
2(c/3)(κ+1)C(T_j)
=(c/3)(κ+1)∫∫ χ_j' ρ^-3 qJ−c(κ+1)∫∫ χ_j ρ^-4 qJ.
These are exactly the SCALAR part of the original radial cutoff drift and the actual signed current separation source from COUPLED-RESIDUAL-HISTORY-TELESCOPE-CURRENT-LEDGER.md following the history telescope. Sign + on the RHS of physical stock balance; no independent new geometry invented. Keep actual exterior selector ζ_j=1−θ_j. On ζ_j>0 the history-complement γ_j=1 as proved prior. Original history ψ/current θ microscopic combined terms were already bounded; replacing their scalar radial contributions only changes bounded microscopic terms (see §3). No derivative of ζ_j taken here: this is instantaneous force transport algebra, its stock derivative separately handled by moving-boundary theorem. Restore ALL signed scalar radial contributions before weak absorption or dropping expansions.

## 2. Adaptive upper receiver: exact transport difference
Take fixed real even radial smooth lowpass profile ψ(k/K), equal one for |k|≤K, zero above 2K, as in actual moving receiver proof; write Π_K and its Schwartz convolution kernel π_K=K³π(Ky) of mass one. Choose actual upper threshold
K=K_new=max(Λ_j,K_*s_j^-δ/d_eff),
s_j=r_j/R0, d_eff=max(Q^-3/2,d_ad), d_ad²=(Z+a)/(ZA2).
Use T_up,j=T_j Π_K. This is the full adaptive upper scalar receiving multiplier before subtracting original old input/source/high-cosine subdivisions. EXACTLY
T_up,j=m_j I−[K_j*π_K + m_j(δ_0−π_K)]*.
The added m_jδ_0 has no transport effect (constant multiplier cancels by div u; equivalently dJ vanishes to sufficient order at y=0). Therefore
C(T_up,j)−C(T_j)= (1/2)∫∫ [∇(K_j*π_K−K_j)−m_j∇π_K]·d J.
The comparison is at the same physical time. No Fourier mask commutation with material pair-dependent pressure source.

Two uniform estimates for this actual difference:

(i) On exterior pair-shell complement r_j>R_pair, with R_pair=max(R_prev,min(R0,c_pair d_ad)), R_prev comparable Q^-3/2, one has d_eff≤C r_j and therefore Kr_j≥c s_j^-δ (whether upper cutoff lower cap is active or not). By Plancherel since Π_K=1 at low frequencies and K_j smooth annular,
||∇(K_j*π_K−K_j)||₂≤C_N K^-N ||∇^(N+1)K_j||₂≤C_N r_j^-5/2 (Kr_j)^−N.
This is an odd kernel. Expand dJ as quartic endpoint product; pure one-endpoint terms cancel by oddness, actual cross terms bounded by C(|U|³|V|+|U|²|V|²+|U||V|³), as in original far separation proof. For any such odd L² kernel A(y), convolution Cauchy/Young gives absolute signed integral ≤C||A||₂ ||u||₂ ||u||₃³ ≤ C||A||₂√E Y. Middle |u|²|v|² uses ||u||_(8/3)^4≤||u||₂||u||₃³. Thus the above kernel difference has uniform cumulative absolute action after this signed endpoint cancellation: choose Nδ>5/2, sum geometric s_j^(Nδ−5/2), then ∫Y finite by old energy exposure. No pointwise G1 needed.

(ii) The other mismatch is m_j ∇π_K, uniformly bounded m_j. The genuine actual increment moment bound
∫_X |d| J ≤ C ||w||₆ ||δ_y u||_(18/5)^3
≤ C ρ³ Z A2
follows from J≤C w|d|², ||w||₆≤C√Z and ||∇u||_(18/5)≤C Z^(1/6) A2^(1/3) (interpolation L²,L6 on ∇u). Since ∫ |∇π_K(y)| |y|³ dy≤C K^-2, its absolute action ≤C K^-2 ZA2≤C s_j^(2δ)(Z+a), using K≥K_*s^-δ/d_eff and d_eff² ZA2≤C(Z+a). Sum shells before common time clocks. This part is uniformly bounded on all shells, not just exterior pair complement. Original radial source weights and coefficient preserved.

## 3. Adaptive small pair-radius geometry and full comparison
On r_j≤R_pair, direct absolute scalar physical transport bound is C r_j² ZA2: the moment ∫ |∇K_j|ρ³≤C r_j² times actual increment estimate above. Because R_pair≤C d_eff even with cap R0 and floor R_prev, summing small shells gives C R_pair² ZA2≤C(Z+a). This newly proves uniform absolute scalar radial compression AND scalar cutoff action on adaptive pair radii; no pressure or D3 debit. Restore signed expansion too, not only positive contraction. If previously credited geometry microscopically, restrict new allocation to complement or use as alternative estimate, never add duplicate. Old history ψ/θ microscopic scalar contributions are included in these moment bounds (ρ≤C Q^-2 or finer; support shape only restricts positive integrable bound).

For filtered upper transport on inactive pair shells, the actual kernel moment satisfies ∫ |∇(K_j*π_K)| ρ³≤C(r_j²+K^-2). If Kr_j≥1 put derivative on K_j, use ||∇K_j||₁≤Cr_j^-1, its third moment Cr_j², π_K L1 bounded and third moment CK^-3. Then r_j^-1K^-3≤K^-2. If Kr_j≤1 put derivative on π_K: third moment CK^-2, derivative L1 CK, K_j third moment Cr_j³, so Kr_j³≤r_j². The other m_j π derivative same K^-2. Hence C(T_up,j) is also absolute bounded by C(r_j²+K^-2) ZA2 on inactive shells; both sum and integrate as above. This lets compare ALL exterior-shell transports without differentiating nonmonotone R_pair: use active mismatch in §2 and direct two bounds on inactive. A single uniform prefix estimate results:
sup_t ∫₀ᵗ |Σ_j ζ_j [C(T_up,j)−C(T_j)]| ds ≤ C_T.
In fact the sum of absolute shell differences is time integrable by these estimates. Multiply fixed scalar force coefficient as in §1.

Use fixed smooth low receiver Π_Λ with SAME profile (K≥Λ), exact comparable receiver T_mid=T_j(Π_K−Π_Λ). Transport is linear in T, so C_mid=C_up−C_low. The old critical half-power low receiver aggregate transport was already uniformly bounded by CEZ after summing exact shell operators; no new low transport allocation. Thus C_mid agrees with actual physical exterior scalar radial transport plus cutoff modulo a uniformly integrable signed mismatch.

## 4. Correct insertion into exact original master (not upper-only geometry)
The actual current scalar radial and cutoff source in exact pre-inequality master enters with PLUS 2(c/3)(κ+1)Σ ζ_j C(T_j), outside already bounded microscopic history/current contributions. Reconstruct the FULL signed scalar geometry before weak contraction absorption, including expansion, low-contraction and all signed weak/strong radial parts. The former weak contraction D_g/4 estimate was upper-only; it cannot be subtracted with reversed sign. Instead return to the exact master before allocating that weak contraction and keep entire physical scalar transport in this recombination. Do not spend or claim the freed fraction; retain at least existing ¾D3 unchanged, with other exact mixed-viscosity square and obligations as before.

The exact comparable pressure stock identity gives P_mid=F_mid'−C_mid−V_mid−B_move. Hence in original master the scalar transport combination C_phys+P_mid cancels to
F_mid'−V_mid−B_move+(C_phys−C_mid),
where the last mismatch and B_move now uniformly bounded. Reconstruct full pressure on the same smooth receiver before deriving identity; old input/source/receiving contributions are subtracted by their proven matched bounds once (including pair radius and joint dyads), never assumed to commute with pressure source masks. No differentiation of adaptive pair radius needed.

This is a genuine joint cancellation of the actual physical scalar radial compression with the filtered comparable receiver transport up to a finite mismatch. It is not a bound for full pressure alone, and not a uniform endpoint bound of F_mid or control of remaining V_mid. Moving F_mid to left requires a new coercivity proof; subtracting full scalar stock may lose Y since earlier Hessian audit S_net=F_scalar+C_R+history. Do NOT equate this local cancellation to using Y'+D3 or claiming comparable pressure regularity. Existing ¾D3 untouched; all other variable-center/nonhomogeneous pressure, geometric and mixed obligations separate.