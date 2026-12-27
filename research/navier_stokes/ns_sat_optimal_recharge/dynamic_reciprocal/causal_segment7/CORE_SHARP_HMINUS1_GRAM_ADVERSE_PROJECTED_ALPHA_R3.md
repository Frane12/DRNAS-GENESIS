# CORE — simultaneous sharp H⁻¹ Gram saturation, adverse scalar drift, projected γ and positive α source

27 Dec 2026. **DOKAZANO**: a family of actual real compact C∞ solenoidal R³ data at fixed total U_*>0,ν>0, uniformly bounded instantaneous K, and χ>1, can approach equality in δ²≤2(K−1)η, with adverse full displayed H⁻¹ scalar drift, γ>p, and T_α>0 at the same states. The latter is forced by a genuine very small high-derivative viscous packet, not asserted to be positive nonlinear quartic renewal. Thus static universal incompatibility of these requested conditions is false. No actual infinite fixed-fluid path or singularity established, no extra J_E/A or ¾D₃.

## 1. Definitions and thin-plane geometry

Use raw U,Z,A,P,Y, c=Z/U, K=UA/Z², χ=UY/(νZ²), p=P/Z, q=Sω, v=q−pω, L_op=−Δ, G=∇L_op⁻¹ω, W_q=∇L_op⁻¹q, C=⟨G,W_q⟩. Define

    w=q−(C/U)ω, H=W_q−(C/U)G, H⊥G,
    δ=C/(νZ)−χ−K=(C−pU)/(νZ),
    η=U||H||²/(2ν²Z²), ζ=U²||v||²/(2ν²Z³),
    G1=∇ω−cG,
    F=∇p_NS⊗ω + 2νΣ_j ∂_j u⊗∂_jω,
    F⊥=Q_grad F−⟨F,G⟩G/U,
    γ=⟨F⊥,H⟩/||H||²=⟨F,H⟩/||H||² for H≠0.

The equality uses row-gradient projection and H orthogonal to G. All tensors are actual from the same field. Take wave number k→∞ and rational exponents

    b=49/50=.98, a=1/2=.50, S=2b+a=2.46.

Thin coordinates x1,x3 have scale k^-b, long coordinate x2 has scale k^-a. All smooth cutoffs are fixed in the rescaled coordinates y=(k^b x1,k^a x2,k^b x3). Fix high energy fraction θ=U_h^0/U_*∈(0,1), and choose strain s_str=Cν ν k² with large fixed dimensionless Cν (chosen after pressure geometry below).

## 2. High wave and actual strain supporter

Choose real smooth compact envelope f(y1,y2), h(y3) with product supported in a fixed rescaled box. Let ψ=(a_h/k) h(y3)f(y1,y2) sin kx1, a_h=A_h k^(S/2) with A_h chosen so U_h→U_h^0. Set u_h=(∂2ψ,−∂1ψ,0), exactly compact smooth solenoidal. As k^b/k→0, high vorticity is mainly e3 and Fourier packets near ±k e1, bandwidth O(k^b). Oscillatory averaging gives

    U_h→U_h^0, Z_h/k²→U_h^0, A_hh/k⁴→U_h^0,
    ||ω_h−(ω_h)_3 e3||₂=o(k), ||(D−I)G_h||₂=o(1)

for the D below, and ||∇ω_h−k²G_h||₂=o(k²). Last identity follows from ∇ω_h=L_op G_h and packet separation; G_h is a bounded order-zero curl/inverse-gradient multiplier of u_h.

For the self-stretch, write ψ=h_k(x3)φ(x1,x2). The exact local formulas are q_hh,1=h_k h_k'(φ1φ12−φ2φ11), q_hh,2=h_k h_k'(φ1φ22−φ2φ12), q_hh,3=0, as in CORE_BOUNDED_K_SPECTRAL_HMINUS1_L2_COEXISTENCE_R3.md. Bounds φ1=O(a_h), φ2=O(a_h k^a/k), φ12=O(a_h k^a), φ11=O(a_h k), φ22=O(a_h k^(2a)/k) give q_hh=O(a_h² k^(a+b)). Thus

    ||q_hh||₂=O(k^(S/2+a+b))=O(k^2.71)=o(k³).

Moreover q_hh = (1/2)∂3[h_k²] times a vector of plane products of amplitude O(a_h² k^a); the derivative can be included exactly in ∇L_op⁻¹∂3, bounded on L² with norm at most one. Hence

    ||W_hh||₂=O(k^(S/2+a))=O(k^1.73)=o(k²).

Only Fourier centers 0, ±2k e1 occur, and on the ±2k neighborhoods of radius k/4, ||W_hh||₂ ≤ C k⁻¹||q_hh||₂=O(k^1.71). Outside neighborhoods, usual smooth-envelope Fourier tails are used.

Now choose a real compact planar solenoidal field B_plane(y1,y3)=(-∂3 φ_s,∂1 φ_s) equal (-y1,y3) in a ball containing the high support in those coordinates. A compact scalar φ_s equal y1 y3 there suffices. Add a disjoint compact planar pressure generator B_g described next, away from this core. Put B=B_plane+A_g B_g with fixed amplitude A_g; choose h_s(y2) compact smooth identically one on the high support, and define the full 3D supporter

    u_s = s_str k^(-b) h_s(y2) (B_1(y1,y3),0,B_3(y1,y3)).

This is exactly solenoidal and compact, equivalently curl of a rescaled scalar potential along e2. Inside the high support u_s=s_str D x with D=diag(−1,0,1), ω_s=0. In particular S_s=s_str D and D e3=e3. The generator is also from this one true velocity, not an arbitrary pressure tensor.

Scaling gives

    ||u_s||₂=O(s_str k^(−b−S/2))=O(k^−.21)=o(1),
    ||ω_s||₂=O(s_str k^(−S/2))=O(k^.77)=o(k),
    ||L_op u_s||₂=O(s_str k^(b−S/2))=O(k^1.75)=o(k²).

The same separable-streamfunction calculation now in the x1,x3 plane with long x2 envelope gives q_ss=(1/2)∂2[h_s(y2)²] times a plane vector of amplitude O(s_str² k^-b). Thus

    ||q_ss||₂=O(s_str² k^(a−b−S/2))=O(k^2.29)=o(k³),
    ||W_ss||₂=O(s_str² k^(−b−S/2))=O(k^1.79)=o(k²).

Again the inverse derivative is an order-zero multiplier, not a spectral gap estimate. The exact combined q on high+supporter is q_hh+s_str Dω_h+q_ss, since the supporter ω_s vanishes wherever high derivatives are supported. Therefore, in L²,

    q=s_str ω_h+o(k³), W_q=s_str G_h+o(k²)

before adding a low reservoir.

Add a compact fixed-scale low solenoidal reservoir u_l with amplitude adjusted to make total energy exactly U_*, translated far enough that supports are disjoint from u_h+u_s. Its energy tends U_l^0=U_*−U_h^0>0 and its Z,A,q,W_q and every fixed smooth norm remain O(1). Since q is local, q_total=W-source sum as above plus O(1); G is linear and its Plancherel isometry against u gives ⟨G_h,G_l⟩=⟨u_h,u_l⟩=0 exactly. All subsequent pressure cross pairings involving the low reservoir can be made arbitrarily small for each fixed k by selecting finite separation sufficiently large (pressure gradient from convection projection is additive over disjoint supports; cross product terms are controlled by translation and compact smooth decay). There is no independent selection of q or pressure.

We obtain

    Z/k²→U_h^0, A/k⁴→U_h^0, P/(s_str k²)→U_h^0,
    K→K_*^lim=1/θ, χ→(Cν−1)/θ>1 (choose Cν≥2),
    p/s_str→1, C/(s_str U_*)→θ.

Therefore all initial actual data are true growing Z and UZ records with bounded K (e.g. K_* =2/θ) on a sufficiently small true local NS interval. Fixed ν,U and K bound are independent k. No global trajectory assumptions.

## 3. Sharp Cauchy ratio and actual adverse H⁻¹ scalar drift

Let E_k=(1−θ)G_h−θ G_l. The exact gradient isometries, disjoint supports and U_s=o(1) give ||E_k||²→U_* θ(1−θ)>0. From previous estimates,

    H/s_str = E_k + o_L²(1),
    G1/k² = E_k + o_L²(1),
    v/(s_str k)→0 in L².

Hence H essentially parallel to G1, and its orthogonal Cauchy ratio tends 1. Explicitly,

    δ→−Cν(K_*^lim−1),
    η→Cν²(K_*^lim−1)/2,
    ζ→0,
    δ²/[2(K−1)η]→1.

The exact common Gram identity η+(K+χ+δ)²/2=d_H||W_q||², d_H=U/(2ν²Z²), holds for each field (not merely in limit). The actual Gram sum tends Cν²/(2θ) because ||W_q||²~s_str²U_h^0 and d_H=U/(2ν²Z²). In contrast the universal upper envelope C_H√(Kr) with r=UZ/ν⁴ grows like k. Therefore the ratio of the actual Gram sum to this universal envelope tends ZERO for this construction, not one. Also the high wave's exact ||u_h⊗ω_h||² is of order k^(S+2)=k^4.46 by its sin² cos² average, and ||W_q||²~k⁴; the projection-norm ceiling is not saturated (ratio→0). Only the first covariance equality δ²/[2(K−1)η]→1 is near-saturated; the second Gram identity itself is exact, but neither a universal norm bound nor its Hölder ceiling is near-saturated. This distinction is essential.

The actual requested scalar drift satisfies the strict limiting formula

    (4+K+δ)η+ζ+δ²/2
      → [Cν²(K_*^lim−1)/2]·[3+2K_*^lim−Cν(K_*^lim−1)].

Choose fixed Cν sufficiently large, in particular larger than (3+2K_*^lim)/(K_*^lim−1). This negative limit proves an actual adverse sector, not merely failure of a sufficient selector. No individual free choice of spectral moments. The spectral alignment w≈ multiple of (L_op−c)ω occurs asymptotically in actual compact fields even with bounded K; thus strict equality obstructions cannot supply a uniform gap across all data.

## 4. Genuine pressure generator and γ>p on the same near-saturation family

### 4a. Compact planar pressure Hessian with arbitrary strict negative 33 margin

Take a real smooth compact planar streamfunction bump φ_g with support near (R,0) in (y1,y3), disjoint from B_plane support; choose product cutoffs with the y3 direction much narrower than y1 so its velocity B_g=(-∂3φ_g,∂1φ_g) has integrated T11>T33. Both are positive and finite. For 2D compact solenoidal velocity, pressure solves −Δp=∂i∂j(u_i u_j) and uses fundamental solution G_2=−(1/(2π))log|y|. Its 33 Hessian at core is integral of ∂33ij G_2 against actual velocity tensor. Along y1 axis at distance R, ∂3333G_2=3/(π R⁴), ∂3311G_2=−3/(π R⁴) by harmonicity, the other mixed derivative is zero. Taylor remainder bounded by C R^-5 times first moment of support about its center, uniformly on fixed core. Thus choose large fixed R to get strictly negative H33 there. Increasing the fixed multiplier A_g makes total planar supporter pressure Hessian satisfy

    (p_plane)_{33} ≤ −M

on the high support, for any fixed M>0 chosen (say M=3), overcoming the fixed B_plane pressure. Nonlinear source of planar supporter+generator is the sum because their supports are disjoint. This construction may enlarge fixed rescaled support, but not its k-dependent exponents. All velocities are real and compact.

### 4b. Actual 3D pressure convergence and high-source pairing

For u_s, u_s,2=0 implies tr(∇u_s)²=s_str² h_s(y2)² tr[(∇plane B)²]. Its 33 Hessian divided by s_str² has rescaled Fourier multiplier −κ3²/(κ1²+κ3²+k^(2(a−b))κ2²) against this smooth compact source. This bounded multiplier tends to the 2D one a.e.; Fourier L¹ dominated convergence gives uniform convergence in y to h_s²(p_plane)_{33}. Thus actual 3D H33≤−(M−o(1))s_str² on high support. No assumption on pressure elsewhere; other Hessian entries O(s_str²).

High self Poisson trace is exactly 2h_k²(φ12²−φ11φ22), amplitude O(a_h² k^(2a))=O(k^3.46). The high+supporter cross trace is 2s_str tr(D∇u_h), amplitude O(s_str a_h k^a)=O(k^3.73); supporter strain is constant wherever high derivatives occur, u_h3=0, ∂1 u_h1=O(a_h k^a). Both sources are smooth-envelope finite harmonic packets, have Fourier L¹ norms of those orders, so their full actual Hessians are o(s_str²) by the bounded Hessian multiplier. The low fixed reservoir pressure is separated as above. 

The pressure gradient norm bound needed below is ||∇p_NS||∞≤C s_str² k^-b for the high+supporter field: in rescaled Fourier variables |ξ|^-1≤k^-b/(κ1²+κ3²)^(1/2). The 2D singularity is locally integrable in Fourier L¹ against Schwartz envelopes, uniformly under the high harmonic shifts in κ1 (split a unit disk about the singularity and its complement). Thus the bound holds for every pressure-source packet, including zero and ±k,±2k centers. No L∞ Leray norm presumed.

For G_h pairing use exact integration by parts

    ⟨F_p,G_h⟩=−⟨H_p ω,L_op⁻¹ω_h⟩.

L_op⁻¹ω_h exists in L² here: near zero use curl of compact smooth u and the locally square-integrable |ξ|^-1. Precisely L_op⁻¹ω_h=k^-2ω_h+o_L²(k^-1); main packets have |ξ|/k→1, outside |ξ|≥k/2 the error is bounded by the rapid Fourier tails times 1/k, and on |ξ|<k/2 the transform of u_h is bounded by O_N(k^-S/2 (k^(1−b))^-N), so integration against |ξ|^-2 is O_N(k · that²). The same estimate for (D−I)ω_h yields L_op⁻¹(D−I)ω_h=o_L²(k^-1). Since ω_h is mainly e3, ω_s=o_L²(k), ω_l=O(1), and pressure Hessian globally O(s_str²) up to separated fixed low term,

    ⟨F_p,G_h⟩ ≥ (M−o(1)) s_str² U_h^0,
    ⟨F_p,D G_h−G_h⟩=o(s_str²).

For G_s, ||L_op⁻¹ω_s||₂≤C||u_s||_{6/5}≤C k^(-S/3)||u_s||₂=O(k^(2−b−5S/6))=O(k^-1.03)=o(k^-1), hence ⟨F_p,G_s⟩=o(s_str²). Low-reservoir cross terms are negligible by translation; its own F_p,G_l pairing is O(1).

The high+supporter pressure tensor norm satisfies ||F_p||₂≤C s_str² k^(1−b) (pressure gradient sup × ω L²). Since W_hh=O(k^1.73) and W_ss=O(k^1.79), their F_p pairings are o(s_str³) (exponents 5.75 and 5.81<6). With H=W_q−(C/U)G and C/(s_str U)→θ, combine the explicit main pairings to get

    ⟨F_p,H⟩ ≥ (M−o(1)) s_str³ (1−θ) U_h^0.

### 4c. Actual mixed viscous term, not assigned sign

Write F_J=Σ_j∂j u⊗∂jω, F=F_p+2νF_J. On the high support ∂u_s=s_str D constant, ∂ω_s=0; the mixed tensor from constant ∂u_s⊗∂ω_h has row-divergence zero by divω_h=0, including outside high support because that field is compact and inside the constant-strain core. The reverse mixed term is exactly zero. Hence the mixed supporter/high tensor has zero pairing against the gradient H. Supporter self tensor norm is O(s_str² k^(b−S/2))=o(s_str²), since ∂u_s=O(s_str), ∂ω_s=O(s_str k^b); its pairing against H=O(s_str) is o(s_str³).

For high self F_J, the leading term comes from ∂1u_h,2∼a_h k hf sin kx1 and ∂1ω_h,3∼a_h k² hf cos kx1. It is a tensor of size a_h² k³ sin cos with ONLY centers ±2k, no zero packet. Its L² norm O(k^(S/2+3))=O(k^4.23). All remaining terms have L² norm O(k^(S/2+2+b))=O(k^4.21) by one envelope derivative smaller than k. Their centers lie in 0,±2k. Denote leading and error fields accordingly.

Pairings with G_h or D G_h at ±k are negligible to every algebraic order. Pairing of leading term with G_s,W_ss (low anisotropic packet centers 0, scales ≤k^b) is likewise negligible by smooth rescaled Fourier tail separation; these inverse-gradient tensors use bounded tensor-product multipliers, so no low-frequency problem. For W_hh, pair leading term only with its high ±2k neighborhoods: their norm O(k^1.71), giving O(k^5.94)=o(s_str³), and complementary leading Fourier tails are negligible. Pair error with all W_hh of norm O(k^1.73), again O(k^5.94). The remaining error pairings with W_ss and (C/U)G_s are bounded by C_shape s_str² k²: W_ss=O(s_str² k^(-b−S/2)), G_s=O(s_str k^(-b−S/2)), C/U=O(s_str), and error norm O(k^(S/2+2+b)). Low reservoir pairings made negligible by translation. Consequently

    |2ν⟨F_J,H⟩| ≤ C_shape s_str³/Cν + o(s_str³),

with C_shape depending only on the already fixed cutoffs, wave energy fraction, generator amplitude and ν if needed, not k or Cν (the explicit supporter scalings carry the s_str factors). Pick Cν sufficiently large after choosing M and shapes so this term cannot absorb the positive main pressure bound, and also large enough for the negative scalar drift in Section 3. Since ||H||²∼s_str² U_h^0(1−θ), 

    γ/s_str ≥ M − C_shape/[Cν U_h^0(1−θ)] − o(1) >1

for sufficiently large k. Thus γ>p (p/s_str→1) is achieved at the SAME real compact near-Gram-saturating states, with actual projected tensor and complete mixed viscosity retained. No uniform sign for general flows is implied.

## 5. Positive T_α via actual tiny very-high-derivative spectator (not prescribed forcing)

The preceding construction does not assign T_α sign. To enforce positive T_α at each of these finite states without changing the preceding strict conditions, use one additional compact smooth nonzero solenoidal packet v_a at very high scale Λ, with amplitude Λ⁻¹:

    u_a(x)=Λ⁻¹ v_a(Λ(x−x_a)).

For each fixed k this packet has U=O(Λ^-5), Z=O(Λ^-3), A=O(Λ^-1), P=O(Λ^-3), q norm squared O(Λ^-3), W_q norm squared O(Λ^-5), F_p norm squared O(Λ^-5), F_J norm squared O(Λ^-1). Its B3=||∇Lu_a||² is Λ||∇Lv_a||²→∞. All coefficients are actual fixed-ν scaled initial quantities. Its nonlinear GA=⟨N,L²u⟩=O(Λ^-1), Cν=O(νΛ^-1), C_p and Q=O(Λ^-3). From T_α=Y'−4Y²/Z and Y'=Q+C_p+Cν−2ν GA+2ν²B3, it therefore contributes a genuinely positive unbounded +2ν²B3 to Y' while its low moments and projected tensors vanish.

Choose supports disjoint, compensate the bounded low reservoir amplitude to keep exact total U_*, and choose translation x_a sufficiently far AFTER each finite Λ and k so cross nonlocal pressure/gradient pairings are arbitrarily small. For the Y' moment, pressure projection may be removed against L²u in GA; disjoint support gives local additivity, while C_p cross pressure Hessian pairings vanish by the smooth compact pressure sources' spatial decay and separation. Such choices are possible for each finite state even if required distances increase with Λ. All lower moments including K,χ,δ,η,ζ and γ are continuous under the displayed small norms (and finite translation-separated pairings); first pick k large enough for strict adverse limits, then choose Λ large enough that T_α>0 and all preceding margins and Gram closeness are preserved. In particular pressure generator and extra packet are not external forces; the true unforced full NS solution starts from this one combined compact solenoidal datum.

This is positive full signed α production caused here by genuine viscous evolution of a very small high-derivative spectator. It is **not** claimed that the dominant T_α is pressure-produced, nor that it persists on a uniform interval. Smooth local existence and continuity give a nonempty actual interval for each fixed datum satisfying these strict signs, without a prescribed evolution or a reset. The family has fixed U_*,ν and bounded K on these initial/short local record intervals, but different u₀ between tests.

**Verdict:** no static incompatibility of the requested near-saturation, adverse scalar and projected/α signs is possible in general. Actual full nonlinear temporal control over arbitrarily many regenerations, including HHHH renewal or singularity, remains a separate unanswered question. Full J_E/A and ¾D₃ remain intact. **GLOBAL REGULARITY — OPEN.**