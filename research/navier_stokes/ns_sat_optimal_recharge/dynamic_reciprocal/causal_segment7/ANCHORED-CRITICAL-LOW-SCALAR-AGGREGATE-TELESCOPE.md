# Critical endpoint scalar low receiver: summed-shell signed operator telescope
Extends the previous low scalar receiving bound exactly to γ=1/2 by summing the actual shell operators before estimating transport and diffusion. No logarithmic loss. Only the formerly uncovered receiver difference is assigned. Full homogeneous scalar increment part; high constant treated by the separate high-frequency bounds; no D3 debit.

## 1. Complete signed aggregate and frequency support
Keep the original current scalar full increment multipliers M_j(k) with |M_j(k)|≤C min(1,(r_j|k|)²). Let r_j=R0 2^-j, s_j=2^-j, Λ'_j=Λ0 s_j^-1/2, Λ0 R0≤1/2. Define fixed T_j=M_j P^rec_{|k|≤Λ'_j}, a scalar self-adjoint receiver on the original retained low/intermediate receiving support (r_jΛ'_j≤1/2). A sharp even contractive Fourier ball or a nested smooth cutoff supported in that ball works, chosen compatibly with the previous γ<1/2 receiver for an exact complementary difference. No sharp Lp result required.

Use actual monotone exterior selector ζ_j=1−θ(R_j/(r0 Q^-2)), 0≤ζ_j≤1, TV≤1. For a finite partial sum define T(t)=Σ ζ_j(t) T_j, a real even self-adjoint scalar Fourier multiplier. Because the RECEIVER support is |k|≤Λ'_j,
|T(k)|≤C |k|² Σ_{j:Λ'_j≥|k|}r_j²≤C min(|k|²,|k|^-2),
up to fixed R0,Λ0 constants. In fact for high |k| the first allowed j has s_j≤(Λ0/|k|)² and the dyadic square sum ≤C R0²(Λ0/|k|)^4. For low |k| all-shell dyadic square sum finite. All bounds uniform over finite truncation, Q, number of reactivations. Therefore ||T u||∞≤C√E by Fourier Cauchy with multiplier in L²(k), and ||∇²T u||₂≤C√E, ||∇²T h||₂≤C||h||₂ by Parseval. Sobolev after projection yields
||∇T u||₆≤C√E, ||∇T h||₆≤C||h||₂.
This is the crucial aggregate estimate; taking absolute shell norms before summation would lose the endpoint.

## 2. Full pressure-only signed prefix telescope, with all moving selector terms
Write h=|u|u, g=∇p true full pressure, Q_h=Σ D²h(u)[∂_i u,∂_i u]. For fixed T_j the exact full NS equation used previously is
F_j'=P(T_j,g)+ C(T_j)+V(T_j), F_j=⟨h,T_j u⟩,
P(T_j,g)=−⟨Dh(u)g,T_j u⟩−⟨h,T_j g⟩,
C(T_j)=⟨h,u·∇T_j u⟩+⟨∇T_j h,u⊗u⟩,
V(T_j)=ν[2⟨h,ΔT_j u⟩−⟨Q_h,T_j u⟩].
Summing exactly with ζ_j yields the time-dependent aggregate identity
Σ ζ_j P(T_j,g) = d(Σ ζ_j F_j)/dt − Σ F_j dζ_j/dt − C(T)−V(T),
in Stieltjes sense. No other time-dependent receiver frequencies (all Λ'_j fixed); all selector variation explicitly included. On each finite prefix the aggregate stock is bounded by C E^(3/2). Each individual |F_j|≤C r_j² (Λ'_j)^(7/2) E^(3/2)≤C s_j^(1/4) E^(3/2), so ∫Σ |F_j| |dζ_j|≤C E0^(3/2)Σ s_j^(1/4)<∞ uniformly. No sign assumed for F_j.

Transport AFTER summation:
|⟨h,u·∇T u⟩|≤C||u||_(18/5)^3 ||∇T u||₆≤C E Z,
since ||u||_(18/5)^3≤C√E Z by Sobolev interpolation. Second transport:
|⟨∇T h,u⊗u⟩|≤C||h||₂||u||_(12/5)²≤C E Z,
because ||h||₂≤C E^(1/4)Z^(3/4), ||u||_(12/5)²≤C E^(3/4)Z^(1/4).
Diffusion AFTER summation:
|⟨h,ΔT u⟩|≤C E^(3/4) Z^(3/4), |⟨Q_h,T u⟩|≤C√E Z.
The weak bounded D²h chain rule and all integrations match the original full homogeneous speed map. These terms are uniformly time-integrable by ∫Z and finite horizon; no use of D3. Pass from finite shell sums on each smooth strip by dominated convergence of the uniform symbol (or pressure pair increments for the original decomposition), and uniform prefix bounds. Thus the full low receiving pressure at this endpoint has uniformly bounded signed prefix integral.

## 3. Exact subtraction into the still-open scalar source
Subtract LOW PRESSURE INPUT as before, distinctly not the low RECEIVER. Direct bound for each endpoint receiver is C E²[r_j²(Λ'_j)² k_j⁴ +r_j² min(Λ'_j,k_j)^6], where k_j∼s_j^-1/6. Exponents are 2−1−2/3=1/3 and 2−1=1, both positive. No overlap with original extreme high scalar cosine or high scalar CONSTANT due to support r_jΛ'_j≤1/2. Subtract the old far SOURCE and seven anchored source allocations restricted to this receiver (their absolute estimates hold under further L² receiving projections). This gives a signed bound on the actual strong source in the new endpoint low receiver.

Do not count the previous low receiving bound twice: isolate the extra band Λ_j(old γ<1/2)<|k|≤Λ'_j by subtracting its already controlled signed low receiver prefix. Keep original high-input and source masks. If the separately newly credited ultra-high/adaptive receiver occupies any of this extra band, subtract its actual intersection, whose absolute estimate is unchanged under a further cutoff. If the separately proved adaptive RECEIVING PAIR radius allocation (452dc792) covers any of the extra band on r_j≤R_pair(t), subtract that exact overlap using its uniform absolute bound under complementary receiver projections. These two previous credits must themselves be made disjoint (for example first pair-radius, then high receiver only on r_j>R_pair); subtract each overlap once. We never differentiate the adaptive pair-radius cutoff or adaptive high receiver threshold in the new storage argument: only the old monotone ζ_j is differentiated, then the actual signed remainder is isolated by exact subtraction of previously bounded terms. This avoids any assumption of bounded variation for either adaptive threshold.

## 4. Remaining obligation
The actual matched scalar strong source remains I_hi,j applied to (Kμ_Rc−Kμ_Lad)χ_s d_i d_j, on pair shells not already paid by adaptive receiving pair radius, within Λ'_j<|k|<K_ad,j and the original retained receiving masks. If this interval is empty, nothing remains on that shell/time. Higher scalar intermediate/full increment and constant parts otherwise open. All traceless pressure already bounded independently by full-radius homogeneous projection identity; do not add another traceless allocation. No claims for unmatched variable-center/nonhomogeneous pressure, geometry, mixed viscosity. Full ¾D3 undiminished. No global proof.

This proof establishes the critical exponent 1/2 for the scalar low receiving telescope from known energy alone. It does not assert that a larger exponent is impossible by another signed mechanism.