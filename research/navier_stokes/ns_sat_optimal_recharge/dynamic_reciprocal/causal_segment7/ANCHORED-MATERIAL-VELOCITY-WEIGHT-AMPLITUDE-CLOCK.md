# Material velocity weight: normalized log action and signed actual amplitude excess
Two uniform actual-pair amplitude clocks from known energy and weighted palinstrophy: absolute normalized log-rate action on high amplitude and signed (not absolute variation) positive amplitude excess moments, including p=1 actual W. Neither controls the extra critical relative-velocity-square weight or closes R_rem. No new D3 debit.

## 1. Near-axis matrix extension of axial weight, with all orientation terms
Actual pair U,V, d=U−V, ρ=|x−y|, n=(x−y)/ρ, q=n·d, z=d−qn, b=−q/ρ (signed), w=(|U|+|V|)/2, D=D₂. Use full h(u)=|u|u or fixed-cap h_e(u)=|u|²u/(|u|+W_cap), as in actual diagnostics. Define true velocity-chord averaged Jacobian
𝓗=∫₀¹ Dh((1−θ)V+θU)dθ, δh=𝓗 d.
For full h, Dh(v)=|v|(I+ξξᵀ), eigenvalue ratio≤2. For fixed soft cap, Dh eigenvalues e(r)=r²/(r+W_cap) and e+r e', ratio between2 and3 when r>0. Both maps have bounded weak D²h (for fixed cap, uniform bounds follow from e' and r e'' bounded). Hence 𝓗 positive semidefinite, condition ratio≤3, ||𝓗||≤Cw. At zeros retain undivided expressions; high amplitude weights below strictly positive.

Define actual longitudinal amplitude
W_n=(κ+3) nᵀ𝓗 n, κ=1/4.
Then actual critical tensor B=δhᵀ(κI+3nnᵀ)d has exact decomposition
B=W_n q²+(2κ+3)q zᵀ𝓗 n+κ zᵀ𝓗 z.
On exact axis z=0 this is precisely B=W_n q² and W_n the scalar secant coefficient times κ+3. Near-axis cross terms remain explicit, with no division by z,q or b. At all amplitudes W_n≤Cw. For full h, ∫₀¹ |(1−θ)V+θU|dθ≥(r²+s²)/(2(r+s))≥w/2 by reverse triangle (r=|U|,s=|V|), so W_n comparable w. For capped map, ∫e≥∫|vθ|−W_cap≥w/2−W_cap, hence also comparable at sufficiently high speeds; upper bound suffices below.

Let a_U,a_V be actual full material accelerations. Direct chain rule gives D𝓗=∫ D²h(vθ)[(1−θ)a_V+θa_U] dθ. This is the derivative of the VELOCITY chord (not assuming that intermediate physical positions are material). Thus
D W_n=(κ+3)[2(Dn)ᵀ𝓗 n+nᵀ(D𝓗)n],
|D log W_n|≤C[|Dn|+(|a_U|+|a_V|)/W_n]
on W_n>0, using condition ratio. Dn=z/ρ remains actual angle evolution even near axis. Fixed cap only; if cap moves include its true explicit derivative, not bounded here.

## 2. Absolute high normalized amplitude clock on actual pair radial kernel
Use actual smooth annular K_j(y)=χ_j(y)ρ^-3, r_j=R0 2^-j, s_j=r_j/R0. At each fixed y, translation invariance and W_n≤Cw give ∫_X W_n²≤C E. For high amplitude threshold L_j=L_*s_j^-δ Q^(1/2), δ>0, actual high set W_n≥L_j has X-measure ≤CE/L_j². These bounds hold with any further nonnegative selectors ≤1 including full actual material histories, because we estimate absolute source. Therefore
∫_X 1_{W_n≥L_j} (|a_U|+|a_V|)/W_n ≤ C√E ||a||₂/L_j²,
∫_X 1_{W_n≥L_j}|Dn| ≤ C√(E Z)/L_j
using ||δ_y u||₂≤ρ√Z.

Full NS a=−∇p+νΔu gives ||a||₂≤C Z^(3/4) A2^(1/4)+ν√A2 by true Poisson projection and Sobolev. Let a_clock=A2/M² (avoid confusion with vector acceleration), M=Z0 Q. Then after dividing L_j², the pressure time factor is C s_j^(2δ) Q^-1/2 Z^(3/4) a_clock^(1/4), viscous factor Cν s_j^(2δ)√a_clock, and angular factor C s_j^δ Q^-1/2√Z. All are integrable uniformly by same ∫Z≤E0/ν, ∫a_clock≤P*, finite T, Q≥1 and Hölder. Annular K_j integrates to uniform constant in y; shell geometric sums converge BEFORE time. Hence
∫₀ᵗ Σ_j ∫∫ K_j 1_{W_n≥L_j} |D log W_n| dXdy ds ≤ C_T.
This is absolute normalized amplitude action, including near-axis and fully nonaxial directions. No b/angle division, no W bounded, no future reaction. If using actual log excess log_+(W_n/L_j(t)), include derivative −1_high L_j'/L_j. Its integral is bounded by CE L_j^-2 |L_j'/L_j|, shell sum and monotone record ∫Q^-1 dlogQ finite. No assertion for any additional unweighted amplitude factor.

## 3. Upgrade to signed actual positive-excess amplitude and moments
For same W_n and any 1≤p<q≤5/3, define actual positive excess E_p=(W_n^p−L_j(t)^p)_+. Choose L_j=L_* s_j^-δ Q^β with fixed β≥0 (β=0 allowed), δ>0. This is a material threshold, not a smoothed velocity. Weak chain rule:
D E_p=1_{W_n>L_j}[p W_n^(p−1) D W_n−p L_j^(p−1)L_j'].
On any shell with actual old exterior ζ_j(t) (monotone BV≤1) and radial K_j, material divergence-free flow of pair coordinates gives exact
∫₀ᵗ∫ ζ_j K_j D E_p
=[∫ ζ_j K_j E_p]_0^t−∫₀ᵗ∫ ζ_j' K_j E_p−∫₀ᵗ∫ ζ_j (D K_j) E_p.
All material pair histories retained; no reset at high-threshold crossings. This uses only radial/time selector ζ_j (arbitrary pair selectors would require their own derivative and are NOT claimed here). The derivative D K_j= q[χ_j'ρ^-3−3χ_jρ^-4] is bounded in norm by C |b| ρ^-3 on full annular support including derivative support.

Endpoint ∫_X E_p≤L_j^(p−2)∫W_n²≤CE L_j^(p−2). Hence shell endpoints and ζ_j BV cost sum geometric s_j^[δ(2−p)]. For flux,
||E_p||₂≤L_j^(p−q)||W_n||_(2q)^q≤ C L_j^(p−q) E^((3−q)/4) Z^((3q−3)/4)
by Sobolev interpolation of both endpoint velocities (q≤3 suffices spatially). The chord b² estimate ∫_X b²≤Z at fixed y gives flux
∫_X |b| E_p≤ C L_j^(p−q) E^((3−q)/4) Z^((3q−1)/4),
uniformly time-integrable because q≤5/3, Q≥1 and finite ∫Z. Shell sum coefficient s_j^[δ(q−p)] strictly summable. The omitted threshold derivative when converting D E_p to actual amplitude rate is not discarded: its integrand ≤CE L_j^(p−2)|L_j'/L_j|, shell sum and ∫Q^[β(p−2)] dlogQ finite when β>0; zero for β=0.

Consequently the actual signed weighted excess moment production
∫₀ᵗ Σ_j ∫ ζ_j K_j 1_{W_n>L_j} p W_n^(p−1) D W_n
has uniform two-sided prefix bound for every such p,q. p=1 is signed cumulative actual amplitude W_n, not its logarithm. This is the same material positive-excess chain through arbitrarily many crossings and is equivalently a net threshold-layer transport identity via (W−L)_+=∫_L∞ 1_{W>λ}dλ. It does NOT bound positive variation or absolute dW on all amplitudes. Layer-cake cannot erase the signs or introduce a missing factor W into the previous absolute log clock.

## 4. Precise critical-production obstruction
The actual axial critical source includes additional q² weight: S=W_n q²/ρ³ and amplitude force q² D W_n/ρ³. In full 3D only its longitudinal component has this form; the z cross terms in §1 are actual and remain. For p=1 the exact weighted product telescope is
∫ ζ K q² D E_1 = [∫ ζK q² E_1] −∫ E_1[ζ'Kq²+ζ(DK)q²+2ζK q Dq].
To recover high-amplitude q² D W_n add threshold term ∫ζK q² 1_high L_j' with its true sign. Here Dq=|z|²/ρ+n·δa, so there is an actual pressure/viscosity covariance 2 E_1 q Dq, as well as critical terminal stock, radial drift and moving cutoff. None controlled by the signed moment clock because ∫ J stock exposure bounds time integral, not endpoint, and the extra q² weight may correlate with accelerating amplitudes. The above absolute normalized action also cannot simply be multiplied by unbounded B. At comparable receiver/source projected pressure, no x,y-dependent amplitude mask is commuted with those projections. These auxiliary clocks therefore do not create a new closed actual R_rem share. Existing scalar radial/viscosity matching and ¾D3 undiminished. No claim of mandatory recovery or regularity.