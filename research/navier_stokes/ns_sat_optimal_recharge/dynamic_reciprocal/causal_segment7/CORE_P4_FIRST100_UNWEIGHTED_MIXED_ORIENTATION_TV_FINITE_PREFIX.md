# CORE: actual P4 first100 unweighted all-pair orientation variation on its verified finite prefix

**DOKAZANO, finite certified periodic prefix 0≤t≤0.01 only:** the actual full orientation quadratic's complete dyadic mixed-pair **unweighted absolute temporal variation** is finite on this P4 prefix, using its verified actual supremum H³ and integrated H⁴ only. This includes the centered W orientation coefficient with/without true 1/Z normalization. It is a gross analytic bound on the same actual continuum history, not a reconstruction of individual mixed signs or proof of a later uniform estimate. No future/pointwise H⁴ assumed; no numerical reset. No J_E/A or ¾D3 is spent.

Source actual P4 archive 417221e7b1e85115f631ffd07090e8faf743537c, P4_FULL_DEGREE4_LOW_CURVATURE_MATERIAL_H4_ARCHIVE.md, full original polynomial coefficient hashes and actual accepted first100 history preserved. This uses exactly its propagated H3 and integrated H4 certificate, not raw center only.

## 1. Exact signed unweighted mixed decomposition, finite-prefix hypothesis

On (2π)^3 normalized mean, use mean-zero u, sharp disjoint dyadic shells K_n=2^n, n≥0, bottom 0<|k|≤1, higher K_n/2<|k|≤K_n. These are a fixed complete partition of actual modes. Define T_n=∇² P_n curl u (all ordered derivatives), X_n=∇T_n. Then ∑||T_n||₂²=||u||dotH3², ∑||X_n||₂²=||u||dotH4². At every smooth time full unweighted F2=Σ C_nn+2Σ_{n<m} C_nm, C_nm=〈T_n,A_a(full ω) T_m〉. Positive regularizer a=a_*=137/256. General coefficient D(x,t) any real symmetric matrix: D=A_a, D=W A_a or D=W A_a/Z. Define C_nm^D=〈T_n,D T_m〉. D need not nonnegative for centered choices. No assertion of scalar trilinear sign transfer.

Actual projected NS derivative
`T_n′=Q_n+νΔ T_n,quad Q_n=∇² curl P_n N,quad N=−P_Leray(u·∇u).`
Compute exact Eulerian C derivative and integrate each viscosity term once by parts:
`(C_nm^D)′=<Q_n,D T_m>+<Q_m,D T_n>
−2ν<X_n,D X_m>−νΣ_l<∂l T_n,(∂l D)T_m>−νΣ_l<∂l T_m,(∂l D)T_n>+<T_n,(∂t D)T_m>.`
This is exact signed full orientation coefficient evolution including actual transport, pressure and migration implicitly in ∂t D; no pressure or cutoff movement omitted. It agrees with the material version after its two transport and matrix diffusion terms are integrated, but using Eulerian derivative here avoids counting them twice. D_ t is literal ∂t D, not D_t material derivative. Note off-diagonal viscosity terms and centered D can be signed; no assumed individual dissipation sign. In full pair sum offdiagonals counted twice via ordered n,m. Crucially this derivative requires only H4 instead of H5 for velocity in the viscosity pairing.

Let m=sup actual dotH3 u on the verified prefix and I4=∫ actual dotH4 u². Source certified m=25174987197469/5000000000000<6, I4<109 by direct exact rational archive comparison, T=1/100, ν=1/1000. No later bounds. Exact initial Fourier coefficients of original_axial_highorder_h1_exact.py give U0=1584/256=99/16, Z0=2192/256=137/16. Since actual true growing records certified on these 100 intervals, Z≥Z0>8 throughout. Use z=8 as a strict coarse positive denominator lower bound.

## 2. Absolute spatial pair sum lemma, phase correlations intact

For any two band-restricted tuples f_n,g_m, define ||f||ℓ²²=Σ||f_n||₂² etc. Periodic frequency lattice counting and Fourier Cauchy give
`||f_n||∞≤(2K_n+1)^(3/2)||f_n||₂≤6 K_n^1.5||f_n||₂,quad ||f_n||₄≤3 K_n^.75||f_n||₂.`
These apply to tuples using Euclidean coefficient norm. For matrix coefficient D denote d0=||D||op,∞, d2=||∇²D||₂ (Frobenius tensor norm). For comparable |n−m|≤2, direct L² pairing bound and finite 5 diagonals give sum ≤5d0||f||ℓ²||g||ℓ². For m≥n+3, product f_n g_m Fourier support at frequencies ≥K_m/2−K_n≥3K_m/8, hence only D frequencies ≥K_m/4 enter (exact support, not assumed phase decorrelation). Thus
`|<f_n,D g_m>|≤||f_n||∞||g_m||₂ ||P_{≥K_m/4}D||₂≤96 d2 (K_n/K_m)^1.5 K_m^-.5 ||f_n||₂||g_m||₂.`
Since K_m≥1, use geometric Schur row sum S_1.5=1+2/(2^1.5−1)<3. Include symmetric far pairs. Hence
`Σ_{n,m}|<f_n,D g_m>|≤Cpair ||f||ℓ²||g||ℓ²,quad Cpair=5d0+288d2.`
This bounds actual signed cross contractions in absolute value, not zeroing phase overlaps. For smooth dyadic annuli [K_n/2,2K_n], choose |n−m|≥4 for far support, comparable seven diagonals and bounded overlap; same proof yields adjusted fixed constants. P4 uses the sharp partition above.

For mixed gradient viscosity term, (|T_m|₂≤2 K_m^{-1}|X_m|₂) (bottom nonzero integer frequency included). Denote d1=||∇D||₄. Comparable pairs:
`|<X_n,∇D T_m>|≤||X_n||₂ d1 ||T_m||₄≤6d1 K_m^(-1/4)||X_n||₂||X_m||₂,`
sum ≤30d1||X||ℓ²². For far m≥n+3, X_n low: ||X_n||∞≤6K_n^1.5||X_n||₂, T_m L²≤2K_m^-1 X_m, high coefficient ∇D tail≤4K_m^-1 d2; factor 48 d2 r^1.5 K_m^-.5. For far n≥m+3, T_m low: ||T_m||∞≤12K_m^.5 X_m, X_n L², high ∇D tail≤4K_n^-1 d2; factor 48 d2 r^.5 K_n^-.5. S_.5=3+2√2<6, use larger symmetric kernel. Consequently
`Σ_{n,m}|<X_n,∇D T_m>|≤Cmix ||X||ℓ²²,quad Cmix=30d1+288d2.`
These contractions include sum over derivative indices and use tensor Hölder, with Frobenius coefficient norm. No uniform high-frequency phase incoherence.

Finally with dt2=||∂t D||₂,
`Σ_{n,m}|<T_n,∂tD T_m>|≤dt2(Σ ||T_n||₄)²
≤36 dt2 [Σ K_n^-1/2] ||X||ℓ²² <126 dt2||X||ℓ²²`
by K_n geometric, sum 1/(1−1/√2)<7/2. This also handles actual centered migration without attributing it to a spectral label.

## 3. Actual nonlinear forcing and finite-prefix total variation

Pressure projection bounded in L²; curl plus Hessian derivative symbol has order3. Exact Fourier/product estimate
`||Q||₂≤||∇³(u·∇u)||₂≤67 m ||u||dotH4.`
Proof: ordered Leibniz terms ≤||u||∞ H4+4||∇u||∞ H3+3||∇²u||₄². Source periodic bounds ||u||∞,||∇u||∞,||ω||∞≤8m and periodic H¹→L⁴≤3 for mean-zero differentiated fields give (≤8m H4+32m H3+27m²≤67m H4). H4≥m(t) at each nonzero-frequency time; sup m outside. No L∞ Leray bound. Actual Q_n=P_n Q, same partition, Σ||Q_n||₂²=||Q||₂². All uses are on actual certified field, not isolated degree-four center.

Integrate the exact mixed derivative identity using pair lemmas:
`Σ_{n,m}∫_0^T |(C_nm^D)′| ≤ 134 Cpair m²√(T I4)+2ν(Cpair+Cmix)I4+126 dt2 I4.`
Here d0,d1,d2,dt2 are uniform actual prefix bounds. All finite partial sums first, then monotone convergence of absolute integrands; no unweighted sum interchanged using conditional cancellation. Endpoint absolute convergence at smooth times via same pair lemma with T L², and time absolute variation now finite uniformly on verified prefix. It follows actual full D quadratic signed endpoint/derivative bookkeeping justified there. No future assumption or reset.

This estimate controls total unsigned pair variation, NOT actual positive production sign or identity of which receiver is reborn. It is deliberately coarse and may obscure cancellation; the exact signed expression above remains the physical ledger.

## 4. Explicit actual orientation D=A_a bound

For a>1/2, matrix A=I−ω⊗ω/(R+a), operator norm≤1, Frobenius≤2, first derivative norm≤2/√a<3, second bilinear norm≤8/a<16 via previous orientation entropy Hessian inequality (diagonal bound extends to symmetric bilinear by polarization). Since ω_t=νΔω−u·∇ω+q, actual ||ω_t||₂≤Ω=νm+16m²<577. Thus coarse rational bounds using m<6:
`d0≤1, d1≤3||∇ω||₄≤9m<54, d2≤3||∇²ω||₂+16||∇ω||₄²≤3m+144m²<5202, dt2≤3Ω<1729.`
With √(T I4)<11/10, Cpair≤1,498,181 and Cmix≤1,499,796. Inserting gives unweighted sum TV <8·10^9 (direct rational arithmetic). This is finite but extremely loose; not an observed numerical variation or sign certificate. Core value is finite unweighted bound from verified prefix norms and all mixed pairs, without assuming H5.

## 5. True centered W migration coefficient and normalization

Use actual density ρ=|ω|²/Z, b=log(1+ρ) (source fixed entropy ε_density=1), B=∫ρ b, W=b−B, mean ρ=1. Hence ||W||∞≤ρ_max≤64m²/z<288. Derivative estimates with actual z>8 and m<6:
`||∇ρ||₄≤48 m²/z<216,quad ||∇²ρ||₂≤34m²/z<153,`
`||ρ_t||₂ ≤16mΩ/z +16m³Ω/z²<38082,quad |Z′|≤2mΩ<6924.`
Proof uses ρ_t=2ω·ω_t/Z−ρ Z′/Z, ||ρ||₂≤8m²/z, ∇²R product bounds and periodic L4. No time differentiating numerical spectral weight. Thus
`||∇W||₄≤216,quad ||∇²W||₂≤153+216²=46809,quad ||∂tW||₂≤(ρ_max+2)||ρ_t||₂<11043780.`
Here B′=∫[log(1+ρ)+ρ/(1+ρ)]ρ_t included exactly, |B′|≤(ρ_max+1)||ρ_t||₂. This is actual centered density migration, not spectral-cutoff motion.

For D=W A_a use product estimates
`d0≤||W||∞,quad d1≤||W||∞||∇A||₄+2||∇W||₄,`
`d2≤||W||∞||∇²A||₂+2||∇W||₄||∇A||₄+2||∇²W||₂,`
`dt2≤||W||∞||∂tA||₂+2||∂tW||₂.`
Conservative rational constants: d0≤288,d1≤15984,d2≤1615122,dt2≤22585512. Then same all-pair sum TV <3·10^12. For actual normalized D=W A_a/Z, divide spatial constants by z and retain product time derivative `∂tD=∂t(WA)/Z−(Z′/Z²) WA`; additional term ≤2 Wmax |Z′|/z². Coarse d0≤36,d1≤1998,d2≤201891,dt2≤2885505. Then unweighted pair TV of this *centered-normalized actual storage* <4·10^11. All numerical upper bounds derive from rational overestimates, no unprotected decimals, no later-time H4. Again enormous overbounds, not physical measurements.

## 6. P4 exact acceptance, migration/refill and limitations

As proven in CORE_MIXED_ORIENTATION_P4_FULL_DEGREE4_ACCEPTANCE_AUDIT.md: actual source archive has low receiving energy strictly positive 100/100, low-mediated higher spectral curvature positive 99/100, unique undecided index0 [0,.0001] not negative. The new estimate only establishes absolute mixed finite-prefix variation; it does not calculate the 100 interval projected F2 derivatives, prove true pair production positive, or certify spectral curvature equals projected F2. Actual orientation quotient and each signed pair source would need its own exact reconstruction and error enclosure.

For fixed sharp bands T_n actual evolution on same prefix, exact Duhamel splits old viscous propagation and new full nonlinear forcing as in CORE_INTERBAND_MIGRATION_BIRTH_LIFETIME_FIXED_HISTORY_AUDIT.md. No unique packet label unless one defines such projectors, no double count across overlapping windows. Initial high receiver H empty exactly, later nonzero because archived strict spectral receiving source, so C_react as ratio to exactly zero initial high storage is undefined (not a universal finite factor). For any later ratio after decay/new growth, must certify both times/events for same actual projected store; finite total variation or spectral donor signs do not by themselves establish such an event or its ratio. No actual per-packet labels, no invented individual .08865 comparison: this proof concerns P4 first100 only.

This finite verified prefix result exploits actual certified m,I4, which may grow without bound approaching arbitrary T*. Therefore it does NOT establish uniform unweighted pair TV globally, infinite one-fluid regeneration control, or global regularity. It is a rigorous answer for the requested same P4 compact time interval, with the original critical cumulative unweighting beyond available norms still OPEN. J_E/A and ¾D3 untouched.
