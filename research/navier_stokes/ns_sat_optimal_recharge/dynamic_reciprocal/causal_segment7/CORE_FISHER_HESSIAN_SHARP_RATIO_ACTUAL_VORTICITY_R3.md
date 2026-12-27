# CORE: Fisher/Hessian scalar obstruction realized by actual smooth solenoidal vorticity

**DOKAZANO, local:** the proposed scalar inequality
`∫(ρ+ε)|∇log(ρ+ε)|^4 ≤ 8 ∫(ρ+ε)|∇²log(ρ+ε)|²`
fails on smooth finite-energy solenoidal R³ velocity data with ρ=|curl u|²/Z, Z=||curl u||², ε>0. It can fail simultaneously with χ>1 and strict total Z′>0 for actual full NS. The ratio tends arbitrarily close to 9 in the shear construction. This does not decide the sign of the whole signed J′ identity or its cumulative integral.

## 1. Scalar profile with zero velocity potential moments

Choose δ∈(0,1/8), a fixed C∞ smooth flat transition θ(t) equal 0 for t≤1 and 1 for t≥2, 0≤θ≤1, whose derivatives near onset have the usual exponential flatness so θ′^4/θ² integrable (for example the standard exp(−1/t) smooth step). Similarly take a fixed flat cutoff θ_end equal 1 on [0,1], zero past 2. Define w0δ(x)=θ(x/δ) x^{3/2} θ_end(x) for x>0, 0 else. Then w0δ=x^{3/2} on [2δ,1]; smooth compact support, vanishes flat at endpoints. Add two fixed nonnegative smooth flat disjoint correction bumps supported in disjoint intervals beyond x=3 and x=5, each normalized to integral 1, distinct mean locations m1,m2. Their signed coefficients solve the two-by-two nonsingular system
`∫wδ=0,quad ∫xwδ=0,quad wδ=w0δ+b1(δ)κ1+b2(δ)κ2.`
Coefficients are bounded uniformly in δ since moments of w0δ are bounded and m1≠m2. All nonzero support pieces stay disjoint, so no sign-crossing simple zero occurs. There is a compact smooth fδ with fδ''=wδ, for instance fδ(x)=∫_{−∞}^x(x−t)wδ(t)dt; both moments make fδ vanish after the last bump.

For each fixed δ,
`∫ (wδ′^4/wδ²)+∫wδ″² <∞`,
interpreting integrands zero in open zero regions and taking their flat extension/improper integrals. Indeed the fixed smooth flat cutoff and correction bumps have finite such integrals. On the lower transition x~δ, wδ=δ^{3/2} w_shape(x/δ), wδ′=δ^{1/2} w_shape′, wδ″=δ^(-1/2) w_shape″; both displayed integrands scale δ^-1 and integration gives O(1). The upper transition and correction bumps uniformly contribute O(1).

For rδ=wδ², on [2δ,1] log rδ=3log x, (log rδ)′=3/x, (log rδ)″=−3/x². Thus
`∫ rδ |(log rδ)′|^4 = 81 log(1/(2δ))+O(1),`
`∫ rδ |(log rδ)″|² = 9 log(1/(2δ))+O(1).`
The off-core O(1) bound follows by the derivative bounds above, using rδ|(log rδ)′|⁴=16 wδ′⁴/wδ² and rδ|(log rδ)″|²=4(wδ″−wδ′²/wδ)². Hence ratio→9.

## 2. A genuine compact 3D solenoidal velocity and positive regularizer

Fix a nonzero smooth nonnegative compact envelope φ(y,z) with flat cutoffs, and L≫1. Set ψ(x,y,z)=fδ(x)φ(y/L,z/L), u_L=(∂yψ,−∂xψ,0). Exactly div u_L=0, smooth compact support. Its vorticity
`ω=(∂x∂zψ, ∂y∂zψ, −∂x²ψ−∂y²ψ)`
is actual curl, not freely assigned. In scaled transverse coordinates y/L,z/L, ω→(0,0,−wδ(x)φ), with all finite derivative expansions and uniform compact support in those coordinates. In physical gradients, transverse derivatives carry L^-1. Let R_L=|ω_L|² and η>0 an unnormalized regularizer. Define
`N_{η}(u)=∫(R_L+η)|∇log(R_L+η)|⁴,quad D_{η}(u)=∫(R_L+η)|∇²log(R_L+η)|².`
Integrands vanish off support since log(R_L+η) constant there. For each fixed δ,η>0, direct uniform derivative convergence/dominated convergence in scaled coordinates gives as L→∞
`L^-2 N_η(u_L)→∫(wδ²φ²+η)|∂x log(wδ²φ²+η)|⁴ dxdydz,`
`L^-2 D_η(u_L)→∫(wδ²φ²+η)|∂x² log(wδ²φ²+η)|² dxdydz.`
Then as η↓0 both limits converge to ∫φ² times the corresponding one-dimensional scalar integrals above. To justify dominated convergence, write R=wδ²φ², R_x=2ww′φ², R_xx=2(w′²+ww″)φ².
`(R+η)|∂x log(R+η)|⁴=R_x⁴/(R+η)³≤16φ² w′⁴/w²`
and
`(R+η)|∂x² log(R+η)|²≤ 2R_xx²/(R+η)+2R_x⁴/(R+η)³
≤ 8φ²(w′²/w+w″)²+32φ²w′⁴/w².`
These majorants are integrable by the preceding construction; at open zeros derivatives vanish. Therefore choose one sufficiently small fixed δ to give ratio>8, then η>0 small, then L large. The resulting actual compact solenoidal field satisfies Nη>8Dη with strict positive margin.

The physical normalized density ρ=R_L/Z, with ε=η/Z>0, gives exactly ∇log(ρ+ε)=∇log(R_L+η), and both integrals weighted by (ρ+ε) are divided by Z. Thus their ratio is identical. No denominator division by a vanishing density at finite η.

## 3. Preserve the counterexample on a genuinely growing high-excess NS field

Choose a separate smooth compact solenoidal seed v with P[v]=∫ω·Sω>0 (e.g. the Gaussian axisymmetric no-swirl seed of CORE_CHEAP_METRIC_FINITE_DISJOINT_REGENERATION_R3.md, sign reversed, then cut off its streamfunction at large radius; compact velocity convergence in all fixed Sobolev norms preserves strict P>0). For each B≫1 put
`v_B(x)=B v((x-x_B)/B)`,
translated so its compact support disjoint from u_L. This is not a time-scaling ansatz; it is a valid new initial datum. Its U_B=B^5 U[v], Z_B=B³Z[v], A_B=B A[v], P_B=B³P[v]. The vorticity amplitude is O(1) because the spatial length is B, and all its derivatives scale by inverse powers of B. Exact Fisher contributions at fixed η satisfy
`N_η(v_B)=B^-1 N_η(v),quad D_η(v_B)=B^-1 D_η(v)`,
where the reference uses R=|curl v|² (not the normalized density). Both are finite at η>0. This exact scaling is unchanged by translation.

The combined compact velocity u_L+v_B has disjoint support, so U,Z,A,P, unnormalized Nη and Dη add exactly. In particular for B large enough:
- Nη>8Dη remains true, as the added difference is O(B^-1) and the original strict margin is fixed;
- Y=P−νA>0, since P_B~B³ and viscous A_B~B dominate the fixed shear contributions;
- χ=UY/(ν Z²)~B²[U[v]P[v]/(ν Z[v]²)]→∞.
Use ε=η/Z for this combined field, now normalized by its actual full enstrophy, so the ratio is unchanged. For any prescribed ν>0 this yields active χ>1 with actual total Z′=2Y>0, using the full pressure determined by −Δp=tr((∇u)²).

If common initial energy U*>0 is desired, apply exact NS scaling uλ=λu(λx,λ²t) at the same ν, λ=U/U*, and choose ελ=λ³ε since ρλ=λ³ρ(λx). Both normalized Fisher quartic and Hessian terms then scale λ⁴ and the ratio is preserved. χ and strict Z′ sign are preserved. The regularizer is positive but changes under that natural scaling; no assertion for a prescribed fixed numerical ε independently of datum is needed to disprove an inequality uniform in ε.

The true full NS local smooth solution from each constructed compact datum exists, with pressure solved by the actual Poisson equation, and χ>1,Z′>0 and strict Fisher ratio>8 persist for sufficiently small positive time by continuity of the regularized functionals on sufficiently high finite Sobolev norms. Integrals over R³ remain continuous since ∇ω and ∇²ω controlled in such norms, and η>0 (or fixed normalized ε>0 on the local trajectory). The remote addition is an initial superposition only; subsequent evolution is the full coupled NS solution, not a sum of independent trajectories.

## 4. Scope

This is an actual divergence-free vorticity realization of the scalar functional obstruction, with full 3D compact velocity, no fictitious arbitrary stress or vorticity, and optional active high excess χ>1. It disproves a uniform coefficient 8 for the stated Fisher/Hessian inequality, including use as a universal pointwise-in-time selector on positive enstrophy growth. It does NOT prove that full signed J′ has either sign, since all T, covariance, strain and diffusion terms must remain in the exact identity; it does not disprove a time-integrated signed estimate or any fixed-data cumulative bound. No singular solution, no infinite regenerative example, no spending of J_E/A or ¾D3.
