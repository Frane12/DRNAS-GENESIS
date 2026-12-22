# UNIFIED-PHYSICAL-CLOSURE26: exact shared square, conditional continuation, inactive obstruction

For smooth unforced finite-energy whole-space solutions, put r=|ω|, ξ=ω/r on r>0, S=sym∇u, a=(ξ·Sξ)_+, E=||u||₂²/2, Z=||ω||₂²/2, P=∫ω·Sω, D=||∇ω||₂², F=(P−νD)/Z², dτ=Zdt, M(t)=max_{s≤t}Z(s). This note uses Z>0; zero enstrophy gives the zero finite-energy flow. Write w_j=∂jω, S_j=∂jS, A=S−2aI/3, and d_p=ξ·∇p. All integrals below without time limits are spatial. Smoothness and sufficient Sobolev decay are assumed on compact subintervals; cutoffs can justify integrations by parts. Coefficients over r=0 are assigned zero within r²-weighted integrals.

## 1. Shared geometry and pressure square

For f=(ω·Sω)_+³/|ω|⁴ extended by zero, GEOMETRIC25 gives W_j=∫r²a^j and W₃'=−W₄+B_align with
B_align=3∫r²a²(|(I−ξξᵀ)Sξ|²−ξ·∇²pξ)−ν∫Σ Hess f[(w_j,S_j)]².
The density of that joint Hessian is exactly

    6r²a |∇a|² + 6a² Σ w_j·A w_j + 12a² Σ w_j·S_j ω.

To verify, at a>0 differentiate r²g(α) along a straight joint direction, g(x)=x³, q=ω·Sω=r²α. Substitute r²α''=q''−α(r²)''−2(r²)'α' and q''=2w·Sw+4w·S_jω. The cross derivative cancels, leaving the three displayed terms. The cubic positive part is C² through α=0; at ω=0 GEOMETRIC25's locally C^{1,1} chain rule applies a.e.

Use div ω=0 to rewrite the pressure term as
−3∫a²ω·∇²p ω=6∫r²a(ξ·∇a)d_p+3∫a²∑ω_j w_j·∇p.
Completing the square against the alignment-gradient portion of νD_f gives the full exact identity

    B_align = −6ν∫r²a |∇a − ξ d_p/(2ν)|²
              + (3/(2ν))∫r²a d_p²
              + 3∫r²a² |(I−ξξᵀ)Sξ|²
              + 3∫a² Σ w_j·[ω_j∇p−4ν S_jω]
              − 6ν∫a² Σ w_j·A w_j.

It combines an actual shared gradient, not two time-integrated peak magnitudes. Pressure and the differential strain enter a second shared linear term; A cannot be a globally positive metric since tr A=−2a. Neither div ω=0 nor trace-free S forces the last quadratic expression nonnegative: the GEOMETRIC25 compatible local jet has ∂yω=e_x, A_xx<0. The unavoidable remaining positive longitudinal pressure cost is a weighted pressure-gradient square, not controlled by the original unweighted energy identity ∫Zdt≤E₀/(2ν). Nor does the identity guarantee favorable sign of the curvature/differential-strain cross term. It shows where additional physical absorption would have to act. It is not evidence that these terms are uncontrollable by the full same-flow dynamics.

The pressure equation −Δp=tr((∇u)²) determines p up to a time-dependent constant in this class; the square uses its gradient and is invariant under that freedom. The near/far strain decomposition bounds far *stretching*, not this pressure cost; applying the far estimate to the latter without differentiation and a new pressure estimate would be invalid.

## 2. A noncircular sufficient physical source envelope

On {a>0}, set
C=3(|(I−ξξᵀ)Sξ|²−ξ·∇²p ξ)−6νr⁻² Σ[w_j·A w_j+2w_j·S_jω],
and set C=0 otherwise. Its terms are assembled with signs before taking C_+. Whether the local r⁻² factor produces nonintegrability is an explicit part of the hypothesis, not a removable technicality. Drop only the nonpositive −6ν∫r²a|∇a|² from the unsquared budget; weighted Hölder yields

    B_align ≤ ∫r²a² C_+ ≤ W₃^(2/3) (∫r² C_+³)^(1/3).

Since K_*=(W₃/2)^(1/3) M^(-4/3), as proved in GEOMETRIC25, the exact source contribution is ℛ_*=B_align/(3·2^(1/3) Z M^(4/3) W₃^(2/3)) on W₃>0. Thus a standalone physical spacetime sufficient condition is

    ∫_0^T M^(-4/3) (∫r² C_+³)^(1/3) dt < ∞.

It assumes neither finite J+ nor pointwise F nor convergence of all derivatives; it is not shown for arbitrary initial data and can be stronger than the signed-prefix estimate. The square in §1 is useful if bounds genuinely couple its positive pressure cost to the negative square; taking positive parts term by term cannot recover that cancellation. For the weaker signed condition keep all of B_align and require uniform upper prefixes ∫1_{K_*>δ}ℛ_* dτ over t<T and δ>0. Then K_*τ + (F_+²/12)(Z/M)^(4/3) ≤ ℛ_* wherever K_*>0. Clipping (K_*−δ)_+, followed by monotone convergence of the nonnegative dissipation, yields a finite weighted cost. On advancing records Z=M and d log M/dτ=F_+ a.e. Cauchy–Schwarz bounds log(M/Z₀) by the square root of that weighted cost times τ, so standard H¹ continuation applies. No inactive interval is removed from ℛ_*.

## 3. Exact obstruction: positive physical residual in inactive phase

On the periodic cube the ABC field u=(sin z+cos y,sin x+cos z,sin y+cos x) has curl u=u and Δu=−u. At the origin ω=(1,1,1) and the strain has off-diagonal entries 1/2, hence α=1; W₃,W₄>0. The ABC field is steady Euler (u×ω=0), so W₃'=0 there implies 3I=W₄. Unforced NS evolves this field exactly by heat decay u(t)=e^(−νt)u(0); f has common-amplitude degree five, hence ∫Σ Hess f[(w_j,S_j)]²=5 W₃ at each snapshot. More generally the eigen-shell constant is 5k² for Δu=−k²u. An amplitude factor b makes W₄/W₃ grow linearly in b, so B_align=W₄−5νW₃>0 at sufficiently large b. Yet P=0 by the periodic integral of u·∇(|u|²/2), and H=−νD<0. The signs coexist on a nonzero time interval. No local or signed residual monotonicity on all inactive phases follows.

To obtain smooth compact whole-space initial data with these strict signs, take curl of χ_L times the periodic vector potential of the amplitude-scaled ABC field, χ_L=1 in a cube containing O(L³) repeated periods and 0 outside a fixed-width shell. All finite-order velocity/vorticity derivatives are uniformly bounded in this shell (volume O(L²)). The pressures differ from χ_L times the periodic pressure by Poisson inversion of a shell source with L² norm O(L). The Hessian difference has L² norm O(L) by the Fourier multiplier bound, and its pairing with the alignment multiplier is O(L^(5/2)) by Cauchy–Schwarz. This is o(L³). Hence both H<0 and B_align>0 persist in the compact data for large L. Local smooth existence and continuity preserve the strict signs at short positive times, with M constant there.

For these data a short signed prefix ∫ℛ_*dτ is strictly positive (W₃>0, and a small clipping δ keeps this whole short interval). Under fixed-ν scaling u_λ=λu(λx,λ²t), E scales λ^-1, Z,M,K_* scale λ, B_align scales λ⁹, ℛ_* scales λ² and τ scales λ⁻¹. Thus the signed prefix grows as λ at physical length λ⁻². There is no uniform bound depending only on an energy ceiling, fixed ν and a physical-time ceiling, even for this inactive obstruction. This does not refute a bound per full datum, an upper bound after subtracting another justified stock, or global regularity; it is a family, not a single infinite cascade.

## 4. Independent exits from the proof map

1. **Record production efficiency.** With G=P_+⁴/(Z²D³), active F, and y=νD/P, ν³F=G y³(1−y). The maximum on [0,1] is 27/256 at y=3/4. It follows that on any actual first-hit record creation, ∫record G Zdt≥(256ν³/27) Δlog M, so each completed record doubling requires at least (256ν³/27)log 2 geometrical cost. This is weighted production cost, not energy debit. The energy pays only for τ, and neither the inequality nor the finite clock proves finite ∫record G Zdt.
2. **Far field + angular geometry.** At fixed physical R the FEEDBACK10 far-strain estimate closes its standalone J budget. The near contribution can instead be controlled via GEOMETRIC23's independent intense-pair direction-coherence assumption (5/6-Hölder, or its weaker advancing-record version). A radius tending to zero adds an R^-3 time requirement. This route does not estimate ℛ_* and is not cumulative proof of direction coherence.
3. **Stock response in physical time.** LAW14 gives D(t)≥S_+ exp(−Ā)−∫K_D(t,s)(N_D)_− by exact Duhamel and source-weighted Jensen, where S_+=D(t₀)+∫(N_D)_+, and Ā averages accumulated attenuation 2ν||Δω||²/D after each injection. An independent upper production bound combined with a lower surviving D before active progress suffices if ∫[P_sup−νD_low]_+dt/Z is finite. It does not permit overfilling today’s budget with dissipation after the peak; negative source, attenuation and refeeding control remain open.
4. **Phase / recharge.** The bounded phase primitive in WAVE2 can replace unweighted measures of positive variation by a signed cumulative relative D/P response. It still needs an independent bound on its weighted positive shortfall. No use of post hoc endpoint cancellation, inactive gap deletion, or automatic sign from F<0 is valid.

Conclusion: an exact new alignment-pressure absorption, a direct critical stock criterion and a genuine whole-space obstruction to two simplifications are proved. A per-full-initial-datum cumulative estimate controlling the remaining signed high-order concentration is not proved.

### Independent adverse control: positive residual also in active phase

The NEMESIS workstream supplied and symbolically checked a second periodic seed v=(sin z, cos z+sin x, cos x), curl v=v, perturbed by ε(cos y,0,sin(x+y)). Its exact torus means are P=ε²/4, D=2+5ε²/2, Z=1+3ε²/4, E=1+ε²/2. For ε=0, α=1/4 at x=0,z=π/4, so W₄>0 and the stationary Euler balance gives 3I=W₄. By continuity for small nonzero ε, I>0; D_f is finite. Scaling by amplitude b gives H>0 when b>ν(8/ε²+10), and B_align>0 for sufficiently large b since I has amplitude degree six and D_f degree five. Compactification as above yields both strict signs for smooth compact solenoidal ℝ³ initial data, and they persist for short time. This rules out a universal nonpositive ℛ_* even when H>0. It is not a counterexample to per-datum temporal cancellation.
