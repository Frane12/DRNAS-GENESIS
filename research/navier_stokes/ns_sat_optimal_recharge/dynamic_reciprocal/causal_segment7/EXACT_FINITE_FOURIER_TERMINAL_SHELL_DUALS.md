# GENESIS — exact finite-frequency terminal Duhamel and shell duals

27 Dec 2026. **DOKAZANO**: necessary terminal finite-frequency compatibility under hypothetical finite-time vanishing of energy, pointwise cap with factor 1/2, adaptive ball and shell bounds. **OTVORENO**: arbitrary-data nonextinction, all product-record/Osgood and higher HHHH complements. No new J_E/A debit, ¾D3 unchanged.

Use real divergence-free unforced classical NS on R³, ν>0, smooth finite-energy prefixes on [0,T*), T* finite. Let U=||u||₂², Z=||∇u||₂², A=||−Δu||₂² when finite; U'=-2νZ. Assume for this necessary-condition argument U(t)→0 as t↑T*. The zero-energy solution is separate. All ratios below use an earlier nonzero real state τ<T*. The unitary Fourier convention is c0=(2π)^(-3/2), n=k/|k|, ρ=|k|, Π_n=I−nnᵀ. Pressure is contained exactly in Π_n.

## 1. Terminal mode compatibility and factor 1/2

Duhamel, with N=−P div(u⊗u):

    û(k,t)=e^(−νρ²(t−τ)) û(k,τ)
       −iρ∫_τ^t e^(−νρ²(t−s))Π_n widehat(u⊗u)(k,s)n ds.

Stress u⊗u is L¹_x with Frobenius norm integrable equal to U(s)≤U(τ). Its Fourier transform is continuous. For each fixed k≠0 the RHS has a limit as t→T*, dominated by U(τ) over this finite time interval. L² convergence û(t)→0 from U(t)→0 implies the terminal representative vanishes a.e. (Fatou or subsequence). If the initial datum at τ is not known to have continuous Fourier representative, equality holds a.e.; if original u0 has continuous Fourier transform, the Duhamel representative from t=0 is continuous away from 0, and equality holds at every k≠0 there. No terminal smoothness is used. On multiplying by e^(νρ²(T*−τ)):

    û(k,τ)=iρ∫_τ^T* e^(νρ²(s−τ)) Π_n widehat(u⊗u)(k,s)n ds.   (1)

For each real velocity u(x,s), decompose u=a n+b, a=n·u, b=Π_nu. Orthogonality gives |a b|≤(a²+|b|²)/2=|u|²/2. Projection therefore gives exactly

    |Π_n widehat(u⊗u)(ρn,s)n|
       ≤ c0∫ |(n·u)Π_nu| ≤ (c0/2)U(s).

Consequently all earlier states must simultaneously satisfy

    |û(k,τ)|≤(c0 ρ/2)∫_τ^T* e^(νρ²(s−τ)) U(s) ds.             (2)

The factor 1/2 is pointwise sharp for equal longitudinal/transverse speed; this does not assert attainability of the entire Fourier bound by one physical field. No independent selection of stress at each k is allowed by (1).

Define Δ=T*−τ, F=∫_τ^T* U(s)ds, a=F/(ΔU(τ))∈[0,1], and c=Z/U, B_c=UZ, θ=νΔc. For nonzero U, Z>0 on R³. Bound (2) implies both

    |û(k,τ)|≤(c0 ρ/2) F exp(νρ²Δ),
    |û(k,τ)|≤(c0 ρ/2) ΔU f(νρ²Δ),
    f(x)=(e^x−1)/x, f(0)=1.

Use minimum of these envelopes or the actual signed time integral in (1). The latter is not replaced by a freely chosen modal stress. All Fourier moment estimates below are necessary only.

## 2. Adaptive ball inequality, optimized dual

For each R>0,
    ∫_(ρ≤R)|û|² ≥ U−Z/R².
Better, w_R=(1−ρ²/R²)_+ yields
    ∫w_R|û|² ≥ U−Z/R²,
because w_R≥1−ρ²/R² pointwise. With (2), polar integration and 4π c0²/4=1/(8π²),

    U−Z/R² ≤ F²/(8π²) ∫₀^R ρ⁴(1−ρ²/R²)e^(2νΔρ²)dρ
             ≤ F² R⁵ e^(2νΔR²)/(140π²).

The exact radial coefficient uses ∫₀¹r⁴(1−r²)dr=2/35. The unweighted ball coefficient would be 1/(40π²), hence dual weighting is a genuine improvement. Taking R²=λ c, λ>1, obtains sharp-in-its-steps elementary necessary inequality

    1−1/λ ≤ √B_c θ² a² λ^(5/2) exp(2λθ)/(140π²ν²).          (3)

Here F² c^(5/2)/U=a² Δ² U c^(5/2)=a² θ² √B_c/ν². All dimensions agree. Optimize the lower bound on RHS coefficient by maximizing
    (λ−1) λ^(−7/2) exp(−2λθ), λ>1.
The logarithmic derivative is 1/(λ−1)−7/(2λ)−2θ, vanishes at unique positive root >1 of
    4θλ²+(5−4θ)λ−7=0.
For θ=0 the maximizing λ=7/5 (by continuous limit). Thus any violation of (3) at any earlier actual state, for a proposed terminal horizon, excludes extinction at that horizon. If a and θ unavailable use a≤1 and Δ≤a specified finite upper time distance. With fixed U,Z the original cap increases in Δ, making violation for the upper horizon sufficient to exclude all shorter horizons. The exact radial envelope f or the actual F can refine (3); retain them as estimates, not assumed laws.

Example: if θ stays bounded and U=o(√Δ), then (3) is impossible. Indeed √B_c θ²= U√c θ²= U θ^(5/2)/√(νΔ)→0. For a hypothetical power-law extinction U(t)∼C Δ^p AND c(t)∼p/(2νΔ) (derivative asymptotics not implied by mere equivalence!), p>1/2 is excluded. p≤1/2 not excluded by this inequality alone. In particular no argument bounds θ on general NS trajectories.

## 3. Thin-shell dual using actual fourth moment

At a smooth state let μ(dk)=|û(k,τ)|² dk/U be probability, y=ρ²/c. Then E_μ y=1, E_μ(y−1)² = K_inst−1 with K_inst=UA/Z²≥1. For 0<h≤1 use the truncated quadratic
    w_h=(1−(y−1)²/h²)_+.
It is supported in √((1−h)c)≤ρ≤√((1+h)c). Its mean is ≥1−(K_inst−1)/h². Bound (2) and substitute y=ρ²/c, ρ⁴dρ=(c^(5/2)/2)y^(3/2)dy:

    1−(K_inst−1)/h²
      ≤ √B_c θ² a²/(16π²ν²)
         ∫_(1−h)^(1+h) (1−(y−1)²/h²)y^(3/2) e^(2θy) dy
      ≤ √B_c θ² a² h(1+h)^(3/2)e^(2θ(1+h))/(12π²ν²).       (4)

The last step uses ∫_(1−h)^(1+h) (1−(y−1)²/h²)dy=4h/3. If 0<K_inst−1≤1/2, h=√(2(K_inst−1)) gives 1/2 on LHS and a necessary positive lower bound on the width h via RHS monotone in h. K_inst=1 impossible for nonzero L² field on R³ (support on a sphere of Lebesgue measure zero); no division by a vanishing variance in the original inequality. On true growing Z records M=Z, K_inst=K_rec, so these conditions apply directly to those actual states. Off-record K_rec must NOT replace K_inst. No lower bound on U or upper bound on K_rec is assumed.

More generally any real radial weight w majorizing a polynomial in ρ² on the full half-line, with nonnegative w and compact support, may be integrated against the common cap (2), using only moments finite at the actual earlier state. For instance shell estimates derived by w_h and ball dual are statements about the **same** û(k,τ) and the one common future U; their costs are not summed as independent energy expenditure. Actual terminal compatibility (1) is stronger than all separate cap inequalities; neither (3) nor (4) constructs a dynamically realizable singular/extinguishing history.

## 4. Scaling and logical scope

For fixed ν NS scaling u_λ(x,t)=λ u(λx,λ²t), U scales λ⁻¹, Z scales λ, A scales λ³, B_c=UZ and K_inst invariant, Δ scales λ⁻², θ invariant, a invariant, R scales λ. Hence (3)–(4) are invariant under true solution scaling. Frequency directions and pressure projection retained in (1); radial averaging is merely a necessary diagnostic. A field satisfying these scalar inequalities need not satisfy the joint modewise return constraint in (1).

DOKAZANO: real 3D terminal factor 1/2, arbitrary finite shell constraints and optimization, sufficient exclusion of extinction on actual paths violating these constraints, including bounded θ with faster-than-square-root terminal energy decay. These also hold for cubic symmetry, with no angular-impulse requirement. OTVORENO: whether full dynamic compatibility forces such a violation for every zero-energy candidate. An arbitrary U→0 alternative may have growing θ and B_c, so no universal control follows. Even universal nonextinction would leave the independent alternative U>0, Z unbounded. Neither the higher HHHH regeneration complement nor the product-record/Osgood bound has been closed by this work.

**GLOBAL REGULARITY — OPEN.**