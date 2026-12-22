# LOCAL–GLOBAL-MISMATCH28

Exact validation of the supplied global mismatch, a conditional joint budget, and a compact whole-space obstruction to instantaneous matching even when enstrophy grows. No new DNS; the arbitrary-data temporal estimate remains open.

## Global square and what it measures

Let E=||u||₂²/2, Z=||ω||₂²/2, D=||Δu||₂²=||∇ω||₂², P=∫ω·Sω, H=Z'=P−νD, F=H/Z² and dτ=Zdt. Use exactly N=−𝔓(u·∇u), with 𝔓 the Leray projection; u_t=N+νΔu. If N denotes the opposite convection convention, its sign in m must reverse. In this convention ⟨u,N⟩=0 and ⟨−Δu,N⟩=P. The second follows by differentiating Z or integrating the vortex equation. Set c=Z/E, A=−Δu−cu and m=A−N/(2ν). Since ⟨A,u⟩=0, ||A||²=D−2Z²/E, the sharp spectral variance of the global kinetic-energy measure. Thus

    S_g := ||N||²/(4ν)−ν||m||²
         = P−ν(D−2Z²/E) = E c′ = H+2ν Z²/E.

In normalized direction U=u/√(2E), ||U||₂=1 and U_t=N/√(2E)−ν(−ΔU−cU). Here c′=2⟨−ΔU−cU,U_t⟩; m/√(2E) is one half of (−ΔU−cU)−U_t/ν. This identifies the global comparison as an L² velocity direction/spectral variance identity, not a local strain-angle estimate. The mean wavenumber squared c may rise even when H≤0; it grows whenever enstrophy falls less rapidly, in relative terms, than energy. No lower bound on E near a possible endpoint was used.

Bounded upper signed prefixes of ∫S_g/Z dt imply bounded log c exactly, since (log c)'=S_g/Z. Then Z≤E₀c, hence F_+≤Cν⁻³ Z by standard Gagliardo–Nirenberg and Young. Finite clock yields ∫F_+ dτ<∞. An alternative is to bound ∫ over advancing records [S_g]_+/Z dt only: H_+/Z≤[S_g]_+/Z there and integrating d log M, M(t)=max_{s≤t}Z(s), gives bounded Z directly. These are sufficient residual criteria, not established estimates. Dropping all compensation recreates a stronger condition on ||N||²/Z.

## Joint budget without identifying the two squares

Write a=(ξ·Sξ)_+, ξ=ω/|ω| off zero, and W_j=∫|ω|²a^j. Use GEOM25 K_*=(W₃/2)^(1/3)/M^(4/3), and its exact residual ℛ_*=B_align/(3·2^(1/3) Z M^(4/3) W₃^(2/3)). UNIFIED26 derived within B_align the local negative square −6ν∫|ω|²a|ℓ|² with ℓ=∇a−ξ(ξ·∇p)/(2ν). It also includes the remaining pressure cost (3/(2ν))∫|ω|²a(ξ·∇p)², turning production, and shared curvature/differential-strain cross term. Do not equate ℓ with m or their integrals; the exact normalization loss from K_* has no sign reversal during declining Z.

The nonnegative sum K_*+√c has the correct scaling u_λ=λu(λx,λ²t): each stock scales λ. Its inequality is

    (K_*+√c)_τ + (F_+²/12)(Z/M)^(4/3)
      ≤ ℛ_* + S_g/(2Z√(EZ)).

For W₃=0 use (K_*−δ)_++√c and include 1_{K_*>δ} in both the record loss and ℛ_* alone; leave the global term on all times. Uniform upper signed prefixes of the combined RHS (independent of δ) suffice: both stocks are nonnegative, so √c and the integrated record loss are bounded, giving continuation and finite ∫F_+dτ. This inequality permits same-time and cross-phase compensation, including refeeding and inactive intervals. It does not assert an independent physical energy debit, nor does it supply the signed estimate. If taking the global pressure form, note ||u·∇u||²=||N||²+||∇p||²: writing a negative global pressure square is algebraically accompanied by the compensating positive full-convective square. It is not a second local pressure credit. ABC has N=0 but nonconstant pressure, giving exact cancellation of those two global terms.

## Compact active and inactive witnesses against direct coercive matching

The periodic seed v=(sin z,cos z+sin x,cos x) has curl v=v, −Δv=v and N=0, so c=1 and m=0. At x=0,z=π/4, a=1/4, ξ=(1/2,1/2,1/√2), ∇a=(−3√2/8,0,0), ∇p=(−√2/2,0,0), and the transverse part of ℓ has squared norm 27/128, independent of ν. Hence ℓ is nonzero on an open positive-alignment patch. This is enstrophy-inactive.

The perturbation v_ε=v+ε(cos y,0,sin(x+y)) has exactly P=ε²/4, D=2+5ε²/2, Z=1+3ε²/4, E=1+ε²/2 as torus volume means. These were checked independently by symbolic trigonometric integration. Both the periodic projected N and the non-eigen component −Δv_ε−(Z/E)v_ε are O(ε) (bounded Fourier modes; also v_ε×curl v_ε=O(ε)). A fixed patch of positive a and nonzero ξ·∇p remains by smooth dependence of the periodic pressure. Choosing amplitude b much larger than ν/ε² makes H strictly positive and the local pressure in ℓ of order b²/ν, dominating ∇a of order b.

For genuine ℝ³ initial data, use the curl of a periodic velocity vector potential times a cutoff supported in a cube of side proportionate to L, with a fixed-width shell. In its interior u=b v_ε. Shell volume is O(L²) and all relevant fixed derivative norms per unit volume are bounded. The Lamb vector representation shows ||N||₂≤C b²(εL^(3/2)+L), while ||A||₂≤C b(εL^(3/2)+L) (the c error is O(ε²+L⁻¹)). The pressure-gradient error in interior is O(b² L) in L²: write convection as −∇(χ p_per)−χ N_per plus a uniformly bounded scaled shell remainder. The periodic projected nonlinearity N_per is solenoidal and mean zero; subtract the curl of a cutoff periodic vector potential of N_per from χN_per. The difference is shell-supported with L² norm O(b²L), and the gradient projection is an L² contraction. Thus the local pressure projection cannot be erased on the O(L³) favorable patch population. Choosing L sufficiently large at each ε, b gives

    H>0,  ||m||₂² ≤ C b⁴ν⁻² ε² L³,
    ∫_(interior favorable patches) |ℓ|² ≥ c b⁴ν⁻² L³.

Here b/ν is large and L≫ε⁻²; finite cutoff contributions to H are o(b³ε²L³). Normalized weighted version with weight |ω|²a/b³ has the same lower order. For ε=0, b fixed, the local square has order L³ while global ||m||²=O(L²). Consequently no universal instantaneous relative bound of these local losses by the global mismatch holds, even restricted to H>0 for the active family. These are true smooth compact initial data, not infinitely recharging trajectories. They do not refute an estimate involving more than m, signed space-time cancellation, or constants depending on full initial data.
