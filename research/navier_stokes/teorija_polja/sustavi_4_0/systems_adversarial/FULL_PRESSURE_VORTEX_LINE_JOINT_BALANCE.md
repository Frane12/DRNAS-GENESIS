# Full pressure on vortex lines: a signed common spatial-temporal balance

2027-01-01. Exact continuum identities on R³, unforced incompressible NS with ν>0. All three directions, full Poisson pressure (including trace), actual material deformation, no extra dissipation. Numerical diagnostics are finite periodic Galerkin replays, not a continuum certificate.

**GLOBAL REGULARITY — OPEN; ¾D₃ untouched.**

## 1. Exact geometry of the full pressure

Use the fixed-p notation in FIXED_P_CRITICAL_CLOCK_AND_JOINT_TRACE_THRESHOLD.md (p even ≥4), write pressure as π to distinguish it from p, ρ=|ω|, h=logρ, ξ=ω/ρ, γ=ρ^p/I_p, I_p=∫ρ^p, and ⟨·⟩=∫γ·. On ρ>0 let
```
l = ξ·∇h,        k = (ξ·∇)ξ,
b = ξ·∇π,        c = (I−ξ⊗ξ)∇π.
```
Since div(ρξ)=0, div ξ=−l, and k is perpendicular to ξ. For U=γ ξ⊗ξ the row divergence is
```
div U = γ[(p−1)l ξ + k].
P := −∫ H_π:U = (p−1)⟨b l⟩ + ⟨c·k⟩ = P_long + P_bend.   (1)
```
Here no Hessian eigenvalue gaps and no local pressure approximation occur: the same pressure is obtained from the full −Δπ=∂i∂j(u_i u_j). The pressure work on the log-norm acceleration consists of a signed longitudinal magnitude/convergence channel and a signed bending channel of the actual vortex lines. Neither is assumed to have a fixed sign. It is not kinetic energy production. At zeros the weighted identities are extended by continuity or ν-approximation; for p=4 the pressure current is polynomial in ω and its derivatives.

The existing first log-norm balance Y'_p=⟨α⟩−D, α=ξ·Sξ, has
```
D = ν[(p−1)⟨|∇h|²⟩+⟨|∇ξ|²⟩],
D_parallel = ν[(p−1)⟨l²⟩+⟨|k|²⟩],
D_perp = D−D_parallel ≥0,
Γ = (p−1)⟨b²⟩+⟨|c|²⟩.
|P|² ≤ Γ D_parallel/ν.                                    (2)
```
The transverse decomposition is pointwise orthogonal in the derivative-direction index. D_parallel is already part of D, not a new brake/reserve.

## 2. One signed time balance, exactly once

On any smooth finite prefix [0,t], let a(r)=t−r, λ∈(0,1). Write Y''_p=A_p+V_p=P+R (R retains every other signed material and selection term, including all viscosity and shared curvature cancellation from the previous derivation). Take a convex combination of the two exact representations of Y_p(t)−Y_p(0):
```
Y_p(t)−Y_p(0) = (1−λ)∫₀ᵗ(⟨α⟩−D)dr
                    + λ[t μ_p(0)+∫₀ᵗ a(P+R)dr].
```
The integrated pressure and **already present** longitudinal viscous loss now give the pointwise identity
```
λ a P − (1−λ)D_parallel
 = λ² a² Γ/[4(1−λ)ν] − E_λ,
E_λ = (1−λ)ν ⟨(p−1)(l−d b)² + |k−d c|²⟩,
d = λ a/[2(1−λ)ν].                                       (3)
```
Consequently the complete time identity is
```
Y_p(t)−Y_p(0) =
 λ t μ_p(0) + ∫₀ᵗ [(1−λ)⟨α⟩−(1−λ)D_perp
                       +λ a R + λ² a²Γ/(4(1−λ)ν)−E_λ] dr.   (4)
```
All terms refer to the same trajectory, no new energy or freedom. The positive capacity is not the work; the actual signed residual must be retained. Dropping E_λ is an ordinary (potentially very loose) upper. This identity does not require the unknown singular endpoint: t is any finite evaluation time. It does not in itself bound Γ or R.

## 3. Fixed p=4: critical geometric necessity on causal time

Let W=||ω||₄, B=ν^{-3/5}W^{8/5}, d=D/B, d_parallel=D_parallel/B, σ=∫ B dt. The entire pressure gradient is bounded on R³ using the Poisson source and HLS/Sobolev:
```
||∇π||₆ ≤ C||tr(∇u²)||₂ ≤ C||∇u||₄² ≤ C W²,
Γ ≤ 3 ||ω||₆⁴ ||∇π||₆² / W⁴ ≤ C ||ω||₆⁴.
||ω||₆⁴ ≤ W² ||ω||₁₂² ≤ C W² ||∇ρ²||₂
          ≤ C W⁴ (D/ν)^{1/2}.
Γ ≤ C ν B^{5/2} D^{1/2}.
|P|/B² ≤ C d^{1/4} d_parallel^{1/2}.                    (5)
```
The last equality of scales uses W⁴=ν^{3/2}B^{5/2}; the gradient of ρ² is already controlled since D ≥ (3ν/4) ||∇ρ²||₂²/W⁴. The signs in (1) are not relaxed in the exact identity; (5) is explicitly an absolute estimate.

Moreover ⟨α⟩ ≤ C W ||ω||_{16/3}⁴/W⁴ ≤ C W (D/ν)^{3/8}. This follows by Hölder, CZ, interpolation between L⁴ and L¹² with interpolation weight 3/8, and the same Sobolev estimate for ρ². Thus ᾱ/B ≤ C d^{3/8} ≤ C₀+d/2. With g=μ/B, the exact causal balance gives g ≤ C₀−d/2 and
```
∫₀^S d dσ ≤ 2C₀ S − 2(Y_p(t(S))−Y_p(0)).
```
On a hypothetical genuine singular path, B(t)→∞ and S→∞ (previous theorem), so Y_p(t(S))≥Y_p(0) for all sufficiently late S. The mean d is bounded. Hölder, with exponents 4,2,4, yields
```
∫₀^S |P|/B² dσ
 ≤ C S^{1/4}(∫₀^S d dσ)^{1/4}(∫₀^S d_parallel dσ)^{1/2}
 ≤ C' sqrt(S ∫₀^S d_parallel dσ).                       (6)
```
**Proved necessary implication:** if a sequence of late causal prefixes exhibits at least δS absolute cumulative normalized pressure (or at least that much in a signed channel of the *total* pressure), then ∫ d_parallel dσ≥c δ² S along those prefixes. Separately the two components of (1) obey the same type of estimate individually, using their respective existing losses. Conversely, sublinear ∫ d_parallel dσ would make both normalized pressure channels sublinear. No theorem here forces that premise, or that a singular path must have linear pressure activity: the remaining signed R includes temporal selection and can compensate. The estimate uses D twice as *information*, never subtracts the same D twice. Critical scaling leaves the desired cumulative bound genuinely open.

## 4. Exact legal sign adversary

The full pressure term is not universally nonpositive even at fixed p=4. `fixed_p_cumulative/line_sign_exact.py` has seven nonzero Fourier pairs, integer real/imaginary coefficients orthogonal to each frequency. Exact Gaussian-integer convolution with rational Poisson multipliers gives
```
normalized torus I₄ = 314068,
−mean(m ω_i ω_j H_ij) = 45623584/45 > 0,
P = 11405896/3533265 ≈ 3.2281462047143363 > 0.
```
This is an actual admissible smooth initial field; pressure is determined from that field, not chosen separately. Local NS existence supplies a time evolution for any ν>0, with positive pressure for a short time by continuity.

R³ version: choose its periodic zero-mean vector potential A, smooth nonzero compactly supported nonnegative χ, set u_L=curl(χ(x/L) A(x)). Then u_L is smooth compactly supported, solenoidal and finite-energy. ω_L=χ_Lω_per+O(L⁻¹) on its support (uniform derivative estimates). H_π is an order-two Fourier multiplier of u⊗u with symbol continuous at the origin and smooth away from it. For each of the finitely many stress frequencies k, by modulation and dominated convergence of the rescaled Fourier integral, H(χ_L² a_k e^{ikx}) differs from χ_L² H_k e^{ikx} by o(L^{3/2}) in L², including k=0 where the symbol tends to zero. The cutoff-curl correction contributes O(L^{1/2}) in H² stress norm, hence o(L^{3/2}) in H_π norm. Paired with the current mω⊗ω, which has L² norm O(L^{3/2}), the normalized numerator/L³ tends to (∫χ⁶) times the strictly positive torus numerator; denominator/L³ tends to (∫χ⁴)314068 by oscillatory averaging. Thus P>0 for sufficiently large L. This defeats any proposed universal pointwise sign barrier, *not* a cumulative same-path barrier, and is not a singularity.

## 5. NEMESIS: actual archive replay, no prescribed signs

`fixed_p_cumulative/p4_line.py` independently evolves the full dealiased complex Fourier velocity with SSPRK3 over the user-provided native time grid, from the original coefficients. Original archive SHA256 9c35aae561a18d8cb29ee9f233d86b5bc0feae61da935dc8cc206d0361f257bb. Data: N48 every 6 steps + final; N80 every 12 steps + first Z doubling. Full Poisson stress and pressure gradient, vorticity gradients in three directions, no frozen donors. 121³/210³ pads exceed 8K for polynomial pressure Γ. The D_parallel split contains a rational radial direction term: finite quadrature, not certified continuum convergence. N80 endpoint spatial diagnostic control at pad160 versus 210: D_parallel relative differences 1.15e−9 initially and 2.43e−7 at first doubling (largest component 5.20e−7); total pressure and Γ agree within 8e−16 relative. This checks quadrature of the same Galerkin fields, not spatial solution convergence.

For p=4, define m=|ω|², G=(ω·∇)ω, L=ω·G, z=∇π. Polynomial numerators for pressure:
```
P_long I₄ = 3∫L(ω·z),
P_bend I₄ = ∫[m G·z−L(ω·z)].
D_parallel I₄/ν = ∫[|G|²+2L²/m],
Γ I₄ = ∫[m²|z|²+2m(ω·z)²].
```
Use zero extensions at m=0. Independent Hessian contraction agrees with gradient form to 2.19e−11 across all 28 diagnostics. Direct pointwise spatial square evaluation integrated at each node gives error ≤1.75e−10 in (3) with λ=1/2 (numerical cancellation at the large scale). N80 Z 1000 → 2001.923641586, N48 only 1720.123584: N48 not a complete record.

| N80 quantity | initial | first doubling endpoint |
|---|---:|---:|
| Longitudinal pressure | −13293.798438 | −7552.518020 |
| Bending pressure | +4308.559772 | −8025.880581 |
| Total pressure | −8985.238666 | −15578.398602 |
| Existing D_parallel / D | 16.6180% | 5.25655% |
| P / sqrt(Γ D_parallel/ν) | −.288823 | −.496456 |

Both N48 and N80 exhibit negative longitudinal pressure at every sampled node, but the bending term changes sign. In N80 the early bending contribution partially offsets the longitudinal brake, and later it reinforces it. The transverse share of the existing viscous loss increases, while the total D increases from .178728 to .372983. The pressure is not an independent external brake or source; these are actual correlations between the pressure gradient and geometry of the vorticity field.

N80 trapezoid ∫P_long/B dt=−.0027450251, ∫P_bend/B dt=−.0000909859, joint ∫P/B dt=−.0028360110. This stride differs from the previous finer diagnostic and gives comparable full pressure −.00283760. N48 values −.0023723770,+.0002307528, total −.0021416242. The incomplete N48 and complete N80 intervals are not matched endpoints. No universal trend asserted.

Conventional finite-endpoint (3) gives huge unsigned pressure capacity on N80 (integral 3903.0743) versus actual signed pressure+existing loss integral −.394292. Direct residual squares subtract 3903.4686. This is a strong warning against using the pressure capacity alone, rather than a new bound. The measured critical clock σ≈595.472, ∫D_parallel dt=.000248044; the critical rate B is far larger than measured growth here. These are finite temporal quadratures, not a demonstrated asymptotic threshold or no-blowup result.

## 6. Next bridge

Use a **joint cumulative signed bound**, not an imposed pressure sign or pressure-gradient magnitude alone. If the eventual pressure activity is extensive in causal clock, (6) requires extensive real line-convergence/bending loss; examine whether the full non-pressure response R and the spatially distributed selection can indefinitely replace it on the very same intervals. If it is subextensive, the non-pressure channel alone must meet the previous fixed-p threshold. Both cases are still OPEN, including unbounded critical-energy branch B. No double-counting of the directional loss or the ¾D₃ reserve.