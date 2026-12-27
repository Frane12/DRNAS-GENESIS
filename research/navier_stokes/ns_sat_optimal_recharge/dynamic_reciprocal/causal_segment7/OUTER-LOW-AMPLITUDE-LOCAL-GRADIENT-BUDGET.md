# Outer low-amplitude localized gradient overlap: exact NS balance and threshold interfaces
26 Dec 2026. Target actual remaining full-h mixed-viscosity outer mask after adaptive radius, amplitude and relative-chord allocations. This derives the actual localized gradient dynamics, not a proof of its cumulative upper bound. Keep original one ¾D3 reserve.

## 1. Actual gradient overlap on pair mask
For outer shell K_j=χ_jρ^-3 with original selector, after matching square reallocation the actual adverse mixed correction bounded by C |d|²/w (|∇U|²+|∇V|²), w=(|U|+|V|)/2, |d|≤2w. On remaining mask w<Wcrit,j use |d|²/w≤4w, at zero both endpoints zero use original undivided source; no singular quotient at zero. Let M_j(x,y,t) be exact remaining nonnegative physical pair selector (including prior exclusions and current thresholds). Upper bound with pair weight w is symmetric under endpoint swap; if mask not symmetric, use its exact symmetrization for this paired sum (same integral), not a claim mask is unchanged. With endpoint variables x and y=x−x′,
 ∫∫ K_j M_j w (|∇u(x)|²+|∇u(x′)|²) dxdy
 =2∫ |∇u(x)|² Ω_j(x,t) dx,
 Ω_j=∫ K_j M_j w dy (with symmetrized mask).
Thus the required overlap is LOCAL |∇u|² correlated with actual partner amplitude and surviving mask, not simply global Z. No assumption that large gradients avoid low velocity or that their sign causes a brake. Uniform bound on positive overlap would suffice for this residual estimate, but exact signed physical source may cancel without that absolute bound; do not replace original objective with an asserted new lemma.
Material pair operator in endpoint x,y variables D=∂t+u(x)·∇x+d·∇y, div_y d=0. Thus D_t^x Ω_j=∫D(K_j M_j w)dy including mask derivative (weak moving boundary), K_j′ q, and actual endpoint Dw. Do not ignore derivatives of M_j if using it as a moving stock. Original source-only partition need not differentiate M_j. The following independent amplitude-sublevel energy diagnostic does not alter original mask.

## 2. Exact low-speed gradient density equation with no divide by speed
Let G=∇u, S=sym G, Ω=skew G, K=∇²p, g=∇p true pressure, e_G=|G|²/2, s=|u|². Local gradient energy is G, not vorticity squared (globally their integrals equal by div u, but local weighted identity differs). Full material gradient and speed equations give
 (D−νΔ)e_G=−G:G²−G:K−ν|∇G|²
 =−tr S³+(1/4)ωᵀSω−S:K⁰−ν|∇G|²,
 (D−νΔ)s=−2u·g−2ν|G|².
First algebra follows G:G²=tr(GᵀG²)=tr S³−tr(SΩ²), Ω²=(ωωᵀ−|ω|²I)/4. No assumed pressure sign.
Let smooth nonincreasing low-speed indicator χ(s/L(t)²) for positive finite threshold L (L may depend on actual Q,Z,A2 and hence switch; use a.e./Stieltjes derivative). Derivative
 (D−νΔ)χ = χ′[-2 u·g−2ν|G|²−2s L′/L]/L² − νχ″|∇s|²/L⁴.
Then exact joint localized gradient evolution
 (D−νΔ)(χ e_G)
 =χ[-tr S³+ωᵀSω/4−S:K⁰−ν|∇G|²]
  +e_G[(D−νΔ)χ]−2ν∇χ·∇e_G.
Upon spatial integration transport and whole Laplacian vanish on smooth decaying strip; actual χ′/χ″ level flux and signed cross gradients remain. Ifχ′≤0, the contribution −2νe_G χ′|G|²/L² is POSITIVE movement of dissipating points into the low-speed mask, not creation of kinetic energy and not extra negative D3. Low amplitude is compatible with large gradients; the pressure/deformation and level flux are the true coupled sources. For fixed χ independent of time drop only L′, not the physical moving amplitude boundary. No division by |u|, no singularity at u=0. Smooth approximations can track sharp sublevel weak derivatives; no zero-boundary claim.

## 3. Exact kinetic amplitude truncations and their complements
Radial speed r=|u|. Convex Huber Φ_L(r)=r²/2 for r≤L, Lr−L²/2 for r≥L, has ∇_uΦ=u below and L u/r above. Its gradient field matches continuously at threshold (no artificial Hess delta). True 
 d/dt ∫Φ_L +ν∫[1_{r≤L}|∇u|²+1_{r>L}L/r(|∇u|²−|∇r|²)]
 =∫p div(∇_uΦ_L)+L′∫(r−L)_+.
Pressure divergence identically zero below L by div u=0, above −L u·∇r/r². Thus low gradient exposure has exact amplitude-boundary pressure interaction, not a new unforced dissipative quantity. Multiplying by L gives target L-weighted low speed gradient, but also endpoint L∫Φ and moving L′∫Φ, and high pressure radial term −L²∫_{r>L}p u·∇r/r². Above threshold only tangential gradient dissipation, so radial pressure cannot be absorbed into it without complementary stock. Exact complement L E−∫LΦ=(L/2)∫(r−L)_+² restores that radial dissipation and returns the original weighted total; not an extra reserve.
Alternative convex cubic cap φ_L=r³/3 below L and Lr²/2−L³/6 above. Derivative r min(r,L), endpoint ≤L E. Then
 d/dt∫φ_L +ν∫[min(r,L)|∇u|²+1_{r<L}r|∇r|²]
 =−∫(min(r,L)−L)u·g + (L′/2)∫(r²−L²)_+.
Pressure is exactly ∫_{r<L} p u·∇r by global solenoidal subtraction. Young relative to its radial low-speed gradient yields a residual Cν^-1∫_{r<L}r p²≤Cν^-1 L E^.5 Z^1.5 via ||p||₂≤CE^.25 Z^.75. This is not uniformly integrable from ∫Z,a for arbitrary growing L. Normalizing φ_L/L bounds endpoint by E but then controls divided rather than actual weighted gradient. Thus no new uniform bound on actual low amplitude overlap follows from convexity alone. This is a precise obstruction to the attempted local energy closure, not a surrogate solved lemma.
At fixed bounded amplitude and fixed outer shell, the unweighted ordinary kinetic gradient clock indeed bounds the localized mixed upper cost. Actual Wcrit is not a fixed physical speed; may be large during adverse records. The remaining cross-shell amplitude/gradient correlation cannot be discarded by treating it as fixed.

## 4. Exact local counterexample context and ongoing residual
CORE periodic smooth heat shear small A and high k (bcd6d054...) gives genuine low instantaneous speed, arbitrarily high local gradients, and negative CAP product Hess on nearby outer pair phases (positive local viscous source). Yet ordinary fixed low-speed gradient cumulative finite, precisely why pointwise high gradients alone do not prove cumulative divergence. Other true finite-energy R³ local adverse patches e20f3f... not full signed global inequality. 
New actual mixed radius and outer high-speed mask, outer low relative-chord mask, and favorable cones are disjoint allocations in original full-h master. Keep single ¾D3 and actual matching original Q; do not deduct new Huber/truncated cubic dissipation as another reserve. The full remaining low-w outer overlap, actual pressure/covariance and unmatched critical production still open.
