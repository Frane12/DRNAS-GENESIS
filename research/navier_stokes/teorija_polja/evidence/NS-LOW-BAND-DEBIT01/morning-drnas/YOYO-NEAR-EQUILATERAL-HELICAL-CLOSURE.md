# YOYO: near-equilateral helical pressure–viscosity sector (23 Dec 2026)

**Closed subfamily of the existing actual recent HH source, not a generic HH or transition proof.** Proof and independent NEMESIS audit agree. Keep the existing q=1/2 clipped B=Sω ledger: W=∫|B|³, K_B=c0 M^(-3/2) W^(1/3), C_B=c0 M^(-3/2) W^(-2/3), χ=1_{K_B>δ}, χ C_B W^(1/3)≤c0² δ^-1 M^-3. Actual source −H_p ω−2ν C, C(v,w)=Σ_j (∂_j curl v·∇)∂_j w. Use established recent solenoidal field c, high-input c_H where appropriate, with Z_c≈||∇c||₂² and d_c≈||∇²c||₂²; Z_c≤CM, ∫Z_c dt and ∫M^-2 d_c dt finite (previous energy/history and weighted derivative clocks). No use of eventual decay.

## Disjoint masks and geometry

Use k=p+q, output dyadic K≤|k|<2K (K=2^j k0), all radii max/min≤1+ε_K, ε_K=min(1/4,(k0/K)^2). Work only on complement of previously paid symmetric pressure/C masks; each pair mask invariant under p↔q and simultaneous sign reversal. Pressure and C are separate source terms, not interchangeable credits. If a previously allocated mask was expressed asymmetrically, first reconstruct its symmetrized paired decomposition, not drop one term. All input radii lie in a fixed enlargement of the output dyadic shell. For fixed k, both input radii have width O(ε_K K). Relative to k, |q|²=|k|²+|p|²−2|p||k|cosθ, so admissible cosθ has width O(ε_K). Volume of admissible p ≤C ε_K² K³. For bilinear mask amplitude bounded by A times |a(p)||b(q)|, Cauchy in p then Fubini in k gives Fourier L² bound ≤C A ε_K K^(3/2)||a_K||₂||b_K||₂ (q=k−p). Bernstein to L³ adds K^1/2, L∞ adds K^3/2. Expanded input bands have fixed finite overlap. These bounds survive further measurable symmetric restrictions and do not require bounded Lp operators on arbitrarily shaped masks.

## Same helicity: exact transverse derivative cancellation

Use Fourier eigenprojectors of curl, i p×a=λ_p a, λ_p=s|p|, s=±1. Both input helicities same sign, so |λ_p−λ_q|≤C ε_K K. Pair C symbol, up to −p·q and common Fourier normalization, contains
λ_p (a·∇)b + λ_q (b·∇)a.
Writing λ_avg=(λ_p+λ_q)/2, exact vector identity gives
λ_avg ∇(a·b) − λ_avg (λ_q−λ_p) a×b + (λ_p−λ_q)[(a·∇)b−(b·∇)a]/2.
Output Leray projection eliminates only the exact k-gradient. Remaining transverse symbol ≤C ε_K K⁴|a||b|. With fixed-output intersection and Bernstein:
||P_Leray C_near,K^{s,s}||₃≤C ε_K² K⁶ ||c_{K,s}||₂² ≤C k0⁴ K²||c_{K,s}||₂².
Summing signs and dyadic shells gives ≤C k0⁴ Z_c. Hölder against |B|B in L^(3/2) cancels W^(2/3) in C_B precisely; normalized absolute debit ≤C ν M^-3/2 Z_c, integrable. No new heat spent. The longitudinal gradient must not be discarded because |B|B is not divergence free.

## Same radial mask: pressure for all helicities and longitudinal C for all helicities

On this mask the pressure-gradient multiplier from q_cc=tr(∇c ∇c), ∇(-Δ)^-1 q_cc has raw amplitude O(K)|a||b| (two input derivatives and inverse output radius). By intersection and Bernstein,
||∇p_near,K||∞≤C ε_K K⁴||c_K||₂²≤C k0² K²||c_K||₂²,
so ||∇p_near||∞≤C k0² Z_c. As in the previous pressure wedge transfer, integrate pressure Hessian by parts using div ω=0. In the single prior pressure Young bundle, the new post-Young rate is at most C M^-3 Z^(1/2) d^(1/2) Z_c² ≤ C M^-1 Z^(1/2)d^(1/2) ≤ C (M^-2 d)^(1/2) Z^(1/2). Integrated by the two existing clocks.

For longitudinal C, put (I−P_Leray)C_near=∇φ_near. Raw scalar potential symbol O(K³)|a||b|, since |k|≈K and C has four derivatives. Volume gain and Bernstein give
||φ_near,K||₃≤C ε_K K⁵||c_K||₂²≤C k0² K³||c_K||₂²,
so ||φ_near||₃≤C k0² (Z_c d_c)^(1/2) by dyadic Cauchy.
Exactly −2ν χ C_B∫|B|B·∇φ = 2ν χ C_B∫ div(|B|B) φ. Combine this with the entire already-paid pressure source BEFORE its single Young step: by |∇(|B|B)|≤2|B||∇B|, the combined integrand is bounded by C χ C_B |B||∇B| (|ω||∇p_paid+∇p_near| + ν|φ|). Reapply the same one-quarter vector-heat allocation νχ C_B∫|B||∇B|²/4, with larger numerical constants in the squared remainder. The additional longitudinal debit ≤Cν χ C_B∫|B|φ² ≤Cν M^-3||φ||₃²≤Cν M^-2 d_c, integrable. Do NOT charge pressure heat a second time; replace the earlier bundle by this enlarged one. Historical viscosity, record normalizer, longitudinal B heat and remaining vector heat untouched.

## Opposite-helicity transverse: exact negative control and narrower sector

p=(1,0,0), q=(-1/2,√3/2,0), k=(1/2,√3/2,0), unit radii. a=(0,1,i), b=(-√3/2,-1/2,-i). Then i p×a=a, i q×b=−b, and sym pair λ_p i(a·q)b+λ_q i(b·p)a=i√3(a+b)/2, where a+b=(-√3/2,1/2,0) ⟂ k. Factor −p·q=1/2, leaving nonzero transverse i√3(a+b)/4. No automatic radial-gap factor for opposite helicity. Conjugate modes give real fields. This is a symbol obstruction, not a singularity or a dynamic cumulative counterexample.

For an additional strictly narrower opposite-helicity transverse submask ε̃_K=min(ε_K,(k0/K)^4), even without symbol cancellation, volume bound gives ||P_Leray C_K||₃≤C ε̃_K K⁶||c_K||₂²≤C k0⁴ K²||c_K||₂², and same finite absolute debit. This submask is disjoint from the same-helicity transverse one. Keep opposite-helicity transverse outside narrower mask and all other uncompensated comparable HH interactions as original open source.

The new closure controls real PDE source slices through arbitrarily many dyadic shells/times, on the original smooth branch. It does not show general compensation, monotone decay or global regularity. Near-equilateral sector is narrow and shrinks physically with frequency; no assumption that all energy resides there.
