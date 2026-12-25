# Adaptive actual quintic/sextic signed turnover and curvature certificate
25 December 2026. All exact full-mode center coefficients and moment ceilings from independent CORE structural archive 707f3ee16c7b43c1c32b1dcc89a30134b522e477. No physical resets: each certificate is an independently strengthened whole-prefix enclosure of the same unique smooth periodic datum, and in each certificate every slab inherits the previous error bound exactly.

## Fourier exponential moments, adaptive radius and carry
For each finite Fourier polynomial coefficient a_j and its full projected residual r_n, let D_m=∑ |k|₁^m |a_k| with certified rational majorant; |k|₁≤R. For integer l≥1,
∑|k|₁^m |a_k|exp(σ|k|₁) ≤ ∑_{i=0}^{l−1}σ^i D_{m+i}/i! + D_{m+l}/R^l [exp(σR)−∑_{i=0}^{l−1}(σR)^i/i!].
This follows termwise by |k|₁^i≤R^(i−l)|k|₁^l for i≥l. Use all known moments, not the coarser radius times zeroth moment, and rational upper exponential with geometric tail. On each half-millisecond slab [a,b], let M,L bound analytic ℓ1 center and first derivative at σ_a and t=b (all coefficient upper terms positive). Use σ_b=σ_a−(M+1)(b−a), R_b=ceil_1e−18(exp_upper(Lh)(R_a+∫_a^b residual_upper)). Check R_b≤1 and σ_b>0. The coefficient-time integration of the actual full residual is exact rational. All derivative-norm error bounds m≤6 follow R_b (m/(2.7σ_b))^m for m≥1. No truncation of nonlinear outputs. Need no assumption of uniform contraction. Slab adaptation stops on analytic radius, not a physical event; raising order and varying radius actually changes error bound, not just cosmetic subdivisions.

Actual quintic: σ0=.4, 40 slabs to .020, H>0 through .019 and H′>0 through .014. Actual sextic: σ0=.6 reached .0265, H>0 through .025 and H′>0 through .0195. σ0=.7 reached .0285, H>0 through .026 and H′>0 through .019. By uniqueness these are the same true periodic solution, so their certified signs combine. All later intervals that straddle zero are unresolved, not preokreti. Earlier quartic comparison .006. Near .35772,.38119 events NOT certified. The proof does not cover general R³ data.

## Full exact second derivative correction (not center derivative alone)
Let A=−Δ, B(u,v)=−P(u·∇v), N=B(u,u), F=νΔu+N, f=F(u), g=DF(u)f. Then
P=⟨Au,N⟩, D=ν||Au||², H=P−D,
P′=⟨Af,N⟩+⟨Au,B(f,u)+B(u,f)⟩,
P″=⟨Ag,N⟩+2⟨Af,B(f,u)+B(u,f)⟩+⟨Au,B(g,u)+B(u,g)+2B(f,f)⟩,
D″=2ν(||Af||²+⟨Au,Ag⟩).
Center v(t) is exact finite sextic polynomial, r=v_t−F(v). Hence f−v_t=F(u)−F(v)−r and g−v_tt=DF(u)f−DF(v)v_t−r_t (since differentiating r gives v_tt−DF(v)v_t). The verifier bounds these errors using full all-mode residual r and r_t and analytic derivative orders through m6. Center derivatives v_t,v_tt use direct actual coefficient moments; m>4 is bounded by the known support times fourth moment. For bilinear B, exact majorant ∑ binom(m,l) ||a||_l||b||_{m−l+1} and difference B(a,b)−B(a0,b0)=B(a−a0,b)+B(a0,b−b0). Pressure retained via full Leray projection contraction, no dropped modes. Pairings are bounded in Fourier ℓ1, hence also L², using normalized torus convention. Exact second derivatives of center's signed P,D polynomial and rigorous correction give independent signed P″ and D″ intervals. BigInt sign tests, decimal previews do not determine sign.

**New strictly certified P″<0 and H″<0 on [0,.007], even while H′>0.** Initial first .0005 slab H″ lies approximately [−2.676785,−2.666504], P″ [−2.675246,−2.664965]. Thus P′ already weakens, not P itself falling, and net growth H′ is still positive. This is a true early curvature response of the full actual local solution, not later turnover. Isotropic/aniso/stretch/viscosity signed constituent H′ and H″ polynomials in progress separately; do not infer their individual signs from net result.

Seven and higher actual coefficient jobs pending. R_rem still open; ¾D3 undisturbed. No relation equating stability of perturbation to physical feedback assumed.
