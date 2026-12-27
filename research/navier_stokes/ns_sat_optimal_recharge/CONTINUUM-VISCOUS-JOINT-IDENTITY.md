# CONTINUUM AUDIT — exact global viscous strain flux and coupled H′ reduction
24 Dec 2026. **Exact identities for smooth full-space sufficiently decaying or periodic fields, not a regularity proof.** All quantities from the same incompressible u, positive ν. Use Z=||omega||², D=ν||∇omega||², P=∫omega·S omega, H=P-D. Let A=curl omega=−Δu, G_{ij}=∂_j omega_i.

## 1. Viscous strain transport has zero full-domain integral
With div omega=div A=0 and ΔS_{ij}=sym(∂_jΔu_i),
    ν omega·ΔS omega
      = ν omega_i omega_j ∂_jΔu_i
      = −div V,    V=ν[(A·omega)omega−(|omega|²/2)A].
Proof: ω_iω_j∂_jΔu_i=−div[(A·ω)ω]+A·(ω·∇)ω; vorticity identity (ω·∇)ω=∇(r²/2)−ω×A and A·(ω×A)=0. Thus the full-domain signed integral is exactly zero. On a moving region or smooth spatial weight ζ,
    ∫ ζ ν omega·ΔS omega = ∫ ∇ζ·V.
It can have either sign and is NOT an independent reserve from the global zero. At a sharp regular boundary this is −∫_∂U V·n. Do not ignore flux. The independent native MAC endpoint gives a small nonzero discrete value, while alias-safe projected continuum Fourier fields give zero at round-off; this is a concrete spatial operator distinction.

## 2. Coupled viscosity, no separate mixed derivative bound
Define T1=∫ S:(G Gᵀ), T2=∫ S:(Gᵀ G), W=||Δomega||². Integration by parts and the preceding zero identity give
    2ν∫ Δomega·S omega = −2ν T1
because ∫∂_j omega·(∂_j S)omega = −∫omega·ΔS omega/2 =0.
From full vorticity equation and incompressible transport,
    D' = 2ν(T1−T2)−2ν² W.
In particular contraction of the symmetric GᵀG with skew velocity-gradient part vanishes. The exact combined production/dissipation derivative is
    P' = ∫|S omega|² −∫omega·Hess(p)omega −2ν T1,
    H' = ∫|S omega|² −∫omega·Hess(p)omega −4ν T1+2ν T2+2ν² W.
Proof uses the exact vorticity stretching and strain dynamics; Ωomega=0. The signed T1,T2 contractions need not be nonnegative and the last term is POSITIVE in H′ (it decreases D). It is incorrect to call all viscous pieces a negative brake or spend the same D twice. On a gated region the preceding global integrations by parts require all spatial fluxes. E and Z budgets remain unchanged. This removes derivatives of S from the whole-domain mixed viscosity accounting but does not prove a joint cumulative sign.

## 3. Exact rational matched-field verification
Run continuum-viscous-joint-certificate.js. Reconstruct the initial 12-mode rank3 coefficients, pressure solving rational Poisson, u_t and curl u_t directly, all Fourier output products without truncation. Fraction arithmetic with BigInt. The flux identity has zero nonzero Fourier polynomial coefficients. Global viscous-strain integral 0/1; weighted ζ=1+cos(x+y+z)/5 has value 14539/29175 exactly equal to signed flux. T1=412, T2=−342, W=6030 for this initial field; visc omega direct and reduced both −13802/29175. P′, D′, H′ independently from u_t agree with the reduced contraction laws exactly; all three residuals 0/1. This is a finite rational periodic initial-state certificate verifying the identities, not a proof of arbitrary continuum bound. The general identities are algebraically derived above.

## 4. Consequence for C
Insert the full signed H′ into the exact causal record kernel instead of separately bounding pressure and viscosity. Pure strain viscosity leaves the domain budget only through boundary flux if one localizes. The remaining signed H′ coupling, not that already canceled mixed term, must be controlled cumulatively. Global regularity is not established.
