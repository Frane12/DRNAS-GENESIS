# CORE-COMPOSITE-BRIDGE07 — endogenous spectral clock
13 December 2026. Exact change of variables for smooth unforced NS while E,A>0; periodic numerical research only; R³ global regularity OPEN.

## Physical normalization and exact rescaling
Use unnormalized physical R³ energy E=||u||²/2, A=||Λ^(1/2)u||²/2, Z=||Λu||²/2, B=||Λ^(3/2)u||²/2, P=<Λu,N(u)>, a=19/84, d=149/84. E'=-2νZ, A'=P-2νB. Set k=A/E, Ω=√E k^(5/2)=A^(5/2)/E². This is a characteristic clock, not a proven upper bound on renewal duration. For E0,k0>0 the substitution u(x,t)=√E0 k0^(3/2) v(k0 x,√E0 k0^(5/2)t) gives the same full incompressible NS for v with effective viscosity ν/√(E0 k0). The normalized initial energies of v equal 1 in these conventions. Fixed-energy initial spatial concentration by λ gives Ωλ=λ^(5/2)Ω. Under NS scaling Ωλ=λ²Ω. On a fixed periodic box using spatial-average norms, Ω differs from the physical-norm Ω by a constant volume factor; the same algebraic clock identities hold but one must not identify the numerical clock units with the physical R³ units.

## Evolving state, not a prescribed physical duration
Define τ(t)=∫₀ᵗ Ω(s)ds, m2=Z/(E k²), m3=B/(E k³), ε=ν/√A, χ=P/(Z√B). Nonzero state only. The spectral energy probability measure implies m2≥1 and m3≥m2² (Cauchy–Schwarz). In particular m3−m2=m2(m2−1)+(m3−m2²)≥0. Write M=log(A/A0)−19/168 log(E/E0).
Exact equations:
- d(log E)/dτ=−2ε m2.
- d(log k)/dτ=χ m2√m3−2ε(m3−m2).
- dM/dτ=χ m2√m3−ε(2m3−a m2).
- dt/dτ=1/Ω.
Also d(log A)/dτ=χ m2√m3−2εm3.
The full field equation in τ is ∂τu=(N(u)+νΔu)/Ω(u), not a reduced closure model. χ retains the sign of the nonlinear work. Sobolev bounds χ in physical R³ but the moments and the integrated clock are not uniformly controlled by that alone.

For a finite intrinsic-clock increment θ, physical duration Δt=∫ dτ/Ω. At the same θ, changing initial concentration no longer imposes an external λ^(-5/2) physical horizon. It emerges approximately if the dimensionless trajectory remains comparable. The choice of θ is a diagnostic convention, not a physical renewal threshold proved from NS. Test 0.18 and 1.0; sample clock identities, memory, energy, scale, shape moments and tail; no interval certificate. Workflow .github/workflows/core-composite-bridge07.yml commit fefde9009cb0470cee0ea56e7564e653aa250cfa.

## Caution on RAW nonnegativity
The observed RAW block D=νV+G has a nonnegative quadratic viscous term V and signed cubic deformation G. At a fixed field with G<0 and V>0, scaling amplitude b>0 gives D(bu)=b²νV+b³G, negative for b>νV/(-G). BRIDGE04/05 actual normalized reserve <1 establishes negative deformation in sampled periodic fields; e.g. BRIDGE05 double amplitude at K=4 minimum ratio 0.5030736 implies a further amplitude factor greater than 1/(1−0.5030736)≈2.012 at that snapshot reverses reserve sign in exact algebra (assuming the observed gap survives numerical error, clearly far from zero). This is an obstruction to unconditional RAW positivity, not a blowup example. A valid general estimate must retain signed negative RAW contributions or impose and prove conditional positivity. No double-counting between reserves.

## Open target
Bound ∫ [χ m2√m3−ε(2m3−a m2)]dτ from above along arbitrary smooth prefixes. Energy identity alone controls ∫εm2 dτ only via log E and does not bound the positive nonlinear contribution. Intrinsic clock reparametrization supplies an exact organizing framework, not a global regularity proof. 
