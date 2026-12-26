# Addendum: adaptive fast-efficiency threshold approaching critical product balance

26 Dec 2026. **DOKAZANO** stronger conditional fast-only reduction, no general regularity claim. Addendum to c2709945a4a080cca0af58e5a212303799024776 and 003c8ffdce15017d9c77346ea0a2786de8b702d6. Full J_E/A and ¾D3 protected. Keep exact true record upcrossing parameter ℓ=L=log(M/Z₀), K=K_rec on record, η_ν>0, ε=η−η_ν>0.

The exact critical product ledger and positive product lower at every true first upcrossing yield, for every attained ℓ,
```
∫₀^ℓ [η_ν/(K ε)−1] dℓ′ +2ν∫_{off≤t(ℓ)} c ≤ C0=log(M₀U₀/B_min).
```
If initial product below B_min, prior small-product invariant regime resolves. Otherwise C0≥0 fixed. No U floor or K bound.

Let σ(ℓ)>0 bounded measurable, potentially decreasing to zero. Define actual disjoint growing-record level owners fast F={ε>η_ν/[K(1+σ(ℓ))]} and slow complement. On slow, integrand ≥σ(ℓ); fast integrand ≥−1. Since off cost nonnegative,
```
∫₀^ℓ σ(s) ds −∫_{F∩[0,ℓ]}(1+σ(s)) ds ≤ C0.
```
Let A(ℓ)=∫₀^ℓ σ(s)ds, B(ℓ)=∫_{F∩[0,ℓ]}(1+σ(s))ds, both AC nondecreasing. Exact inequality B≥A−C0 for ALL upcrossing levels follows continuity as in prior note. Take any positive nonincreasing weight w=1/ψ (locally AC or BV). Stieltjes integration by parts:
```
∫₀^ℓ w dB = w(ℓ)B(ℓ)−∫₀^ℓ B dw
         ≥ w(ℓ)(A(ℓ)−C0)−∫(A−C0)dw
          = ∫₀^ℓ w(s) σ(s) ds−C0 w(0).
```
Thus whenever ∫₀∞ σ(s)/ψ(s)ds=∞ and σ bounded, unbounded record range forces
∫_F dℓ/ψ(ℓ)=∞, since 1+σ≤1+supσ. **It suffices to cover only this adaptive fast sector with actual Osgood source gates**, and slow sector is removed relative to fast without independently paying a gradient price.

Example ψ=1+ℓ, σ=1/log(e+ℓ)>0, σ→0, ∫dℓ/[(1+ℓ)log(e+ℓ)]=∞. Its smaller fast sector approaches true critical-product-growth equality μ_M>2νc/(1+σ); the slowly shrinking margin is sufficient, no fixed efficiency away from zero. Taking σ identically zero would not imply divergent fast cost; such a limit cannot be silently assumed. This reduction retains every completed and plateau upcrossing and off-record energy term in the underlying exact ledger. It does NOT prove the adaptive fast complement already satisfies an Osgood source bound. Full actual fast remainder open; no double debit or global regularity claim.
