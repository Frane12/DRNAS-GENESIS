# Critical raw receiver: paid extreme high tail, and joint physical viscosity alternative

28 Dec 2026. **DOKAZANO** on every smooth nonzero unforced R³ NS prefix with fixed ν>0 and fixed initial data. This removes a genuine additional receiving-frequency sector at the actual critical weight, without relying on a sign reversal. **OPEN:** the remaining middle/high receiver joint signed source. The two accountings below are alternatives, not additive. No new master J_E/A debit; ¾D₃ untouched.

Notation as in CORE_RAW_RECORD_PROJECTED_MOMENTUM_GEOMETRY_AND_LOW_RECEIVER_GATE.md: U,Z,A,B are squared L² norms of u,∇u,Lu,∇Lu; L=−Δ; N=−Π(u·∇u) includes full pressure projection. m=A/Z,b=B/A,c=Z/U,γ=c/m, j=b−2c+c²/m. Q=A/Z^(5/3), Ψ=log_+(UQ/Z₀^(1/3)), Ω={Ψ>0}, w=1/(1+Ψ), J=log(1+Ψ), λ=|k|². All budgets refer to the same actual time history. The data scale A₀>0 and Z₀>0 for nonzero finite-energy smooth data; zero solution separate.

## 1. Already available derivative clock, no future norm

The pressure-projected H² estimate A′+νB≤Cν⁻¹√Z A^(3/2), established previously, gives directly
ν∫₀ᵗ B/(A+A₀)^(3/2) dr ≤ Cν⁻¹∫₀ᵗ√Z dr + 2/(√(A(t)+A₀))−2/(√(2A₀)).
Use ∫Z≤U₀/(2ν), finite horizon T and A+A₀≥A₀. Hence this integral is finite uniformly t<T, with constants from data,ν,T only. (No lower bound U, no future A or B.) This is the existing weighted palinstrophy clock, not a second dissipation debit.

Derive the full projected nonlinear differential estimate using Π commuting with derivatives and L² contraction:
||LN||₂≤C(||u||∞ ||∇³u||₂ + ||∇u||₆ ||∇²u||₃).
Homogeneous Sobolev and interpolation (R³) give ||u||∞≤C Z^(1/4) A^(1/4), ||∇u||₆≤C√A, ||∇²u||₃≤C A^(1/4)B^(1/4). Fourier Cauchy A²≤ZB therefore yields
||LN||₂≤C Z^(1/4) A^(1/4)√B.
All donor triads and actual Leray pressure retained; no restricted donor model.

## 2. Source-only extreme tail (directly in R ledger, no viscosity spent)

The raw nonlinear source R_N=2(g−5p/3) has joint Fourier multiplier
R_N=(2/Z)∫λ(λ/m−5/3) Re(Nhat·conj uhat).
On λ>Λ≥5m/3 the absolute coefficient is bounded by 2λ²/A. For B_>Λ=∫_{λ>Λ} λ³|uhat|², Cauchy and the projected estimate prove
|R_N,>Λ| ≤ (2/A)||∇N_{>Λ}||₂√B_>Λ
≤ C Z^(1/4) A^(−3/4) √(B B_>Λ)/√Λ.
Let Λ_lo be the previously paid actual low cutoff (section 2 of CORE_RAW…). Choose
Λ_abs=max(Λ_lo,5m/3, Z^(1/2)(A+A₀)^3/[Z₀³ A^(3/2)(1+Ψ)^2]).
Then w|R_N,>Λ_abs|≤ C Z₀^(3/2) B/(A+A₀)^(3/2).
Thus the **actual extreme receiving tail** has finite absolute critical cost by the already established clock; this requires no allocation of viscosity, no J_E/A debit and no positive U floor. The cutoff can be decreased to the smallest Λ≥max(Λ_lo,5m/3) satisfying the same inequality with its true factor √(B_>Λ/B). The set is nonempty by the displayed cutoff; B_>Λ is continuous monotone in Λ for R³ L² profiles. No derivatives of cutoffs: instantaneous source ownership only. Threshold scales as λ (squared frequency) under NS scaling, with A₀,Z₀ scaling with their initial fields.

Exact remaining raw source now is
R_N, Λ_lo<λ≤Λ_abs + 2ν(5m/3−3c+c²/m).
Do not claim sign or finite critical cost for this combined middle receiver and global signed viscous normalization term. Low and extreme source components are selected disjointly.

## 3. Alternative *joint* high receiving source and actual viscous reaction (net ledger)

For the user's requested joint mechanism, use the same physical viscosity exactly once in the exact **net** equation; do NOT subtract J_E/A again. Define signed Fourier coefficient d(λ)=λ(λ/m−5/3)/Z. Then
F=R−2νj=(log UQ)'=2∫d(λ)[Re(Nhat·conj uhat)−νλ|uhat|²]dk−2νc.
This is the actual signed viscous reaction of the same receiving modes, not a model: ∫dλ|uhat|²=b−5m/3. The sign of d changes at 5m/3; lower-mode positive viscous contributions must be retained. The final −2νc is global energy normalization.

On λ>Λ≥5m/3, d≥0, exact completion of the square before taking an upper bound:
2d[Re(Nhat·conj uhat)−νλ|uhat|²]
=−2νλ d |uhat−Nhat/(2νλ)|² + d|Nhat|²/(2νλ).
This is an actual joint force/viscosity reaction, including phases and pressure. It uses precisely the high receiving share of viscosity already present in F, and does NOT add a new j or D₃ charge. Keep the negative square if needed; dropping it only gives an upper estimate here. Since d/λ≤λ/A,
F_{>Λ}≤(1/(2ν A))||∇N_{>Λ}||₂²
≤ Cν⁻¹ √Z B/(√A Λ).
Choose the smaller, scale-covariant joint cutoff
Λ_net=max(Λ_lo,5m/3, √Z(A+A₀)^(3/2)/[Z₀^(3/2)√A(1+Ψ)]).
Then w F_{>Λ_net}≤ C Z₀^(3/2)ν⁻¹ B/(A+A₀)^(3/2), uniformly finite in time. This is a genuine **combined high source + actual viscosity** upper estimate on the critical weight. It is an alternative to section 2: do not add them, and do not subtract −2νj separately once F has been used. The existing physical νB clock is an independent consequence of the actual H² identity, not a fresh master-balance expenditure.

Keep the rest explicitly:
F = R_N,≤Λ_lo + F_{Λ_lo<λ≤Λ_net} −2ν∫_{λ≤Λ_lo} λ d(λ)|uhat|² dk −2νc + F_{λ>Λ_net}.
No missing moving-cutoff derivative: no stock has been differentiated or reset. The low nonlinear term and the extreme high joint term have separately uniform critical upper bounds. The two middle/low-viscosity terms plus global −2νc stay together, with actual signs. The middle term includes all positive/negative Fourier contributions and all generating triads; viscosity below the sign change cannot simply be called negative.

Hence on Ω the exact net critical chain J(t)−J(0)=∫₀ᵗ1Ω w F dt reduces the remaining obligation to the signed primitive of
F_{Λ_lo<λ≤Λ_net} −2ν∫_{λ≤Λ_lo} λ d(λ)|uhat|²dk−2νc.
It suffices to show a uniform upper bound (or J−Φ(J)+C with any Φ→∞) of this specific original surviving combination. This reduction removes two actual frequency pieces; it does not assert the remaining bound, split positive pieces by absolute values, or replace it with a claimed proof. If working instead on the original raw-source deficit ledger, use section 2 and its surviving actual R_ν, not the net completion a second time.

The new upper cutoff uses actual A,Z,Ψ, can diverge near T*, and does not assume locality or monotonicity of frequencies. Thus the still-open sector is a genuine growing band, not finitely many fixed Fourier modes. The full fixed-datum temporal compatibility of its forcing, viscosity, pressure and reactivation remains the key obstruction. GLOBAL REGULARITY — OPEN.
