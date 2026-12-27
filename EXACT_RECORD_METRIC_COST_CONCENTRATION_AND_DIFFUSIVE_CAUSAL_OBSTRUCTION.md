# Necessary recordwise material cost and why it is not yet unsustainable

Status: PROVED quantitative necessary lower costs, true growing-stretching-set lower volume, exact material diffusion history and same-system scaling. OPEN uniform cumulative non-summability for one fixed datum. No new J_E/A, no D3 allocation.

Raw U=||u||²,Z=||ω||²,A=||∇ω||², P=∫ω·Sω, Y=P−νA. Thus U'=-2νZ and Z'=2Y. Exact material metric action from earlier note is 4∫|S(X,t)|² dt integrated labels =2∫Zdt≤U0/ν. Work on smooth finite prefixes.

## Sharp elementary recordwise cost (no monotonicity)

Let C_P be any proven GN constant for |P|≤C_P Z^(3/4) A^(3/4), from Hölder ||S||₃||ω||₃² and ||S||₂=√(Z/2), ||∇S||₂=√(A/2). Optimize 2C_P Z^(3/4)A^(3/4)−2νA in A≥0. The optimizer is A=(3C_P/(4ν))⁴ Z³, and
 Z'≤C_E ν^(-3)Z³, C_E=27 C_P⁴/128.
For any two times τ<σ with Z(τ)=M, Z(σ)=2M, use signed derivatives Z'/Z²≤C_E ν^(-3)Z and Z'/Z³≤C_E ν^(-3). Intermediate dips and reactivation do not alter the endpoint calculation:
 ∫τ^σ Zdt≥ν³/(2C_E M),
 σ−τ≥3ν³/(8C_E M²).
These also hold when integrating only over positive-growth set Z'>0 on that interval, because replacing a signed derivative by its positive part increases its integral. For genuine first record hitting times intervals are disjoint. Thus material metric action per dyadic record is at least ν³/(C_E M), and total actual action controls their sum. However Σ_j 1/(2^j M0)<∞ and Σ_j 1/(2^j M0)²<∞. Even infinitely many dyadic records are not contradictory to these necessary lower bounds. No discard of negative-growth intervals is needed for the original signed lower cost.

Enstrophy stretching on each record obeys exact
 ∫τ^σ P/Z dt=(log2)/2+ν∫τ^σ A/Z dt≥(log2)/2.
For an unbounded sequence of records this weighted stretching diverges. Since |P|/Z≤||S||₂||ω||₄²/Z, finite total unweighted metric action then forces
 ∫₀^{T*} ||ω||₄⁴/Z² dt=∞
if a finite-time unbounded-enstrophy scenario exists. This is a genuine necessary concentration statement from Cauchy, not a contradiction: the latter integral is not bounded by the current energy ledger. In material labels its weight is |ω(X,t)|²/Z; those labels can change.

## Actual growing positive-stretching sector cannot have arbitrary zero volume

On Z'≥0 and A>0, νA≤P≤C_P Z^(3/4)A^(3/4), so A≤(C_P/ν)^4 Z³. Define Eulerian active set
 E(t)={ω≠0 and (ω·Sω)/|ω|² ≥νA/(2Z)}.
Outside E, even retaining negative stretching, integral contribution to P is ≤νA/2. Hence ∫_E |S||ω|²≥νA/2. Sobolev and Hölder imply
 ∫_E |S||ω|² ≤ ||S||₆||ω||₆² |E|^(1/2) ≤ C A^(3/2)|E|^(1/2).
Consequently |E|≥cν²/A≥c'ν⁶/Z³ (constants fixed by the displayed Sobolev/GN inequalities). Also |S|≥νA/(2Z) on E, so ∫_E|S|²≥cν⁴ A/Z²≥cν⁴/U0 using A U≥Z² and U≤U0. More generally, any region carrying a fixed fraction f of Z obeys |region|≥(f Z/(C_S² A))^(3/2).

These are true instantaneous lower volumes/action, not an assumed minimum scale or persistence of the same active material set. In particular their volume at large growing records may decrease like M^-3. The lower duration from records decreases like M^-2. It is not permissible to replace changing E(t) by one fixed positive-volume material parcel.

## Exact fixed-history material and diffusive compatibility

For flow X(a,t), F=∇_aX, detF=1, actual vorticity along a label obeys
 D_tω=A_mat ω+νΔω,
 F'=A_mat F,
 F(t,a)^(-1)ω(X(a,t),t)=ω0(a)+ν∫₀ᵗ F(σ,a)^(-1)Δω(X(a,σ),σ)dσ.
This is the exact variation-of-constants identity; the diffusion contribution is a signed vector, not assumed positive or negligible. On the a.e. labels where prior finite-energy metric/control yields bounded F,F^(-1) at finite T*, unbounded vorticity along that label would require nonbounded signed cumulative diffusion integral and hence infinite absolute integral. This is a causal constraint for such labels, not a uniform estimate. Existing energy bounds neither Δω along all labels nor a moving exceptional family of labels.

For a smooth moving mask φ(X(a,t),t) (e.g. active region approximation), the exact NS local enstrophy ledger is
 d/dt∫φ |ω|² dx =∫D_tφ |ω|² dx+2∫φ ω·Sω dx−2ν∫φ|∇ω|² dx+ν∫|ω|² Δφ dx.
Changing material ownership and diffusion of enstrophy across boundaries are explicit. For fixed material labels D_tφ=0 but spatial Laplacian boundary term remains. For moving active sets both terms are required. No absolute sum of boundary fluxes can be neglected, and a.e. bounded material distortion does not imply uniform bounded Eulerian vorticity. A proof of unsustainable recurrence would need a further actual pressure/stretching/diffusive compatibility estimate linking these transfers across all record scales, not a free lower bound on each label's active duration or minimum global volume.

## Shrinking parabolic scenario and actual exact scaling

An illustrative dimensional scenario, NOT an NS singular solution: length ℓ~sqrt(ν(T*−t)), velocity scale ν/ℓ, core volume ℓ³. Then concentrated U_core~ν²ℓ, Z_core~ν²/ℓ, A_core~ν²/ℓ³, strain~ν/ℓ². Time per scale ℓ²/ν, unweighted metric action per dyadic length ~νℓ. This agrees with above lower volume, duration and record cost and is summable as ℓ→0. Such an Eulerian active core cannot be the same fixed positive-volume material parcel under incompressibility; active material membership or anisotropic geometry must change. The full pressure, phase and diffusion evolution has NOT been solved for this scenario. Positive remaining energy outside the core remains possible on dimensional grounds.

Exact NS scaling supplies true regular-history contrast, not an illustrative PDE solution: for any genuine smooth compact-initial-data regular solution u and λ>0,
 u_λ(x,t)=λu(λx,λ²t), p_λ=λ²p(λx,λ²t)
at unchanged ν. Raw U_λ=λ^-1U,Z_λ=λZ,A_λ=λ³A,P_λ=λ³P at corresponding times. If that original solution has a relative growing record interval, every scaled solution has the same relative factor, while ∫2Z_λdt=λ^-1∫2Zdt. F_λ(t,a)=F(λ²t,λa), label volume scale λ^-3, distortion per corresponding particle unchanged. Thus a universal positive absolute cost per fixed relative growth that depends only on ν and not initial data/scale is impossible. Compact support here pertains to initial data, not the evolved pressure-coupled field. These are different initial fields, not one fixed fluid with infinite records. No claim that such a history is singular or that a fixed-data dependent non-summable bound is false.

## Exact remaining obstruction

The proven energy metric budget is already finite, and the strongest elementary recordwise lower bounds above are summable. To get a contradiction one must prove from full temporal NS compatibility a non-summable lower bound for disjoint actual future record costs, or a signed equivalent pressure/transport/diffusion transfer controlling the required remainder, uniformly for the same fixed datum. The mere fact that repeated concentration requires nonzero strain or changing material membership does not establish that bound. The common pressure kernel remains signed and unbounded cumulatively by the present results. GLOBAL REGULARITY — OPEN.
