# DRNAS GEOMETRIC-RECHARGE09

Archive-only follow-up: no new DNS, solver search, storage or fitting.

## Material geometry and pressure

Write r=|ω|, ξ=ω/r, P⊥=I−ξ⊗ξ, α=ξ·Sξ, v=P⊥Sξ.
On the open set r>0, with D_t=∂t+u·∇,

    D_t r = αr + ν(Δr−r|∇ξ|²),
    D_t ξ = v + νG_ξ,
    G_ξ=Δξ+|∇ξ|²ξ+2∇log r·∇ξ,
    D_t α = |v|²−α²−ξ·H_pξ + ν[ξ·(ΔS)ξ+2(Sξ)·G_ξ].

Here D_t S=−(S²+Ω²)−H_p+νΔS, Ωξ=0, and differentiation
of ξ contributes twice to D_t α. At zeros of ω do not extend
the quotients artificially. The vector equation and the smooth
densities e=|ω|²/2 and b=ω·Sω remain valid:

    D_t e = b + νΔe − ν|∇ω|²,
    D_t b = |Sω|²−ω·H_pω+νΔb
           −2νΣ_k (∂kω)·S(∂kω)−4νΣ_k(∂kω)·(∂kS)ω.

For a moving volume with boundary velocity w and outward normal n,
add ν∮∂n e and ∮ e(w−u)·n to the integral of the nondiffusion
sources (and analogously for b). The material volume w=u removes
the relative advection term but **not** the viscous boundary term.
No local moving-volume exchange is reconstructed from scalar
archive histories.

Let f=−tr((∇u)²), so Δp=f, on a periodic mean-zero convention or
decaying whole-space convention. Then

    Δ(D_t p)=D_t f+[Δ,u·∇]p,
    [Δ,u·∇]p=(Δu)·∇p+2Σ_k ∂k u·∂k∇p,
    D_t H_{ij}=∂ij(D_t p)−∂ij u·∇p−∂i u·∇∂j p−∂j u·∇∂i p.

Pressure is nonlocal even in a material core. Turning |v|² is
not the direction-gradient loss ν|∇ξ|². Exact rational control:
the linear solenoidal patch u=(y,0,x+y) gives ω=(1,−1,−1),
Sω=(−1,0,0), α=−1/3 and |D_tξ|²=2/9 with zero directional
diffusion. Use the actual smooth compact solenoidal whole-space
initial datum curl(−χ x×u/3) with χ=1 on the patch:
curl(x×u)=−3u there. Thus instantaneous pointwise turning need
not be accompanied by local direction-gradient loss. No claim
is made about later trajectory dissipation or about a pointwise
bound using different geometric terms.

## Exact signs in recharging jets

Recompute full untruncated rational Fourier derivatives from
the pinned STORAGE02 13-state adverse catalogue. For reversed
initial velocity all 13 have Q<0. Among them 11 have L_τ>0; all
these 11 also have B'>0 and R_τ>0 for R=B/(νM1). Since B starts
negative under reversal, this indicates an immediate trend
towards recovering signed stretching, not observed crossing
of Q through zero or a statement about later time. The whole-space
compact control and finite exact periodic jets are distinct.

## Sharp first-hit cost, with all gaps retained

Let Z=||ω||²/2, dτ=Zdt, Q=Z'/Z², L=νM1/Z²,
J+=∫Q_+²dτ and F0=(Q_++L)/2. E'=-2νZ. Start successive
blocks at first hits of 2^n Z(0), including every intermediate
inactive gap. For a completed doubling [a,b],

    ∫_(τ_a)^(τ_b) Q dτ=log 2,
    ΔE · ΔJ+ ≥ 2ν (log 2)².

Sharper: for the a.e. increasing set of the running record of
log Z (log of the previous running maximum), one has precisely
log 2=∫_record Q dτ. Denoting corresponding contributions
by J_rec and τ_rec, 2ντ_rec · J_rec≥2ν(log2)² and since full
ΔE≥2ντ_rec, also ΔE·J_rec≥2ν(log2)². Equality in the
record-restricted Cauchy step requires constant Q on that set.
No assumption of monotonicity on the full elapsed interval.

Thus any independent PDE proof that Σ_n 1/J_rec,n diverges
would rule out infinitely many consecutive completed blocks
with finite energy; a sufficient estimate is J_rec,n≤C(n+1)
with the same constant for one datum on the smooth prefix.
Finite samples or an estimate depending on the terminal
enstrophy cannot establish it. The JOINT08 rate gives the signed
identity Δ(J_++F0)=active geometric source + inactive endpoint
charges, not the desired bound by itself. Retain all gaps and
initial/terminal boundary terms when pursuing this route.

Whole-space scaling u_λ=λu(λx,λ²t): r and α scale λ², ξ
invariant, H_p scales λ⁴, b scales λ⁶, B scales λ³, B'
scales λ⁵, Z and J+ scale λ, τ and ΔE scale λ⁻¹, so record
cost inequality is dimensionally invariant.

## Archived checks and scope

Replays use matched MOMENT04 and JOINT08 for MIX48, half-step
MIX48 and MIX64, no new DNS. The record set is reconstructed
piecewise linearly, splitting zero crossings and prior record
crossings. Report separately the sampled log/clock/joint defects,
energy spent, active geometry, gap charges and ∫B/Z² vs ∫L.
These are discrete checks; not interval certification or physical
core tracking. In all three traces only one full doubling occurs:
ΔE≈3.32013, 3.32013, 3.29904 and frontier-only Cauchy floors
≈0.68201, 0.68200, 0.68274. No inference over unlimited doublings.
