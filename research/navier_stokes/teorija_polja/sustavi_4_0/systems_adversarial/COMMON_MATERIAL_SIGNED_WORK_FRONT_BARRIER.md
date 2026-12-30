# DRNAS — jedinstveni potpisani materijalni rad za svih 60 preostalih obrazaca
30.12.2026. **GLOBAL REGULARITY — OPEN.** Exact same-field grouping of pressure, material rotation, viscous response and spatial commutator; a single signed barrier on the first-passage front. Follows [FRONT-v1](COMMON_RECORD_FRONT_HARMONIC_ENERGY_LEDGER.md). No new reserve, no double accounting, 3/4 D3 untouched. We derive a common necessary lower obligation and an equivalent sufficient (unproved) upper barrier.

## 1. Full material field before any scalar estimate
Work on a smooth nonzero unforced incompressible R³ NS prefix, ν>0, with suitable spatial integrability. Positive starting time t=a0 ensures all derivatives used. Set
    D_t=∂t+u·∇, ω=curl u, S=sym∇u, Ω=skew∇u,
    E=||u||²/2, Z=||ω||²/2, Y=Z', P=∫ωᵀSω, A_v=||∇ω||²,
    Y=P−ν A_v, H=Y/(2Z²), α=Y/(2Z), H=α/Z.
Full equations:
    D_tω=R=Sω+νΔω,
    D_tS=−S²−Ω²−∇²p+νΔS,
    −Δp=tr((∇u)²).
Pressure is determined by the SAME u with the R³ pressure convention, not a free quantity. Normalize the material field n=ω/√(2Z), ||n||₂=1 (global L² normalization, not pointwise vortex unit direction). Then
    D_t n=R/√(2Z)−α n,   〈n,D_t n〉=0.
Material derivative commutes with the spatial integral on these full fields because div u=0. Hence
    Y=〈ω,R〉,
    Y'=||R||²+〈ω,D_t R〉,
    ||R||²/(2Z)=||D_t n||²+α².
The full curvature signal F₂=ZY'−2Y² obeys
    F₂/(2Z²)=||D_t n||²+〈ω,D_t R〉/(2Z)−3α².        (1)
The radial coefficient −3α² is exact: Y²/Z²=4α², while ||R||²/(2Z) contains +α². This is the normalization contribution, NOT an additional physical dissipation budget.

## 2. Derive and group the actual material reactions
Differentiation of R yields
    D_tR=(D_tS)ω+S R+νΔR+ν[D_t,Δ]ω
         =−(∇²p)ω+ν(ΔS)ω+ν SΔω+νΔR+ν[D_t,Δ]ω.
Here S² cancels exactly, Ωω=0 (antisymmetric velocity gradient annihilates its vorticity), and the pressure Hessian remains. The material/Laplacian commutator is exact:
    [D_t,Δ]ω=−(Δu·∇)ω−2Σ_k(∂_k u·∇)∂_kω.
Its contraction against ω is 2Σ_k〈∂_kω,(∂_k u·∇)ω〉 because div Δu=div ∂_k u=0. Integration by parts gives
    〈ω,D_tR〉=−〈ω,(∇²p)ω〉+ν〈ω,(ΔS)ω〉
                +2ν〈Sω,Δω〉+ν²||Δω||²
                +2νΣ_k〈∂_kω,(∂_k u·∇)ω〉.

Define four normalized contributions and their ONE signed sum:
    T=||D_t n||²,
    Q_p=−〈n,(∇²p)n〉,
    V=ν〈n,(ΔS)n〉+2ν〈Sn,Δn〉+ν²||Δn||²,
    C=2νΣ_k〈∂_k n,(∂_k u·∇)n〉,
    G=T+Q_p+V+C.
All four are computed on the same u. In particular V is not automatically negative (note +ν²||Δn||²), Q_p has no imposed sign, C cannot disappear by replacing material differentiation with ∂t. T is global L² orientation variation; it is not simply a local vortex-axis angle. Combining (1),
    F₂/(2Z²)=G−3α²,     H'=(G−3α²)/Z.                (2)
This is a full material identity, not a model. Alternative check: directly differentiate P and A_v:
    P'=||Sω||²−〈ω,(∇²p)ω〉−2νΣ〈∂ω,S∂ω〉−4νΣ〈∂ω,(∂S)ω〉;
    A_v'=2〈−Δω,Sω−u·∇ω+νΔω〉.
Expanding Y'=P'−ν A_v' reproduces (2). V may equivalently be written −2νΣ〈∂n,S∂n〉−4νΣ〈∂n,(∂S)n〉+ν²||Δn||². This independent algebraic route also checks the commutator sign and coefficients.

## 3. One cumulative signed work, including all returning growth
Choose a fixed h0>0 (units of H), with h0≥H(a0)_+. Define L(t)=log(max(h0,H(t))/h0), so L(a0)=0. On {H>h0}, α>0, and the chain rule gives
    L'=1_{H>h0}(G/α−3α).
No derivative or quotient at H=0. On H=h0 use the ordinary absolutely continuous chain rule, with derivative zero a.e. on the level set.
Use the GLOBAL front from a0:
    x=log(Z/Z(a0)), ρ(t)=max_{a0≤s≤t}x(s), F={x=ρ, x'>0}, ρ'=1_F 2α.
If the solution reaches u=0, it has a regular continuation; restrict analysis to nonzero actual prefixes. Let
    ℓ(t)=∫_(F∩{H≤h0}) dρ,
    W(t)=∫_(a0)^t 1_{H>h0} G/α ds,
    W_net(t)=W(t)−3∫_([a0,t]\F ∩ {H>h0}) α ds.
W is signed with all four physical channels summed BEFORE any upper estimate, all times on H>h0 included. The second term in W_net is exactly the radial cost of ascending below the frontier; no repeated climbs shift the net budget for new levels. In these integrals the complement intersect active set is intended. All drops, lower-H periods and stationary intervals continue to cost energy in the full FRONT-v1 ledger; they are not added as artificial negative action where the capped L derivative is zero.

Since 3∫_(F∩{H>h0}) αdt=(3/2)(ρ−ℓ), the exact unified balance is
    L(t)= W_net(t) − (3/2)ρ(t) + (3/2)ℓ(t).           (3)
From ordinary E'=-2νZ and the previous front disintegration, ℓ(t)≤h0 E(a0)/ν uniformly (slow first-passage levels cost at least ν/h0 per unit). Thus, with
    Ξ(t)=W_net(t)−(3/2)ρ(t),   C0=3h0 E(a0)/(2ν),
    Ξ(t) ≤ L(t) ≤ Ξ(t)+C0,
    Ξ(t)≥−C0.
This is the single signed quantity that retains pressure, material direction, diffusion, commutator and all repeated high-H ascents. Not a new Gram or energy bill.

## 4. New common lower obligation; ONE upper bound would exclude the entire branch
At completed record J, ρ=J log2. From L≥0 and (3),
    W_net(t_J)≥(3/2)J log2−C0.
Even if the normalized production has fallen back, the actual signed physical reaction has to pay this entire cumulative normalization price. This only uses already available ordinary energy, not extra D3.

On F, 1/H≥exp(−L)/h0, equality on H≥h0. The exact front energy ledger and (3) yield for every prefix
    ∫_(F∩[a0,t]) exp(−Ξ(s)) dρ(s)
       ≤ h0 exp(C0) E(a0)/ν.                         (4)
Indeed exp(−Ξ)=exp(−L)exp((3/2)ℓ)≤exp(C0)h0/H on F. This has not moved a positive part through any signed integral. It is a single universal necessary inequality for the same full-field W_net; all 60 remaining formal recurrent signatures obey it. It is stronger than looking at a peak because it weights ACTUAL first acquisition of every new log-level.

**Sufficient shared barrier, OPEN:** it would be enough to prove, on the full infinite-record class, for all sufficiently late first-passage points (or a subset with divergent associated weight),
    W_net(t) ≤ (3/2)ρ(t)+log[(2+ρ(t)) log(2+ρ(t))]+C_data.       (5)
Under (5), exp(−Ξ)≥c_data/[(2+ρ)log(2+ρ)]; its integral diverges as ρ→∞, contradicting (4). The weaker sufficient subset condition is precisely divergence of ∫_{subset} dρ/[(2+ρ)log(2+ρ)], not an arbitrary sparse infinite subsequence. An upper bound Ξ≤log(2+ρ)+C is stronger and also sufficient. No claim that (5) follows from the present identities. The term that must actually be controlled is the integrated SIGNED G/α with all four physical groups and the below-front radial subtraction in W_net.

On any hypothesized infinite records, the previous dyadic fraction lemma implies that for every fixed K the vast majority of new log levels in each late dyadic block have H>K(j+1), hence by (3) must have Ξ>log(K(j+1)/h0)−C0 (once K(j+1)>h0). This is a joint physical requirement, not just a scalar selected peak. A full NS proof must forbid perpetual supercritical growth of this signed excess on enough first-passage levels; equivalently, find the actual compensation between T,Q_p,V,C and −3α². Bounding each term absolutely would discard their mutual cancellation and is not justified by ordinary energy. Do not equate normalization radial loss with a separate physical D3 budget.

## 5. Status / verification instructions
DOKAZANO: (1)–(4) for smooth prefixes, including exact pressure reconstruction, commutator and coefficient −3. All terms expressed on one same trajectory. UVJETNO: (5) sufficient to exclude all infinite records. OTVORENO: derive (5), or the weaker divergent-weight subset, from full NS. Numerical observations, algebraic sign SAT and one finite history cannot establish this. CORE should independently check both derivative routes, material/global normalization and front partition for tangencies/nulled pressure. NEMESIS should compare physical sum G against native F₂/(2Z²)+3α² from resolved full snapshots, including temporal and spatial error. Do not use archive scalar interpolation as a continuum certificate.
3/4 D3 remains untouched; no global regularity claim.