# CORE: exact full-pressure material commutator has both signs on actual active R³ histories

**DOKAZANO (local).** The shared pressure term in the material space-time commutator hierarchy cannot be assumed sign definite, even on smooth finite-energy full NS initial fields with strictly growing Z and χ>1. We construct both signs at fixed U* and ν>0. This does not refute a data-dependent cumulative bound over a single fixed history.

## Definitions and signs

A_ij=∂j u_i, S=sym A, ω=curl u, q=Sω=ω·∇u, L=−Δ, p=L^-1 tr(A²) (−Δp=tr A²), H_p=∇²p, G_f=∇L^-1 f rowwise, Q the rowwise orthogonal gradient projection. The common term is
`P_comm=−2<G_ω H_p,G_q>+2<Q(G_ω S),∇p⊗ω>.`
Twice integrating the first pairing by parts and once integrating the second gives exactly
`P_comm=−2∫p{∂j∂l[(G_ω^T G_q)jl]+∂i[(Q(G_ω S)ω)i]}dx.`
No replacement pressure, no independence assumptions between source factors.

Under u→−u, G_ω,S,ω change sign; q,p,G_q,H_p unchanged, hence both summands are odd of degree five. But simple reversal flips P, so it alone does not verify both signs on growing records. The following independent fields fix that issue.

## Exact periodic rational check

On (2π)^3 use mean integrals and six sine Fourier pairs, û(k)=ia and û(−k)=−ia; thus u=−2Σa sin(k·x). Each real listed vector is perpendicular to k. All three directions present, nontrivial pressure. The companion exact BigInt script core_pressure_commutator_exact.js evaluates all generated modes by unrestricted convolution. Its pressure p is solved per Fourier mode from tr(A²) with zero mean; Q's zero mode is zero. It evaluates both displayed formulas independently and asserts equality.

| k | positive witness a | negative witness a |
|---|---|---|
| (1,0,0) | (0,2,1) | (0,2,−1) |
| (0,1,0) | (1,0,2) | (2,0,−1) |
| (0,0,1) | (2,1,0) | (−2,3,0) |
| (1,1,0) | (1,−1,1) | (3,−3,0) |
| (1,0,1) | (1,2,−1) | (−1,0,1) |
| (0,1,1) | (1,1,−1) | (2,−3,3) |

All values exact, U=||u||², Z=||ω||², A=||∇ω||², P=<ω,q>, C=<Gω,Gq>:

| quantity | positive witness | negative witness |
|---|---:|---:|
| U | 54 | 130 |
| Z | 78 | 214 |
| A | 126 | 382 |
| P | 40 | 32 |
| C | 20 | 16 |
| first pressure pair | 46768/15 | −5448/5 |
| second pressure pair | −2764/5 | 8360/9 |
| P_comm | **38476/15** | **−7232/45** |
| integrated scalar form | 38476/15 | −7232/45 |

The arithmetic signs are exact, not floating approximations. A single uniform positive amplitude multiplies pressure pair by fifth power; P is cubic, U,Z,A quadratic. This permits χ>1 independently of signs.

## Rigorous compact localization to R³

For either periodic trigonometric polynomial use a smooth periodic zero-mean vector potential a_per with curl a_per=u. For fixed nonzero real nonnegative C∞ compact cutoff φ, set
`u_R(x)=curl(φ(x/R) a_per(x))`.
This is exactly divergence-free, smooth compact support. For every fixed derivative order and 1<p<∞, u_R and derivatives equal φ_R times periodic expressions up to O(R^{3/p−1}) in Lp. Products have analogous leading envelopes, with powers depending on degree.

We explicitly control the potentially problematic inverse-gradient zero frequency:
* Gω is the order-zero multiplier ∇L^-1 curl applied to u_R. Its periodic leading input has zero mean.
* Gq=−Q(u⊗ω) exactly, since q_i=∂j(u_i ω_j). Here u is odd and ω even, so periodic u⊗ω is odd and zero-mean.
* H_p is an order-zero multiplier applied to tr(A²), whose periodic mean vanishes by periodic integration by parts and incompressibility. Equivalently one can use order-zero double Riesz multipliers applied to second derivatives of u⊗u.
* ∇p follows from p=L^-1∂i∂j(u_i u_j) and uses order-zero double Riesz multipliers applied to ∇(u⊗u), whose periodic leading input has zero mean because it is a derivative.
* Q(Gω S) has odd periodic input Gω S (Gω odd, S even), hence zero mean. The other factor ∇p⊗ω is also odd.

For a nonzero mode k and smooth compact envelope f, any bounded homogeneous order-zero multiplier m continuous away from 0 satisfies
`||m(D)(f(x/R)e^{ik·x})−m(k)f(x/R)e^{ik·x}||_2=o(R^{3/2})`.
This follows by rescaling Fourier variable and dominated convergence since m(k+ξ/R)→m(k). For the Riesz products used here, uniform Lr multiplier boundedness for 1<r<∞ and interpolation give the corresponding o(R^{3/p}) for all finite p>1. Finite sums and products follow by Hölder. No lower cutoff on actual R³ frequencies, no L∞ Leray bound. Every intermediate periodic leading field presented as input to a potentially discontinuous zero-frequency multiplier has zero mean, or is differentiated before applying the multiplier. The envelope errors are controlled in finite Lp and do not require spatial moment assumptions for later NS times.

In particular, Gω has envelope φ_R, S has φ_R, q and Gq φ_R², H_p and ∇p φ_R², Q(Gω S) φ_R², and ∇p⊗ω φ_R³, with errors of order o(R^{3/p}) in each appropriate Lp. Thus both terms of the pressure pairing equal the integral of φ_R⁵ times their periodic density up to o(R³). Average oscillatory integrals at all nonzero modes are o(R³) by rescaling and Riemann-Lebesgue. Therefore
`R^-3 P_comm[u_R] → (∫φ^5) P_comm_per[u]`.
Similarly R^-3 U,Z,A limits are respective periodic mean times ∫φ²; P has factor ∫φ³ (positive); C has factor ∫φ³. Signs above survive for sufficiently large R. Exact finite-energy full pressure is obtained by the full Poisson equation on R³, not localization of the pressure itself.

Choose B>0 sufficiently large for each fixed R (or uniformly for large R) so that χ>1, hence Y=P−νA>0. Exact NS scaling u_λ(x,t)=λu(λx,λ²t) at the same ν scales U by λ^-1; select λ=U/U*, keeping the desired positive initial energy exactly fixed between witnesses. At this scaling q~λ³, Gq~λ², Gω~λ, H_p~λ⁴, S~λ², ∇p~λ³, ω~λ², dx~λ^-3; P_comm scales λ⁴, preserving its sign. χ is NS-scale invariant, since U scales λ^-1, Y scales λ³, Z² scales λ². Strict χ>1 and signed P_comm persist for a nonzero data-dependent initial time interval by smooth local NS evolution and continuity. This also establishes both signs of the short-time signed integral, even when restricted to the active growing Z record on these intervals, and with any continuous positive weight.

## Precise limitation

The local pressure feedback in the common hierarchy has no universal positive or negative sign. Its signed integral is not universally nonpositive nor nonnegative even on actual growing record intervals. This does NOT establish any divergent net positive contribution on one fixed initial field, nor refute a data-dependent finite cumulative bound. The shared pressure source must remain coupled to the remaining commutator terms in any such proof. No additional J_E/A or ¾D3 is spent.
