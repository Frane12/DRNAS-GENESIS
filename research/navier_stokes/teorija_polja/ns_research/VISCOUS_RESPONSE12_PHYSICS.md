# DRNAS VISCOUS-RESPONSE12 — gradient response and signed refeeding

Read with LOCAL-TEMPORAL12 (exact leakage audit) and
LOCAL-DISSIPATION11 (fixed-radius near/far material budget).
No fitted memory coefficient or new SAT solver. The separate trajectory experiment measures missing time-resolved fields.

## Two gradient stocks, not two copies of dissipation

On the open set r=|ω|>0 use ξ=ω/r, g=∇r, C_k=∂kξ,
s=Σ|C_k|², M=∇u, a=ξ·Sξ, v=(I−ξ⊗ξ)Sξ and
W=Δξ+sξ+2Σ(∂j log r) C_j. Then

    D_t r = a r + ν(Δr−r s);
    D_t ξ = v + νW;
    D_t g = a g+r∇a−Mᵀg+ν∇Δr−ν∇(r s);
    D_t C_k=∂k v−Σ_j (∂k u_j) C_j +ν∂k W.

Let m=|g|²/2 and d=r²s/2. Their signed evolution is

    (D_t−νΔ)m =
       a|g|² + r g·∇a − g·Mᵀg − ν g·∇(r s) − ν|∇²r|²;

    (D_t−νΔ)d =
       [a r²−ν(|g|²+r²s)] s
       + r² Σ_k C_k·[∂k v−Σ_j (∂k u_j) C_j]
       + ν r² Σ_k C_k·∂k[sξ+2Σ_j (∂j log r) C_j]
       − ν r² Σ_k|∇C_k|² − 2ν r g·∇s.

The direction formula follows from applying the product rule to
d=(r²/2)s, differentiating D_t ξ and keeping the cross-diffusion
term. Neither r g·∇a nor C_k·∂k v has a fixed sign. Direction
turning v is not itself a direction-gradient dissipation term.

Since ξ·C_k=0, m+d=|∇ω|²/2. Consequently only the vector
stock enters D=ν∫|∇ω|²=2ν∫(m+d). A direct check in regular
regions is the combined nonsingular identity

    (D_t−νΔ)(|∇ω|²/2) =
       Σ_k (∂kω)·[(∂k S)ω+S∂kω−Σ_j (∂k u_j)∂jω]
       −ν|∇²ω|².

At zeros, do not impose artificial directions or integrate the
two singular expressions across zeros as if smooth; use this vector
identity or a separately justified limiting argument. On material
subvolumes the transport flux from boundary motion cancels;
physical diffusion flux need not. On threshold-defined cores
relative transport also remains in general.

Pressure enters the time evolution of strain, not as a second
vorticity forcing. The compression/stretch alignment derivative is

    D_t a = |v|²−a²−ξ·H_p ξ +ν[ξ·(ΔS)ξ+2(Sξ)·W].

Thus D_t ∂k a includes −2C_k·H_pξ−ξ·(∂k H_p)ξ, in addition
to geometry, viscosity and the velocity-gradient commutator
−Σ_j ∂k u_j ∂j a. H_p is determined by the global pressure Poisson
problem. In particular, far strain enters a and its gradient
even if its direct contribution to J is bounded at fixed radius.

## Exact controls against instantaneous or delayed universal response

In a region with affine trace-free velocity
u=(−a x/2−Ωy, Ωx−a y/2, az), a,Ω>0,
ω=2Ω e3 and Sω=aω. Positive local stretching
b=4aΩ² raises r, but ∇ω and D_t∇ω vanish initially: ω and
Sω are spatially constant and the exact local diffusion is zero.
An actual smooth compact solenoidal R³ datum is obtained by
using curl(−χ x×u/3) with χ=1 on the patch; the identity
curl(x×u)=−3u holds there. For any fixed physical R, scaling
the datum by λu(λx) preserves this local zero-gradient jet, and
its strain at the center is O(λ²) with positive stretch aλ²;
||S_far||∞=O_R(λ^(1/2)). Thus the *near* stretch is also
strictly positive for all sufficiently large λ. No instantaneous
positive lower response to positive near stretch can hold
pointwise.

An opposite control has simultaneous initial production.
For the mean-zero periodic seed u=(cos y,0,cos x+sin(x+y)),
direct finite rational quadrature gives B=1/4 and the inviscid
contribution to M1'=3/2, where M1=||∇ω||². The pressure
term is orthogonal to the solenoidal test Δ²u. Curl-localizing a
periodic vector potential gives smooth compact R³ data with these
strict signs in a sufficiently large cube, since the fixed-width
transition contributes only O(side²) compared with the O(side³)
bulk. Increasing amplitude then makes the cubic terms dominate the
quadratic viscous loss. Thus positive H and gradient generation can
already coexist at t=0; a universal strictly positive lag cannot
be imposed by the equations.

Under u_λ=λu(λx,λ²t), r,a scale λ², g scales λ³, C scales λ,
the two local stocks scale λ⁶, their integrals M1 scale λ³
and rates M1' scale λ⁵. The physical response time scales λ⁻².
Energy scales λ⁻¹. This excludes a bound on positive instantaneous
gradient-generation rate based solely on a fixed energy ceiling,
ν and R: at sufficiently large λ the near channel has H_n>0 by
the fixed-R far bound as in LOCAL-DISSIPATION11. A disjoint
low-amplitude background can restore an exact fixed initial energy
without altering locality of the total B, D or M1' pairings.
A family of concentrated solutions is **not** infinitely many
recharges within one flow.

## Conditional near budget by gradient availability

Where the explicit local nonzero-pair angle bound
|ξ(x)×ξ(x+z)|≤K(t)|z|^(1/2) holds for |z|<R,
the Biot–Savart contraction, fractional integration L²→L³
and interpolation give |B_near|≤C K Z√M1 as in FEEDBACK10.
Define η=ν√M1/(CKZ) when KZ>0. Then

    (B_near−νM1)_+ ≤ (C² K² Z²/ν) η(1−η)_+,
    J_near ≤ (C⁴/ν²)∫ K⁴ η² (1−η)_+² dτ,  dτ=Zdt.

Treat the vanishing-K case directly, with B_near=0 under the
angle bound. This is a geometric conditional sufficient criterion,
not a new storage or a restatement of J: η compares an actually
available global gradient stock with an independent angle-driven
stretching bound. Only time spent in the unsaturated response
regime can contribute to the upper bound. K can be prescribed by
the independent angular geometry; C is the analytic inequality
constant, not a fit. The full evolution above does **not** establish
that this weighted unsaturated-time integral is finite or that
recurrent refeeding pushes η to one. The fixed-R far term remains
separate and must be retained for the full J.

Finally, the exact LOCAL-TEMPORAL12 witnesses at one common
cutoff and radius exhibit opposite signs of the projected
B_near' defect: it cannot be subtracted as a universal correction.
The physical stock identities and finite rational witnesses do
not remove the open full-versus-projected trajectory estimate.

## Actual DRNAS CORE/NS-SAT audit (finite only)

With `--sat`, the companion script constructs 60 exact rational periodic
initial states at common cutoff N=3 and radius R=1/6, assigns signs
using the alternating Taylor enclosures for the ball multiplier, and
feeds only the resulting finite Boolean predicates through the existing
`engine.finite.query`. Queries: a certified positive leakage, a
certified negative leakage, and both signs on one interval. The test
requires SAT/SAT/UNSAT respectively, with a second certificate
checker invoked by the existing engine. The Boolean solver checks
the selection and negative control in this finite catalogue, not the
PDE or validity of a claim over all initial data. This is separate
from the exact affine and compact-localization mathematical controls.

## Necessary cost of repeated first-hit records

For one fixed R and a completed first-hit doubling on one trajectory,
let Δt=b−a, ΔE=E(a)−E(b), and ΔJ_n be the near cost on this block.
The energy clock gives ΔE=2νΔτ and Cauchy gives
log 2≤√(Δτ ΔJ_+), where ΔJ_+ is the actual full positive-growth
cost on the same interval. FEEDBACK10 gives the far-block bound
ΔJ_f≤3Δt/(πR³), so Minkowski yields the exact necessary inequality

    √ΔJ_n ≥ [√(2ν) log 2 / √ΔE − √(3Δt/(πR³))]_+.

Zero ΔE cannot contain a nontrivial doubling, by the energy
clock. Successive first-hit blocks are disjoint, including their
inactive gaps; energy or near cost is counted only once. If infinitely
many such records occur before finite T, their individual ΔE→0
and Δt→0; hence the lower bound forces their near costs to become
unbounded (and the cumulative near cost diverges). The unresolved
step is an independent upper bound for the near cost of one fixed
arbitrary datum, not the necessity of a divergent cost if records
continue indefinitely.

Local run of the existing CNF-only CORE path and independent verifier
completed all three finite queries: SAT (positive, seed 23), SAT
(negative, seed 26), UNSAT (both). SAT16 path counts audited all 64
selector assignments, including padding. None of these finite results
asserts UNSAT or SAT for a continuum regularity problem.
