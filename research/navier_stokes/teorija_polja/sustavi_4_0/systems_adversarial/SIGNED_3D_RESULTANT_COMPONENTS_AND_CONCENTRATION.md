# Signed full 3D resultant: component exchange, geometry, concentration
2027-01-01. Same unforced incompressible R³ NS, ν>0. Every identity on smooth finite-energy prefix. Illustrative exact periodic rational trigonometric control, and strict-sign R³ localization. Ref: CONCENTRATION_RADIUS_FULL_DYNAMICS.md, FULL_PRESSURE_TRACE_JOINT_BLOCK_DEFICIT.md. Global regularity OPEN; ¾D₃ untouched.

## 1. Physical acceleration and component matrix
D_t u=g=−∇p+νΔu. In a fixed orthonormal frame, E_i=½∫u_i² and E_i'=∫p ∂_i u_i−ν∫|∇u_i|². Sum pressure works zero by div u=0, not individually. Full kinetic covariance M=½∫u⊗u satisfies M'=∫p S−ν∫Σ_k∂_k u⊗∂_k u; the pressure matrix is symmetric tracefree. The gradient covariance Q=½∫AAᵀ, A_ij=∂_j u_i, obeys
Q'=−½∫[A²Aᵀ+A(A²)ᵀ+HAᵀ+AH]−ν∫Σ_k∂_k A ∂_k Aᵀ,
where H=D²p. Trace pressure term integrates to zero by div u, but the pressure matrix may redistribute gradient energy between directions. Local D_t(A Aᵀ) has additional νΔ(A Aᵀ) before integration. Do not equate any fixed directional sign to a coordinate-invariant criterion. For orthonormal frame R(t) along a particle, B=Rᵀ(AAᵀ)R and Ω=RᵀD_tR skew, rotation correction D_tB=RᵀD_t(AAᵀ)R+[B,Ω]. If frame is spatially varying, diffusion on B also brings all derivatives of R; no cancellation assumed.

At |u|>0, n=u/|u|:
 D_t|u|=n·g, D_t n=(I−nnᵀ)g/|u|.
Pure transverse force has zero instantaneous speed work but changes later alignment. At u=0 retain vector equation; do not divide. In a planar velocity instant g need not be planar.

## 2. Exact genuine three-coordinate full NS control
On [0,2π]³ use spatial averages; x=A, B=y+z, C=A+B:
 u=(cos B+sin C+sin z, cos A+cos B−sin C, −cos B).
Four carrier pairs with k=(1,0,0),(0,1,1),(1,1,1),(0,0,1) span R³, all coefficients transverse. No nonzero continuous translation-invariance direction. Canonical periodic pressure:
 p=(cos(A−B)−cos C)/3−sin(2A+B)/6+sin B/2+sin(A+2B)/9−sin A.
Check −Δp=tr(A²) (here A in matrix notation means ∇u): pair products cos A−cos B and cos/sin C give q=cos(A−B)−cos C−sin(2A+B)+sin B+sin(A+2B)−sin A. Extra independent sin z mode contributes no q cross term but carries actual transport, gradients, viscosity.

At (x,y,z)=(0,π/2,0), u=(1,0,0), ∇p=(−4/9,−2/9,−2/9), Δu=(−3,2,0). Thus D_tu=(4/9−3ν,2/9+2ν,2/9). Nonzero third acceleration entirely pressure, even with no third velocity or Laplacian there, in a true 3-coordinate field. These are initial derivatives of the actual unique local NS solution, not an artificial forced motion.
Exact trig averages:
 E_i=(3/4,3/4,1/4);
 pressure kinetic W_i=(−1/6,−1/12,+1/4);
 ∫|∇u_i|²=(3,3,1);
 Z_i=½∫|∇u_i|²=(3/2,3/2,1/2);
 ||Δu_i||₂²=(7,7,2);
 gradient pressure contribution −∫∇u_i·∇∂_i p=(−1/2,0,+1/2);
 gradient nonlinear term −Σ_{jk}∫∂_ju_i ∂_ju_k ∂_ku_i=(+1/4,−1/2,0).
These follow by orthogonality of trigonometric carriers. Independent 12³ equally spaced quadrature (all Fourier frequencies below alias threshold) agrees within 4e−14. In this example E'_3>0 if ν<1/4 while E' negative. For initial −u, pressure unchanged, both cubic component transfer vectors reverse and viscosity unchanged. At ν=.01, Z'_i=(.18,.43,−.52), so total Z'=+.09 while one gradient direction falls and other two grow. Pressure works become (+1/6,+1/12,−1/4). These strict signs persist for a short interval by local smoothness; no claim of a completed record or infinite renewal.

R³ strict-sign transfer: take a real periodic vector potential a with curl a=u, and u_L=curl(χ(x/L)a) with fixed compact smooth plateau χ≥0. This agrees with u in growing central region. ∇p at a fixed interior point differs from periodic ∇p by O(L^-1) because stress differences are outside a ball of radius cL, bounded uniformly there, and third Newtonian derivative decays |x|^-4 (integrable at infinity). Hence the strictly transverse acceleration persists for sufficiently large L. Global cubic paired integrals scale as L³∫χ³ times periodic averages (differentiate only envelopes with O(L^-1) errors in scaled norms; fixed nonzero carrier Riesz multipliers continuous near each carrier). For pressure use duality against the derivative test, whose leading carrier modes are all nonzero: mean stress creates a slow pressure term but has asymptotically zero pairing with oscillatory test. Viscous quadratic integrals scale as L³∫χ². With near-plateau χ or sufficiently small positive ν, strict gradient/kinetic signs above persist on some legal compact smooth R³ u_L. This is a genuine allowed finite-energy initial datum, not a periodic solution asserted to have finite R³ energy.

## 3. Connection to active concentration radius, all three directions plus cross terms
Let C_r(z,t)=(r/ν²)∫φ((x−z)/r) A Aᵀ, trace F. Fixed r,z derivative exactly
 ∂t C_r=(r/ν²){∫(u·∇w+νΔw)AAᵀ −∫w[A²Aᵀ+A(A²)ᵀ+HAᵀ+AH]−2ν∫wΣ_k∂_k A∂_k Aᵀ}.
The same four material masks insert wχ_i as in CONCENTRATION_RADIUS_FULL_DYNAMICS; keep D_tχ_i, Δ(wχ_i), and every pressure source/receiver pairing. For moving r or z add actual derivatives of weights. The trace gives exactly the existing signed radius clock at each active maximum by division by rF_r, no new energy. At active max, Δ_z tr C_r≤0 only as TOTAL trace. Do not infer the same sign for each diagonal or off-diagonal component; redistribution of the weighted gradient covariance may occur. All directional interactions must be summed before applying modulus. This refines classification by physical mechanisms: longitudinal gain/loss, transverse change of direction, actual pressure rotation and signed correlation, viscosity, and movement of material zones; a shared trace budget alone cannot determine these. Frames following material directions need explicit rotation/diffusion corrections. This is a promising route to understand preparation of preturns and sustained regeneration rather than simply counting scalar records.

DOKAZANO: exact tensor/component identities; example and localization show pressure-driven transverse acceleration and directional kinetic/gradient exchange are physically allowed, including net growth with one direction decaying. OTVORENO: global restrictions on repeated constructive alignment of those full 3D components (including A and B cumulative contraction), not implied by the instantaneous example. ¾D₃ untouched.
