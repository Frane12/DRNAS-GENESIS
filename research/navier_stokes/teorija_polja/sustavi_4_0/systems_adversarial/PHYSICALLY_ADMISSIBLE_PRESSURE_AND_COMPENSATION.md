# Physically admissible versus forbidden configurations: exact pressure freedom at a fixed core and true geometric compensation

Continuation of f069e14d and Frane's request to prove what is and is not permitted by the full physics. The statements concern real smooth solenoidal finite-energy data on R³ and their local unforced NS evolutions, not independently prescribed pressure, not an artificial forcing, not a purported singular solution. GLOBAL REGULARITY OPEN; ¾D₃ untouched.

## 1. What is exactly forbidden by the actual whole-field equation

Fix an entire real velocity field u on R³ with the regularity of a smooth prefix, not merely its values in one region. Then q=tr((∇u)²)=|S|²−|ω|²/2 and canonical p=(−Δ)^(-1)q determine pressure uniquely up to a constant. In particular tr H=−q and the compatible projector identity Π_H(4S²+ω⊗ω)^o=−H^o from 23056923 hold. A pressure satisfying a different trace, or an arbitrarily assigned deviatoric Hessian for that SAME entire field, is not allowed.

In addition the full tensor decomposition proved in f069e14d is

    ||u||₄⁴=||p||₂²+(1/2)||p+|u|²||₂²
                        +2||C||₂²+||Π_plane(u⊗u)^o||₂²,
    C=(−Δ)^(-1)curl N, N=−Π div(u⊗u).

The actual nonlinear transport satisfies −⟨d,C⟩=ν√X α, so for any square-integrable actual pressure current f and D=||d||²>0,

    [⟨p,f⟩²+(⟨p+|u|²,f⟩)²/2]/||f||₂²
                  +2ν²X α²/D+||Π_plane(u⊗u)^o||₂² ≤ ||u||₄⁴.

The usual zero-denominator conventions apply. Every violation of these exact necessary constraints is forbidden for full 3DNS. They are NOT a sufficient finite list of admissible full histories. In particular pressure and transport cannot independently use the full same quadratic source. The incompatibility theorem C1–C4 of dbfb940e rules out O=(ω⊗ω)^o being completely Hessian-compatible for any nonzero sufficiently regular solenoidal ω. Its actual A clock refinement produces a positive cumulative deficit, as does the actual spectral transport T7. None of these says that the remaining available deformation can never compensate those deficits.

## 2. What the local core alone CANNOT determine: an exact remote-zone construction

We prove an exact realization theorem. Let u_core be any real compactly supported smooth solenoidal field (or given such field in a bounded core, kept fixed below). Place the recipient at the origin inside it. Let H_* be ANY real symmetric matrix satisfying

    tr H_* = −q_core(0).

There is a compact smooth solenoidal u₀ equal to u_core on a neighborhood of the entire core and whose actual full decaying pressure has Hessian H_* at the origin. Its total kinetic energy is finite, but is NOT prescribed to equal that of the original core. Different choices are different permissible initial fields, not alternative pressures on the same initial field.

Proof. Because supports can be separated, for a distant compact solenoidal donor v one has q[u_core+v]=q[u_core]+q[v] exactly at the initial time. In the core the donor pressure is harmonic, so its Hessian trace is zero. By q[v]=∂i∂j(v_i v_j) and integration by parts away from the support,

    H_v(0)_(ab)=∫ ∂abij G(−z) v_i(z)v_j(z) dz,
    G(x)=1/(4π|x|).                                (R1)

Let φ be a nonzero radial smooth compact bump supported in the unit ball with nonzero derivative. At center R n, unit n, define v=curl(e φ(x−R n)) for a fixed unit vector e. This is a true compact solenoidal swirl; by radial symmetry

    Q_v=∫ v⊗v = s(I−e⊗e), s>0.

As R→∞, the leading term of (R1) is ∂abijG(−Rn)Q_v, with absolute error O(R^(-6)) for a fixed bump, by the fifth derivative bound of G and the finite support. Because ∆G=0 outside the origin, the isotropic part of Q_v contributes zero; the leading Hessian is −s∂abeeG(Rn).

For e=n, rotational symmetry around n forces the actual donor Hessian at the recipient to be exactly axial tracefree for every large R. Its nn entry has leading value

    −24s/(4π R⁵)<0

because ∂nnnn G(Rn)=24/(4π R⁵). Thus all sufficiently large finite R give a strictly negative axial generator, with no approximated tensor direction. For e perpendicular to n, the same computation gives a positive nn entry, since ∂nnee G(Rn)=−12/(4π R⁵). Use two separate donors centered at +Rn and −Rn, with orthogonal swirl axes e₁,e₂ in the transverse plane and identical bumps. Reflections through the coordinate planes containing donor centers and rotation interchanging e₁,e₂ imply that the individual Hessians are diagonal in (e₁,e₂,n), and their sum swaps the two transverse components. Thus the sum is exactly axial tracefree with positive nn entry for sufficiently large R. The supports are disjoint, so it is precisely the pressure of the SUM of the actual donors, not a prescribed torque. This provides axial tensors of both signs, of the form c(n⊗n−I/3).

Any desired difference H_*−H_core(0) is symmetric tracefree. Diagonalize it with orthonormal eigenvectors n_i and eigenvalues λ_i, Σλ_i=0. Then it is Σ λ_i(n_i⊗n_i−I/3). Choose the sign-correct axial donor or donor pair along each n_i at sufficiently large distinct finite radii, disjoint from all other supports. Multiplying each donor's initial velocity by an appropriate real amplitude multiplies its entire pressure Hessian by the square of that amplitude; choose the magnitudes to generate precisely λ_i. Contributions add exactly because the support interiors are disjoint. The result is a single compact smooth solenoidal whole field with the fixed core and prescribed H_*.

If one wishes to prescribe a nonzero local vortex/strain jet in the core itself, any matrix A₀ with tr A₀=0 is realized by a compact curl field equal to A₀ x near the origin: curl[−x×(A₀x)/3]=A₀x for this homogeneous solenoidal affine field, then multiply the vector potential by a smooth cutoff equal to one on the desired core before taking curl. More generally the theorem keeps any existing core unchanged. Standard smooth local existence provides a real unforced NS trajectory for each constructed entire u₀.

Consequently from the exact D_t A=−A²−H+νΔA, the local tracefree material acceleration of the gradient can have any sign at the initial instant while the core A, ω, their spatial derivatives and q are unchanged. Where ω≠0, the actual D_t a=−a²+|ξ|²+2ξ·g−χᵀHχ+νχᵀΔSχ has either sign depending on this permitted distant geometry. This does not assign arbitrary pressure to a fixed whole field. It shows why a rule based only on the present local core cannot preclude the momentary restoration of favorable deformation from the environment.

## 3. Physical limitation: distant pressure authority costs actual kinetic stress

There is nevertheless an explicit physical restriction on the preceding donor construction when actual available kinetic energy and distance are fixed. Let a source stress χ_far u⊗u belong to the same full fluid, with 0≤χ_far≤1 supported at distance ≥B from a receiver x. Define its pressure contribution from q_far=divdiv(χ_far u⊗u). This is a stress-source split, different from simply masking q; the actual mask derivatives in q_far are kept automatically by moving both derivatives onto G. It is harmonic at x, and by R1

    |eᵀH_far(x)e| ≤ 204/(4π B⁵)∫χ_far |u|²
                  = (102/π) E_far/B⁵             (R2)

for any unit e, E_far=(1/2)∫χ_far |u|². Here we used the explicit derivative tensor of 1/r:

    ∂ijkl G =
      [105 n_i n_j n_k n_l
       −15(6 terms δ_ij n_k n_l)
       +3(3 terms δ_ij δ_kl)]/(4π r⁵),

whose absolute contraction with e,e,u,u is bounded by (105+90+9)|u|²/(4πr⁵). There is no assumed favorable orientation. The bound also applies to a full partition of the stress source, not a separate subfluid, with all exact donor signs and shared q.

In particular a genuinely fixed distant region of fixed finite kinetic energy cannot generate an unbounded local Hessian. If an attempted branch A renewal needs |eᵀH_far e|≥γ h_i^(-2) from sources outside Λ ℓ_i, the necessary cost is

    E_far ≥ (π/102) γ h_i^(-2)(Λℓ_i)^5
          = (π/102) γ Λ⁵ ν² ℓ_i,
    ℓ_i=ν²/R_i, h_i=ℓ_i²/ν.                        (R3)

The needed energy goes to zero at ever smaller scales. On geometric records Σ ℓ_i is finite, and zone energies may be reused in an exact signed exchange; R3 is not a new consumable dissipation. This does not yield a contradiction by summing ordinary kinetic energy. It illustrates the precise difference between forbidding arbitrary distant renewal at fixed physical scales and forbidding recurrent near-scale geometry on the SAME path. D6–D8 earlier give complementary q-based near-distance errors for the full Poisson source.

## 4. Actual allowed sign configuration on R³: negative pressure but continued growth

An additional exact countertest prevents replacing the still-missing cumulative upper by a false pointwise sign assumption. On the periodic 2π cube take the following explicit smooth solenoidal trigonometric polynomial, written as Σ[a_k cos(k·x)+b_k sin(k·x)]:

| k | a_k | b_k |
|---|---|---|
| (1,0,0) | (0,−2,1) | (0,0,−1) |
| (0,1,0) | (−2,0,−1) | (−1,0,0) |
| (1,1,0) | (−2,2,2) | (−2,2,−3) |
| (0,0,1) | (−1,1,0) | (0,2,0) |
| (1,0,1) | (−2,−1,2) | (2,3,−2) |

All dot products k·a_k,k·b_k vanish. This is genuinely 3D and unforced. Compute full pressure from q, not a truncated autonomous pressure, and use ν=1/100. Exact Gaussian-rational Fourier convolution with normalized periodic spatial averages gives

    X=64, P=17/4, α=17/256, K=119/64, 
    b=α−νK=153/3200, Z'=Xb=153/50>0,
    p_w=−3787/1920<0,
    c_comp=17/256, ||d||₂²=99/8192000,
    ||Sw||₂²=877/128,
    ℛ=Q+α²/2=239559767/49152000>0,
    Q=935357/192000>0.

The included exact.py reproduces every coefficient, convolution and sign with rational arithmetic; search.py documents only the prior numerical selection of the polynomial and is not the proof. In particular this exact full field turns negative pressure work into positive total response by other genuine geometric terms. It is not a periodic singular solution.

Transfer this strict sign configuration to allowed R³ data rigorously. The zero-mean finite Fourier polynomial has a real periodic vector potential A_per with curl A_per=u_per (Fourier coefficient i k×u_k/|k|²). Choose smooth compact χ with values in [0,1], identically one in a large plateau relative to its transition volume, and let χ_L(x)=χ(x/L). Define

    u_L=curl(χ_L A_per)=χ_L u_per+∇χ_L×A_per.

This is smooth compact solenoidal. For any fixed derivative order, its derivatives equal χ_L times the corresponding periodic derivative plus O(L^(-1)) uniformly on an O(L³) support. In normalized L^p norms these errors vanish. The q_L source is χ_L² q_per plus o(1) in L^(-3/2)-normalized L². The periodic q_per has mean zero identically by its divergence form.

The actual R³ pressure Hessian is the bounded Fourier multiplier with symbol −ξ_iξ_j/|ξ|² on q_L. For each of the finitely many nonzero Fourier modes k of q_per, the slowly modulated χ_L² e^(ik·x) has Fourier mass concentrated near k. By a change of frequency variable and dominated convergence (bounded multiplier continuous at k≠0), its Hessian multiplier differs from χ_L² times the periodic Hessian by o(L^(3/2)) in L². Summing the finite modes proves the same for q_L; no zero-mode problem because q_per has zero mean. The actual R³ pressure contraction with ω_L⊗ω_L follows by Cauchy, with o(L³) integral error. Other needed terms are finite polynomial products of derivatives; standard cell averaging against the slowly varying cutoff gives their leading integrals with factors ∫χ^p (p=2,3,4). Thus normalized X ratios, α, K, c, d², pressure work and ℛ,Q approach the corresponding periodic formulas with factors ∫χ^p/∫χ². In particular ν stays exactly 1/100. Choose a sequence of smooth χ approaching a plateau with negligible transition (all p=2,3,4 ratios approach one), and then choose L sufficiently large for each. The strict rational inequalities above persist for some finite compact R³ u_L. This is an existence argument, not an assertion that a particular untested finite box already meets a numerical tolerance.

The smooth local unforced R³ solution from that u_L therefore has p_w<0, Q>0, ℛ>0 and Z'>0 at t=0, and, by continuity of these actual regular-prefix quantities, on a sufficiently short positive interval. This rigorously proves that NONE of the following universal pointwise rules is allowed: "negative total pressure work forces immediate reversal", "negative pressure work makes total shape regeneration nonpositive", or "the geometry can never compensate pressure braking." A finite positive interval does not establish a sequence of growing records, let alone infinite regeneration.

## 5. Precisely what is and is not established about the requested cumulative gate

FORBIDDEN from the full equations: arbitrary pressure for a fixed entire u; pressure trace inconsistent with q; incompatible stress capacities that violate the shared orthogonal/projection inequalities; nonzero completely compatible vortex O; zero normalized transport share through infinitely late productive A records; unbounded pressure Hessian generated by fixed-energy sources remaining at a fixed nonzero distance.

PHYSICALLY ALLOWED (actual realizations): different legal surroundings produce either local pressure-Hessian direction while the core field itself is unchanged; negative full pressure work can coexist with positive true geometric renewal and actual Z growth, even on R³. The examples change legal initial fields, or evolve one such field locally. They do not hold its ordinary energy budget fixed while secretly altering the pressure.

OPEN: whether ONE fixed finite-energy allowed initial condition can indefinitely renew these compensating mechanisms on successive shrinking full records. The above exact sign counterexamples forbid a pointwise shortcut; the theorem D11/F11 still requires an independent strict CUMULATIVE upper of the same pressure+geometry+transport response below θ_M. All existing linear deficits must remain, with same four material zones and all signed cross terms in their proper scope. Neither the local realizability theorem nor the finite sign witness establishes or refutes global regularity. Global regularity A and B OPEN; ¾D₃ untouched.
