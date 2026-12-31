# Global stretch-shape regeneration: exact inherited-memory loss per record

Follow-up to db713f8d, GLOBAL_NORMALIZED_SHAPE_PRESSURE_BALANCE.md. Full unforced incompressible 3DNS, smooth finite-energy decaying fields on R³ or smooth periodic fields; identities below require the displayed derivatives/integrals to exist on the smooth prefix. No altered flow, no forcing, no appeal to a future terminal state, no use of ¾D₃. Global regularity OPEN.

## 1. Cancellation in the actual stretching vector

Let X=||ω||₂²=2Z, w=ω/√X, α=⟨w,Sw⟩, K=||∇w||₂², b=α−νK, and r=(S−αI)w as in the previous report. Then ||w||₂=1 and ⟨r,w⟩=0. Denote L=D_t−νΔ, H=∇²p, and M=Σ_l (∂_l S)(∂_l w). Since Lw=(S−bI)w and LS=−S²−Ω²−H, with Ωw=0, product differentiation gives

    L(Sw) = −Hw − b Sw − 2ν M.                       (1)

The quadratic stretching terms S²w cancel exactly, locally. This is not a cancellation of H or of the viscosity product term. Subtract L(αw) to get

    Lr = −(α+b)r − (α²+α')w − Hw − 2ν M.            (2)

The global scalar term parallel to w makes no contribution when testing against r. Incompressibility eliminates advection on the whole space and integration by parts gives

    (1/2)(||r||₂²)' + (α+b)||r||₂² + ν||∇r||₂²
       = −⟨r,Hw + 2ν M⟩.                             (3)

This identity holds even when α or b changes sign, and r is regular at ω=0. The left damping is signed instantaneously, not assumed positive. The source on the right is the *single true pressure Hessian* and the mixed spatial diffusion of the same field. In the previous shape balance ||r||₂²=A_var+B_perp (longitudinal variance and transverse tilt). Thus the growth of this positive contribution is itself constrained by (3); it is not an independent arbitrary production term. Neither ν||∇r||² nor the mixed term is being counted as an extra available energy reserve.

## 2. Exact record-to-record memory loss

Since X'/X=2b and α+b=2b+νK, the homogeneous scalar propagator from s to t in (3) is exactly

    A(s,t) = [X(s)/X(t)]² exp(−2ν∫_s^t K).          (4)

Integrate (3) over any finite smooth interval:

    ||r(t)||² + 2ν∫_a^t A(s,t)||∇r(s)||² ds
       = A(a,t)||r(a)||² − 2∫_a^t A(s,t)⟨r,Hw+2νM⟩ ds.  (5)

This factor is the exact integrating factor of the physical equation; no chosen weight or discarded return. Even if enstrophy falls between endpoints, all intermediate ratios and all signs are retained.

Let t_j be successive first hits of X=2^j X(0). For each completed doubling, A(t_j,t_{j+1})≤1/4. It is the inherited term in the identity that loses at least 75% of its squared amplitude (or 50% in norm), not necessarily the actual norm at the endpoint. Put

    G_j = −∫_{I_j} A(s,t_{j+1})⟨r,Hw+2νM⟩ ds,
    D_j = ∫_{I_j} A(s,t_{j+1})||∇r(s)||² ds.

Then

    2 G_j = ||r_{j+1}||² − A(t_j,t_{j+1})||r_j||² + 2νD_j
          ≥ ||r_{j+1}||² − (1/4)||r_j||² + 2νD_j.   (6)

If the actual r² is restored to at least its prior value, the combined signed source must supply G_j≥(3/8)||r_j||²+νD_j. This is an exact requirement, not a proof of its impossibility. Summing **all** records, including negative G_j,

    2 Σ_{j=0}^{n−1} G_j
        ≥ (3/4)Σ_{j=1}^{n−1}||r_j||² + ||r_n||²
           − ||r_0||²/4 + 2ν Σ D_j.                 (7)

In particular a uniform upper bound for the signed cumulative G_j implies square-summability of record-end r_j. No such bound from the ordinary kinetic energy has been established; even that conclusion alone does not control the between-record growth or the plane/compression terms. A simple norm form, from (3) by regularization at zero norm, is

    ||r(t)|| ≤ [X(a)/X(t)]e^(−ν∫_a^tK)||r(a)||
        + ∫_a^t [X(s)/X(t)]e^(−ν∫_s^tK)||Hw+2νM|| ds.

This norm inequality loses signs and is not the main target. The signed (5)–(7) are preferred.

## 3. Resolve both directions of deformation on actual particle paths

Away from ω=0 write R=|ω|, χ=ω/R, P⊥=I−χ⊗χ, a=χᵀSχ, ξ=P⊥Sχ, C=P⊥SP⊥ (restricted to the plane), C₀=C+(a/2)I_perp (tracefree two-dimensional strain). Define g=νP⊥Δω/R, h=νχ·Δω/R. Along the actual material derivative,

    D_t R=(a+h)R,    D_t χ=ξ+g.
    D_t a=−a²+|ξ|²+2ξ·g−χᵀHχ+νχᵀΔSχ.           (8)

To differentiate a plane vector use the covariant material derivative ∇_t^⊥=P⊥ D_t; for plane tensors use P⊥(D_t ·)P⊥. Equivalently select a parallel-transported orthonormal frame e_i, D_t e_i=−χ(e_i·D_tχ), along each particle while R>0; it introduces no additional physical rotation. From LS and the moving projector:

    ∇_t^⊥ ξ = −2a ξ +(C−aI)g −P⊥Hχ+νP⊥ΔSχ,       (9)
    ∇_t^⊥ C₀ = a C₀−3(ξ⊗ξ)_0−(ξ⊗g+g⊗ξ)_0
                     −(P⊥HP⊥)_0+ν(P⊥ΔSP⊥)_0.       (10)

Here the subscript 0 removes the trace in the plane only. For (9), P⊥S²χ=(aI+C)ξ, Ω²χ=0, and the moving direction gives (C−aI)(ξ+g); cancellation leaves −2aξ. For (10), the plane block contributes −C²−ξ⊗ξ+R²I_perp/4−H_perp+νΔS_perp; changing both sides of the plane supplies −ξ⊗(ξ+g)−(ξ+g)⊗ξ. Since C₀²=|C₀|²I_perp/2, the tracefree part of −C² is a C₀. These formulas require no eigenvalue gap or ordering, and are valid across strain eigenvalue coincidences.

For positive local a the intrinsic tilt term is restoring (−2aξ), but the tracefree planar strain has amplification aC₀. Neither sign is assumed everywhere. The actual pressure supports or opposes each, and diffusion also acts on the changing vorticity direction. In particular

    ∇_t^⊥(C₀/R) =
      [−3(ξ⊗ξ)_0−(ξ⊗g+g⊗ξ)_0−H_perp,0+ν(ΔS_perp)_0−h C₀]/R.  (11)

The intrinsic plane amplification exactly matches the local vortex-amplitude amplification; it cancels in their *physical ratio*. This is not a uniform bound when R→0, nor a new globally weighted criterion. Tracking a nonzero-vorticity material interval, tilt memory decays by exp(−2∫a) plus the exact Duhamel term from the last three terms of (9). The signed integral must include local compression/returns; global doubling does not imply every particle stretches.

## 4. Global response of the two shape components

Define the same normalized-vorticity average ⟨f⟩_w=∫|w|²f. On nonzero points the material derivative of |w|² is 2(a−b+h)|w|². The corresponding squared tilt and plane balances are

    (1/2) B_perp' = ⟨−(a+b)|ξ|² − ξ·Hχ
                  + ξ·[(C−aI)g+νΔSχ]+h|ξ|²⟩_w,
    (1/2) C_plane' = ⟨(2a−b)|C₀|²−3 ξᵀC₀ξ − C₀:H
                   −2 ξᵀC₀g+ν C₀:ΔS+h|C₀|²⟩_w.    (12)

Use (12) where these differentiated integrals are justified (e.g. nonvanishing ω, or standard bounded smooth finite periodic fields by defining zero-weight terms at ω=0 and dominated differentiation). Indeed the densities extend continuously by zero at ω=0, their chain-rule gradients in ω are O(|ω|) for bounded S; the displayed products with h,g then remain integrable under suitable regularity. On R³ one can use integrable bounds from the original smooth fields on compact time prefixes. No division by |ω| occurs in (3)–(7).

The *same* H controls two distinct contractions. No theorem says their signs must agree or oppose. The actual geometric redistribution is therefore the source of the next test. Equation (12) does not make the tilt/plane works independent reservoirs.

## 5. NEMESIS: full archived fields, no altered run

The accompanying script evaluates the untruncated full NS tangent at actual archived periodic trigonometric polynomials, with true Poisson pressure recomputed rather than identifying native truncation with the continuum. Integration uses a padded grid n=6Kcut+2 for N80 (158) and n=158 > 5Kcut for N96. The initial N96 attempt at n=188 hit the memory limit; the completed control uses padding >5Kcut, sufficient for global degree-five polynomial integrals. Nonpolynomial frame integrals are sampled, not certified quadrature. The endpoint at a spectral warning remains REFINE; these are spatial snapshot identity checks, not a continuum-in-time certificate. The frame checks are normalized-vorticity-weighted RMS; points below the explicit numerical threshold are accounted for by excluded weight. The global r equation does not use this threshold. Actual archived native evolution remains unchanged.


| Field | r² | (r²)'/2 | Pressure into r | Pressure into tilt | Pressure into plane | Intrinsic plane | Tilt coupling to plane |
|---|---:|---:|---:|---:|---:|---:|---:|
| n80half/initial.f64 | 3793.54 | -560183 | -339681 | -87427.3 | 125060 | 420122 | 247337 |
| n80half/transition_1.f64 | 3216.84 | -492870 | -297331 | -90124.5 | 99777.9 | 485680 | 225381 |
| n80half/record_1.f64 | 8409.9 | 344138 | 787614 | 756779 | -767353 | 1.75649e+06 | 454528 |
| n80half/end.f64 | 8454.07 | 342757 | 788329 | 758239 | -770896 | 1.77104e+06 | 457635 |
| n96/record_1.f64 | 8411.26 | 345980 | 790804 | 759652 | -775755 | 1.77717e+06 | 452159 |
| n96/end.f64 | 9956.87 | 303092 | 825786 | 810102 | -963170 | 2.45561e+06 | 565664 |

Max absolute global r closure 1.75e-10; max weighted RMS frame residual 1.59e-10; excluded vorticity weight ≤0. Snapshot checks, not a proof of trajectory convergence.

On the hostile N80half field the pressure term in (3) turns from negative at initialization to positive at the first record; its magnitude exceeds intrinsic normalized r damping and spatial diffusion. The tilt pressure work changes from −87,427 to +756,779, while the planar deviatoric work changes from +125,060 to −767,353. Independent N96 first-record control has the same signs (+759,652 and −775,755), despite its different cutoff. The joint unweighted tilt/plane pressure contraction is near cancellation at the first record, not an exact cancellation, and the previous global shape equation uses different coefficients. In the plane the positive intrinsic a C₀ and tilt-coupling terms can still dominate pressure braking. The entire fluid's pressure reorganizes the geometry; the total pressure action on α need not share the sign of either individual contraction. No permanent donor role is assigned.

## 6. Next smallest open physical task

DOKAZANO: (1)–(12), including the exact inherited record damping and signed requirement (7). NUMERIČKI: snapshot sign redistribution and algebra closure only. OPEN: show from the common Hessian and full diffusion product that the cumulative signed regeneration in (5)–(7), jointly with the plane and compression balance, cannot maintain the required divergence of the common signed double time-integral in db713f8d. The pressure term in (3) and either (12) can have both signs; no instant pointwise upper sign is assumed. The pressure source must remain the real global Poisson pressure; track the joint contractions of the same H rather than separately bounding them by fictitious independent budgets. Both bounded/unbounded record-time regimes still remain allowed. No reserve spent, GLOBAL REGULARITY OPEN.
