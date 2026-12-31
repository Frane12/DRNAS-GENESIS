# DRNAS — zonska tenzorska bilanca i zajednička analitička ograda
31.12.2026. **GLOBAL REGULARITY — OPEN.** Follow-up to MID-MULTILEVEL and MID-ZONES-TRANSFER. The ordinary energy pays not only the scalar velocity-parallel part but also the entire bounded **symmetric matrix** response tested through the same backward heat geometry. This yields a signed zone-count-independent tensor ledger and a refined sufficient bound for the actual all-history adjoint remainder. It does not bound the whole adjoint yet. Protected ¾D₃ untouched. No new numerical PASS.

## 1. Exact physical-zone tensor, with the interface included
On one smooth finite R³ unforced incompressible NS prefix [a,τ], let F=u_t−νΔu=−Π div(u⊗u), E=||u||₂²/2, E′=−ν||∇u||₂². All pressure is in F. Write sym(A)=(A+Aᵀ)/2. For each actual nonnegative physical material label χ_i, Σ_i χ_i=1, define the symmetric tensors
    K_i=(1/2)∫χ_i u⊗u,
    D_i=ν∫χ_i Σ_l (∂_l u)⊗(∂_l u),
    J_i=∫χ_i sym(F⊗u).
From the full vector equation and two integrations by parts,
    K_i′ = J_i−D_i+(1/2)∫(∂_tχ_i+νΔχ_i)u⊗u.        (1)
For actual material labels ∂_tχ_i=−u·∇χ_i. The last tensor is therefore the actual advection/diffusion marker term, not a new sign. It cancels in the full spatial sum. The trace of J_i is direct projected force work, NOT the physical kinetic interface flux alone (the advective and viscous marker terms distinguish them). Both K_i,D_i are positive semidefinite. In the complete sum Σ_i tr K_i=E, Σ_i tr D_i=ν||∇u||²; Σ_i tr J_i=0. Individual tensor components of Σ_i J_i need not vanish. This ledger retains the full pressure and orientation, rather than assuming pressure has a favorable sign.

## 2. A dual heat partition: exact finite signed matrix work
The following is a TEST partition, not a replacement of the actual transported markers in (1) or of the MID-MULTILEVEL source tensor. At the endpoint τ take the genuine physical labels χ_i(τ). Define the backward-caloric test labels
    h_i(v)=e^(ν(τ−v)Δ)χ_i(τ),    a≤v≤τ.
By positivity and mass preservation of the heat kernel, h_i≥0, Σ_i h_i=1, ∂_v h_i+νΔh_i=0. The number of zones can be arbitrary finite or countable. They do not evolve as material labels; their role is to test the actual full force via the same heat geometry. All u,F remain those of the original solution.

Define K_i^h,D_i^h,J_i^h by replacing χ_i by h_i in (1). The advective/diffusive test-label defect now vanishes EXACTLY:
    (K_i^h)′=J_i^h−D_i^h.                               (2)
Consequently, using nuclear norm ||A||_* = sum singular values,
    Σ_i ||∫_a^τ J_i^h dv||_*
        ≤ Σ_i [tr K_i^h(τ)+tr K_i^h(a)+∫_a^τ tr D_i^h dv]
        = E(τ)+E(a)+(E(a)−E(τ)) = 2E(a).               (3)
The PSD facts justify every norm and Tonelli handles countable partitions. In particular (3) is a uniform upper bound for **all signed tensor entries jointly**, independent of zone number, spatial shape, or how the physical endpoint partition was chosen. Completed signed totals, not absolute-in-time fluxes. It is the same ordinary energy as before, not 2E(a) available for each zone or each new record.

Dual interpretation: for any constant symmetric matrices B_i with ||B_i||_op≤1,
    |∫_a^τ∫ F·(Σ_i h_i B_i)u|≤2E(a).
This pays orientation-dependent components which cannot in general be expressed as a scalar βu. Symmetric B_i may map u to a nonparallel vector. A general skew matrix cannot be paid by this quadratic identity; do not assume the actual nonparallel response is entirely paid. The bound is exact for all full-pressure forces; pressure work may be nonzero in each entry.

## 3. Shared one-sided upper bound for arbitrary matrix tests, including actual markers
Let B(v,x) be a real symmetric bounded matrix test, smooth on finite prefixes with justified integrations by parts. No independence from the actual u is needed. Define E_B=(1/2)∫uᵀBu, D_B=νΣ_l∫(∂_l u)ᵀB(∂_l u), H_B=∂_vB+νΔB. The full signed force contraction is
    ∫_a^τ〈F,Bu〉dv = E_B(τ)−E_B(a)+∫_a^τ D_B dv
                      −(1/2)∫_a^τ∫uᵀ H_B u.           (4)
Proof: differentiate E_B, substitute u_t=F+νΔu; symmetry gives
    ∫uᵀ BΔu = −Σ_l∫(∂_l u)ᵀ B(∂_l u)+(1/2)∫uᵀ(ΔB)u.
This proves (4) without dropping the actual pressure, and does not divide by |u| at its zeros. If mI≤B≤MI throughout the prefix,
    ∫_a^τ〈F,Bu〉dv ≤ (M−m)E(a)+H_−(B),
    H_−(B)=(1/2)∫_a^τ∫[−uᵀ H_B u]_+.                (5)
Indeed endpoint plus signed viscous test term is bounded above by M[E(τ)+∫ν||∇u||²]−mE(a)=(M−m)E(a). This works even if m or M is negative. The defect estimate keeps the actual contraction, not its separate tensor norm; only its strictly unfavorable sign is charged. The global constant isotropic component costs zero.

For actual material B=Σ_i χ_i B_i(v), the exact defect is
    H_B=Σ_i χ_i B_i′+Σ_i (−u·∇χ_i+νΔχ_i) B_i.        (6)
The interface sum in (6) may use B_i−B_ref for any common spatially constant matrix B_ref(v), because Σχ_i=1. Thus only coefficient differences generate interface penalty, with all pressure and transport still in (4). It is incorrect to throw away that penalty merely because the unweighted marker sum vanished. Take B=Σ_i h_i B_i(v) instead and the second sum cancels by the backward heat equation: H_B=Σ_i h_i B_i′. E.g. if B_i are absolutely continuous, H_−(B)≤∫ E(v) sup_i [−λ_min(B_i′(v))]_+ dv. Constant coefficients give zero defect. For piecewise smooth restarts, keep the additional signed jumps −(1/2)∫uᵀ[B]u at every restart (not one bound per window free). No multiplied budget through infinitely many resets. All statements can first be proved with finite partitions and smooth tests; bounded countable heat partitions extend by dominated convergence, using finite-prefix regularity. At measurable terminal labels take limits τ−ε→τ, with h_i convergence in local L¹ and boundedness.

## 4. One inequality for the original signed high/middle work
Keep precisely the common all-history solenoidal adjoint Φ_τ(v) from MID-ZONES-TRANSFER and original full signed negative D₀, with
    W_τ=∫_{J_R∩[a,τ]} R_fresh/[μ(1+ρ)]
       =∫_a^τ〈F,Φ_τ〉dv−∫_{J_R∩[a,τ]}D₀/[μ(1+ρ)].
Do not rerun or separately sum the work for different source cells. Set Ψ_B=Π(Φ_τ−Bu). F is solenoidal, so the exact split holds even when Bu is not solenoidal:
    〈F,Φ_τ〉=〈F,Bu〉+〈F,Ψ_B〉.
The already validated div–curl Hardy–BMO pairing against the solenoidal Ψ_B bounds the residual by C||u||₂||∇u||₂||Ψ_B||_BMO. Thus after the single ordinary-energy Cauchy inequality (not a new reserve),
    W_τ ≤ (M−m)E(a)+H_−(B)
            + C E(a)/√ν (∫_a^τ||Π(Φ_τ−Bu)||_BMO² dv)^(1/2)
            −∫_{J_R∩[a,τ]} D₀/[μ(1+ρ)].              (7)
All bounds hold concurrently for one B. Equivalently take the infimum of the right side over allowed tests (do not minimize terms separately). The L∞ residual suffices via the previously proved L²_t L¹_x bound of F without needing a BMO numerical estimator. B=β(v)I constant in x and not time-independent may alternatively use exact global kinetic cancellation 〈F,u〉=0, avoiding its artificial time defect. Adding this common scalar at each v makes no change in residual work, although (5) may represent it less sharply.

For a hypothetical singular path W_τ≥(3/2)log(1+ρ(τ))−C. It is sufficient to construct tests B_τ on that one full history with
    (M_τ−m_τ)E(a)+H_−(B_τ)
    + C E(a)/√ν ||Π(Φ_τ−B_τu)||_(L²_v BMO_x)
          = o(log(2+ρ(τ)))                            (8)
along an unbounded record sequence. A bounded spread constant-matrix heat partition pays the first term uniformly and has H_−=0; only its **common actual residual** must still be controlled. No claim that (8) follows from energy, (3), a fine partition, or empirical donor dominance. In particular arbitrary time-dependent fitting B to Φ might force large matrix amplitude, time defect, or a singular ratio near velocity zeros. No artificial clipping of the residual is allowed. Uniform control of (8), or the original signed W upper using D₀, is OPEN. (7) isolates the orientation-sensitive component in a single common budget; it is stronger as an admissible test family than subtracting only a global scalar velocity multiple.

## 5. Numerical precision note for MID-MULTILEVEL
The negative cross-receiver finding on N128 was specifically the NONLINEAR CZ subtotal. Summing the committed 17 native samples' CZ+VZ+MZ gives a positive full cross-receiver derivative at the first 12, negative at the final five. At t=35.81539, the respective subtotals (−965.149+834.463+493.356)e−6 give +362.670e−6. The sampled switch is between 37.73539 and 37.97539. B's total gradient rate remains negative at all 17 despite high diagonal revival. This is why (7) retains the full response, and why subtracting only a negative nonlinear cell would be invalid. Numerical evidence only, REFINE_REQUIRED. No new run.

**DOKAZANO:** (1)–(7), exact count-independent finite signed tensor price (3) for dual heat tests. **UVJETNO:** (8) closes this signed route. **OPEN:** prove it for the actual adaptive middle renewal or obtain a stronger signed residual upper. No global proof, no independent-zone energy multiplication, no discarded pressure, ¾D₃ untouched.
