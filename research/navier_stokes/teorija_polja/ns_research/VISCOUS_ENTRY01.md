# DRNAS VISCOUS-ENTRY01

Research only, unforced incompressible periodic 3D Navier–Stokes. The goal is
entry, not another proof of stability once a small regime has been reached.
This campaign reuses the NS orchestrator (GENESIS hypothesis and NEMESIS/NHC
checks), the paired CAPTURE solver and signed scale observer, the PRESSURE-VISC01
B-decomposition, and the original IRS22/renewal exact verifier. No evidence is
promoted to proof memory.

## Continuum calculation (smooth solution)

Use Z = (1/2)⟨|ω|²⟩, P = ⟨|∇ω|²⟩, B = ⟨ω·Sω⟩,
D = νP, and E = (1/2)⟨|u|²⟩. CAUTION: the CAPTURE CSV calls
stretching P, dissipation D, and may use B for a different derivative budget.
The adapter renames the quantities; it does not change the solver.

Let D_t = ∂_t + u·∇. Then D_t ω = Sω + νΔω and
D_t S = -(S²+Ω²) - Hess(p) + νΔS, with Ωω = 0. Integrating the material
derivative and commuting ∇ with D_t gives

    B' = ⟨|Sω|² − ωᵀ Hess(p) ω⟩
         + ν⟨2 Δω·Sω + ωᵀ(ΔS)ω⟩,
    P' = 2Σ_j ⟨∂_jω · [∂_j(Sω) − (∂_ju·∇)ω]⟩ − 2ν⟨|Δω|²⟩,
    R' = (B' − ν R P')/(νP),   R = B/(νP),   P > 0,
    ∫_a^b (B − νP) dt = Z(b)−Z(a),   E' = −2νZ.

For the pressure split, Δp = |ω|²/2−|S|² and the deviatoric Hessian
contribution has no fixed sign. Use the existing signed split, including
projection defects, rather than assigning a sign to pressure or dropping
viscous/transport terms in R'. One crossing of R=1 is not an invariant
entry condition. In particular P' can be negative, so a declining B alone
does not even imply a declining R.

## Resolution-independent target

The usual smooth enstrophy estimate Z' ≤ C ν⁻³ Z³ follows by interpolation
and Young and implies log(Z(t)/Z(0)) ≤ C ν⁻³ ∫_0^t Z² (if Z>0).
An a priori finite integral through a potential finite singular time is
therefore already a continuation criterion. The energy identity only yields
∫ Z ≤ E(0)/(2ν); multiplying by an unknown max Z is circular. A usable
conditional decomposition is: if certified entry occurs at t_e with
sup_{[0,t_e]} Z ≤ M(data,ν) and one proves R≤1 thereafter, then
∫ Z² ≤ M(data,ν) E(0)/(2ν). Proving that entry and the pre-entry cap (or
finding another a priori bound for ∫Z²) is OPEN. A heat-tail bootstrap is a
separate sufficient continuation mechanism; it is not equated with R≤1.

## Evidence classes

* **Exact:** smooth identities above, IRS22 and renewal receipts only after
  independent exact replay on their specified periodic datum.
* **Sampled:** prefix signed excess and ∫Z², crossings and reactivation,
  vorticity flatness before the final sampled nonpositive suffix, directional
  viscosity, pressure anisotropy, signed enstrophy transfer into fixed
  spectral bands, spatial/temporal refinement. Read warnings and paired FFT
  discrepancy; no finite grid is a continuum proof. The flatness is a
  sampled grid moment, not a certified quadrature.
* **Conditional only:** the terminal heat screen constructs a solenoidal
  rational reference from the DNS snapshot and tests its exact heat-tail
  residual with a hypothetical normalized H¹ input of 1/5000. It does not
  certify the distance from the true PDE trajectory to that reference.
  A separate exact run tests the same continuation machinery starting from
  rational initial data, carrying every certified jump.
* **Open:** resolution-independent ∫Z² bound from general data, pre-entry
  concentration exclusion, uniform invariant-entry mechanism, and ℝ³.
