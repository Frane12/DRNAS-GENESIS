# EXTREME RECORD — cancel the huge local mismatch and pressure commutator before bounding
24 December 2026. **Exact local identities; no global closure.** This is the same high residue and original mismatch from FINAL-SUPERQUADRATIC-CLOSURE.md. It does not invent an independent pressure or viscosity reserve.

## 1. Stable joint remainder
Use vector A=-Δu=curl omega, c=A-mu, m=Z/(2E), L=u×omega, g=c−L/(2ν). On the existing original transverse sector B={χ>0}, and shifted high sector B_a={χ_a>0} subset B, exact completion of the square yields
    ℐ_a = ∫_{B_a} (c·L−ν|c|²−ell_a r²/(4ν))
            −ν∫_{B\B_a}|g|² − d0(1−f_B).
Here r=|omega|, d0=νZ²/(2E), f_B=∫_B r²/Z. This equals ∫(χ_a)_+/(4ν)−D_B^mis−d0(1−f_B) without subtracting two numerically huge L² terms. On advancing product records h <= [ℐ_a/Z²]_+. It is the SAME mismatch, not a second payment. The huge Lamb square can now be canceled identically at the density level and before differentiating.

For T=D_t−νΔ,
    T c = ∇Δp − A·∇u + 2∑_j ∂_j u·∇∂_j u − m' u + m∇p,
    T L = −∇p×omega + u×S omega − 2ν∑_j ∂_j u×∂_j omega,
    T(r²)=2 omega·S omega−2ν|∇omega|².
Thus
    T(c·L−ν|c|²−ell_a r²/(4ν))
      = (L−2νc)·T c + c·T L
        − 2ν∑_j ∂_j c·∂_j L +2ν²|∇c|²
        − ell_a T(r²)/(4ν) −ell_a' r²/(4ν).
The L² derivative and its |∇L|² diffusion cancel identically; the remaining mixed derivative and positive c-gradient terms have NOT been claimed favorable. On B\B_a keep T(−ν|g|²)=−2ν g·Tg+2ν²|∇g|². The same time evolution of d0(1−f_B) and N^{-2} remains.

Moving boundaries: for a regular moving region U with outward normal n, velocity of boundary v_b, incompressible u, ∂t∫_U F = ∫_U T F +ν∫_∂U ∂_n F+∫_∂U F(v_b−u)·n. Apply separately to B_a and B\B_a. Their signed density values coincide at the shared boundary χ_a=0, so the two material crossing fluxes CANCEL exactly. The diffusion jump there is ν ∂_nχ_a/(4ν)=−|∇χ_a|/4 with n outward from B_a. This is a genuine favorable internal-interface diffusion; it is the same positive-part boundary term, not new viscosity. At original B boundary, keep both the flux of −ν|g|² and derivative of d0(1−f_B). Nonregular level sets are handled through convex gate approximation; no sign assigned to original B boundary. All normalization and cutoff motion remain explicit.

## 2. Pressure cancellation: no material third-pressure derivative or inverse E in the interior
Set v=L−2νc and f=Δp+mp. The pressure part of the preceding *coupled* T expression is
    P_joint = v·∇f − c·(∇p×omega).
Use div c=0, div L=r²−u·A, curl c=−Δomega−m omega. Then pointwise
    P_joint = div[f v − p(omega×c)]
             − Δp(r²−u·A) + p(|A|² + omega·Δomega).
All interior m p terms cancel EXACTLY. Pressure and all coupled fields derive from the same u. This identity is valid without a lower bound for E on each smooth prefix; m remains inside the signed divergence, not a separately bounded source.

For a smooth weight ζ, integrate once:
    ∫ ζ P_joint = ∫ ζ[-Δp(r²−u·A)+p(|A|²+omega·Δomega)]
                 − ∫ ∇ζ·[f v−p(omega×c)] .
For ζ=indicator of a smooth region U, the last expression means the boundary flux ∫_∂U [f v−p(omega×c)]·n. It need not vanish. This form avoids the second derivative of the moving gate.

Further write |A|²+omega·Δomega = Δr²/2−∂_i∂_j(omega_i omega_j), using div omega=0. On U the exact pressure interior after two integrations by parts is
    ∫_U [Δp(u·A−r²/2)−omega·Hess(p) omega]
with extra boundary
    ∫_∂U [ (p ∂_n r²−r²∂_n p)/2
             −p n_i ∂_j(omega_i omega_j)
             +∂_i p n_j omega_i omega_j ].
Keep this in addition to the first divergence flux. On an entire periodic or sufficiently decaying full domain all these integrated boundary terms vanish, but NOT on the physical gate. Let e=|u|²/2, div L=Δ(p+e). Then the interior is equivalently
    −(Δp)² − Δp Δe + (r²/2)Δp − omega·Hess(p) omega.
The pressure Poisson square is a negative algebraic component, NOT an independent energy dissipation reserve. The mixed pressure-energy term may have either sign and must accompany it; the trace/Hessian terms and all gate terms remain. Completing this square alone only gives a positive (Δe)²/4, which is not bounded by the initial kinetic energy. We make no such absorption claim. The Poisson relation Δp=−∂_i u_j∂_j u_i is imposed throughout.

## 3. Replay: initial exact Fourier rank3 field, same modes
Use archived smooth-gate/smooth-gate-initial-modes.json (ν=67/116700). Replay pressure-cancellation-replay.js. At n=16,24,32 collocation, the native raw coupled pressure integral is −43888, identical to the once integrated and Hessian forms to <4e−10 absolute. The unmasked pieces are negative pressure square −57584, mixed Bernoulli term −39152, and trace/Hessian +52848; they sum −43888. This is one actual initial field, not evidence that these signs persist. A smooth nonconstant weight ζ=1+0.2 cos(x+y+z) provides an independent test of the retained gate flux: weighted raw ≈−44743.57693, weighted interior ≈−43361.95556, mandatory weighted flux ≈−1381.62137. Omitting that flux would fail the identity. All values use normalized periodic volume; the replay is floating-point evaluation, not a sharp gate continuum certificate.

The separately measured accepted t=.10 low-half state verifies the stable expansion for the original mismatch plus shifted gate: previously the individually huge terms differ by only a few thousandths after normalization. Stable expansion and direct square agree (see companion rank3 archive). The initial negative whole-domain pressure term does not imply pressure suppression during the active stage; the positive production there is retained.

## 4. Remaining obligation
The pressure high-derivative and m-dependent interior work are now eliminated from the exact joint Lamb/mismatch sector, and the large square cancels locally. Mixed signed deformation/diffusion and the actual moving original-sector flux are not bounded cumulatively by this identity alone. No circular use of H or assumed delayed cancellation, no double spending and no global regularity claim. The same extreme action ledger remains the target.
