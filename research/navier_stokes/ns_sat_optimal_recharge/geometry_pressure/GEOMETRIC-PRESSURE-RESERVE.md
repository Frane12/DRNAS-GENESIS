# Coupled geometric pressure reserve: exact exchanges and unresolved material source
24 December 2026. **Exact local/material identities on smooth prefixes; finite numerical audits only.** This does not claim global regularity. Existing 212 exact algebraic tests and all signed sector bounds remain unchanged.

## 1. Full moving vorticity frame
Let \(A=\nabla u=S+\Omega\), \(g=|\omega|^2\), \(\xi=\omega/\sqrt g\) where g>0, \(Q=I-\xi\xi^T\), \(\alpha=\xi^T S\xi\), \(s=Q S\xi\), \(T=QSQ+\alpha Q/2\) (trace-free symmetric tangent-plane strain). This T is distinct from the nonlinear heat commutator in the b-storage note. Let \(K=\nabla^2 p\), \(K^0=K-\operatorname{tr}K I/3\), \(p_\parallel=\xi^T K^0\xi\), \(p_\perp=QK^0\xi\), \(C_\omega=\nu Q\Delta\omega/\sqrt g\) and \(V_\alpha=\nu\xi^T\Delta S\xi+2s\cdot C_\omega\). These fields come from the SAME velocity and pressure, not independently prescribed tensors. Material derivative D_t=∂t+u·∇. From the full unforced equations,

    D_t g = 2 α g + 2ν ω·Δω,
    D_t ξ = s + C_ω,
    D_t S = −S²−Ω²−K+νΔS,
    tr K = −|S|²+g/2,       |S|²=3α²/2+2|s|²+|T|².

Using Ωξ=0 and the pressure trace gives EXACTLY

    D_t α = −α²/2 + (5/3)|s|² + |T|²/3 − g/6 − p_parallel + V_alpha,
    (1/2)D_t |s|² = −2α|s|² − s·p_perp
                      + s·[νΔS ξ + (S−αI) C_ω].

Choose a minimally rotating orthonormal tangent frame with angular velocity induced by D_t ξ. In that frame the tracefree tangential strain evolves as

    D_frame T = α T −3(ss^T)^0 − (QK^0Q)^0
                  + ν(QΔS Q)^0 − (s C_ω^T+C_ω s^T)^0,

where ^0 now means tracefree on the tangent plane. This follows by the frame commutator [S,K_frame]; the 2-D tangential tracefree square T² has zero tracefree part. Hence positive axial stretching damps the pure transverse s component but can increase the tangential T component. In particular no positive constant coefficient on |T|² automatically cancels the positive α|T|² term pointwise. Pressure, deformation, and viscosity must be evolved together; no sign declared for generic configurations.

## 2. Exact nonnegative geometric-pressure stock with derived coefficients
Use local density

    r0 = α²/2 + (5/12)|s|² + g/12 ≥ 0.

The coefficients are forced by cancelling (5/3)α|s|² against −(4)(5/12)α|s|², and −αg/6 against (2)(1/12)αg. These are exact physical internal exchanges, not normalizer effects or fitted coefficients. Thus

    D_t r0 = −α³/2 + α|T|²/3 − α p_parallel − (5/6) s·p_perp + V_r,
    V_r = α V_alpha +(5/6)s·[νΔS ξ+(S−αI)C_ω] + (ν/6)ω·Δω.

Now D_t p_parallel=ξ^T(D_t K^0)ξ+2(s+C_ω)·p_perp. Add the uniquely matched cross pressure orientation coefficient 5/12. To keep the density nonnegative even for negative p_parallel, take any δ>0 and

    r_δ = r0 + (5/12)[p_parallel + sqrt(|K^0|²+δ²)] ≥ 0,
    D_t r_δ = −α³/2 + α|T|²/3 − α p_parallel
               + (5/12)[ξ^T(D_t K^0)ξ + K^0:D_t K^0/sqrt(|K^0|²+δ²)]
               + V_r + (5/6)C_ω·p_perp.

The real tangential anisotropic-pressure exchange cancels BEFORE estimation. The material pressure term and the axial anisotropic term are retained. The norm is a positive completion, not a pressure sink. In particular there is no sign assumption on the new material term.

For ω zeros, choose a fixed smooth cutoff χ_ε(g) vanishing for g≤ε and equal to one for g≥2ε, and define the raw integrated stock S_raw=∫χ_ε r_δ. On smooth decaying or periodic prefixes dS_raw/dt=∫χ_ε D_t r_δ + ∫χ_ε'(g)r_δ D_t g. No omitted cutoff flux. On R³ smooth rapidly decaying prefixes fixed ε makes the integral finite without assuming a global pressure L¹ bound. Neither ε→0 nor δ→0 uniform bound is claimed. The exact diagnostic normalization R=S_raw/Z² yields

    R' = S_raw'/Z² − 4H R/Z,
    (J_+ + R)' = H_+²/Z³ + S_raw'/Z² − 4H R/Z.

The last term is a normalization term, NOT physical dissipation. Dimensional constants can be fixed in the chosen nondimensional variables; the coefficient on R above is not a fitted Lyapunov claim. We have no uniform bound of this derivative by C Z. In fact the numerical candidate added with unit coefficient can have positive residual at strong growth (below). No cyclic argument or claim a renamed open integral is solved.

## 3. Full material pressure evolution, with nonlocality intact
Let q_p=tr A² and T_p=∇²(−Δ)^{-1} (zero mean on torus). Then K=T_p q_p, and

    D_t q_p = −2 tr A³ − 2 S:K + 2ν tr(A ΔA),
    D_t K = T_p D_t q_p + [u·∇,T_p] q_p.

Take tracefree part for D_t K^0. The pressure commutator is exact and nonlocal, not a new independent pressure. Alternatively compute p_t from −Δp_t=2 tr(A ∇w), w=u_t, then D_t K=Hess p_t+u·∇K; this is the independent route in the code. These material terms are the precise remaining source in the raw stock. Vorticity concentration evolution and changing plane strain appear explicitly. The exact local algebra cannot establish universal cumulative dissipation of that source. E.g. a local trace-consistent algebraic jet with α=1, s=0, T=diag(2,−2), K^0=0, viscous terms zero has D_t r0=13/6>0. This is a local algebraic obstruction, not a full-space dynamical counterexample (pressure is nonlocal).

Weighting the local stock by g to try to align it with enstrophy production changes the cubic term: even choosing coefficients to cancel rotations and transverse exchange (5/6 on |s|², 1/24 on g in r), D_t(g r) contains +g α³/2. It is not permissible to reuse the unweighted negative cubic as an enstrophy-weighted sink. This is a specific remaining obstacle for the record-action target.

## 4. Connection to actual helical source and coupled storage
For an orthogonal helicity decomposition, define nonlinear input channels b_{++},b_{--},b_{+-},b_0 (mean interactions included), summing to b=ℙ(u×ω). Full w, not just that channel's tangent, drives each channel. As the Fourier helicity projectors commute with curl and Laplacian, each channel obeys

    b_i' = N_i'[u] b + νΔ b_i − 2ν T_i

with the corresponding bilinear heat commutator T_i. The exact production derivative portion is

    P'_{N,i}=⟨∇b,∇b_i⟩+⟨a,N'[u] b_i⟩.

Pair with b rather than its own channel: ⟨b,b_i'⟩/ν contains −⟨∇b,∇b_i⟩, cancelling that SAME signed cross-gradient contribution. Sum channels to recover precisely the previous W_b′/ν and reciprocal storage ledger; no separate diagonal dissipations added. More explicitly Gram G_ij=⟨b_i,b_j⟩, the cross exchange ⟨b_j,b_i'⟩−⟨b_i,b_j'⟩ is antisymmetric and sums to zero over all i,j, whereas the symmetric part is (G_ij)'/2. G is positive semidefinite, but its off-diagonal entries and their derivatives can have either sign. Keep all of them. This is an exact way to integrate the coupled helical internal exchange over arbitrarily many cycles; the material pressure remainder in section 3 and the generic active HF signed source are NOT thereby bounded. The local new stock and b-storage ledger are not independent physical budgets that may be summed to count viscous loss twice.

## 5. Numerical tests (band-limited reconstructed fields; not full evolved trajectory errors)
`geom_pressure_reserve.py` independently computes pressure, its material derivative, full projected tangent, direct frame derivatives and reduced formula, including χ' cutoff and normalized derivative. Grid>6K makes the primitive cubic pressure source alias-free; ξ, sqrt and χ are nonpolynomial and their integration is ordinary sampled quadrature (not a certified bound). Use fixed ε,δ chosen per family purely as diagnostic cutoff values; no optimised coefficient. N192 final MAC field is separately validated by `native.py`, and H<0 there. Filtering too aggressively changes that sign (at K20 and K31 positive H); those diagnostic fields retain only 16.62%/39.73% of full projected D. Do not treat them as realistic endpoint of the original flow. K20 same-field n128/n160 gives raw S_raw′ +.03437 and +.03344, while normalized derivative is negative; this is an explicit normalization effect, not a measured physical brake. At K31/n192, raw S_raw′ +.01743 and normalized derivative positive.

Matched seed1601 scene5, ν=.02, N96/N128 user Git archives near each own peak at steps 137/412: reconstructed K20 retains >99.58% of D; raw reserve slope −.13510768 / −.13542903, only ~.24% apart. In the 96 field axial cubic, plane strain, axial anisotropic pressure, material pressure, viscosity, viscous-pressure orientation respectively −.12967335,+.46061282,+.11835513,+.12695905,−.67116437,−.04070411 plus cutoff +.00050716. Thus here the actual viscous reaction exceeds the remaining production, despite several positive material contributions. Later fields k180/k542 have raw slopes −.45799241/−.45541350, but normalized slopes positive due to falling Z: normalization may also HIDE physical emptying. These are matched configurations with different mesh/dt, not a formal continuum error certificate.

N160 same seed/scene but ν=.004 (NOT a spatial refinement of ν=.02): active step574 K20 raw slope +2.52842 while normalized slope −.01182; late final raw slope −.48563 and normalized positive. Retained D only ~60%, so these are filtered trajectories' snapshots, not full-field signs. Extreme reciprocal N96 end t=.038368, K20 retains 99.9433% of D; raw slope +3827.0963 (plane strain +2478.7531, material pressure +1647.7888, axial cubic −613.0299, viscosity −.000100598). Normalized slope −.00210294, but J_+'=.02832831 and sum POSITIVE .02622538. This is direct evidence against confusing the normalized drop with the actual raw reserve or assuming that this candidate plus J decreases. It does NOT disprove an upper bound C Z depending on initial data. A finite sample cannot establish that constant through all reactivations. The latest extreme trajectory had not reached physical turnover before its tail gate; further spatial refinement is a different numerical task.

All explicit pointwise algebra identities passed 64 additional exact rational tensor cases (64/64), with pressure trace, tangent frame, viscous placeholders and material orientation carried, but no claim arbitrary test jets are dynamically realizable. Total static algebraic checks 212+64=276; finite-field numerical residuals are separate. No cumulative global regularity proof.

Additional independent perturbed-TG scene4, ν=.01, N96 fields k1114/1405 (user Git release): K20 retains ~97.98%/98.05% of D. Raw candidate slope +.02208009 near peak and −.02404840 at late field, whereas normalized slope remains positive on both (+.00885715/+ .04295258). Thus the raw reserve can genuinely start emptying without the normalized stock decreasing. This is separate from the nominal TG ν=.001 archive and confirms no universally monotone normalized candidate.
