# Physics first — same pressure, two different geometric responses

Continuation of `PHYSICS_FIRST_GLOBAL_GRADIENT_GEOMETRY_EXCHANGE.md` at f59d2e84. This is a mechanism investigation, not a new regularity criterion. No new time integration, no new weighted budget.

## 1. Exact full dynamics

On a smooth, sufficiently decaying R³ state (or a periodic state) write A_ij=∂_j u_i, S=sym A, Ω=skew A, ω=curl u, B_ij=∂_j ω_i, J_ij=(∂_j S_ik)ω_k, H=∇²p and L=∂_t+u·∇−νΔ. All contractions are real Frobenius products.

LB=SB−BA+J, LS=−S²−Ω²−H, with −Δp=tr A².

Let M=BBᵀ, N_B=BᵀB, C=M−N_B and G=∫S:C. The previously established ∫B:J=0 is a **spatial integral**, not a local equation; the J term still alters future geometry. For any matrix D define

    C_B[D]=DBᵀ+BDᵀ−DᵀB−BᵀD.

Then

    LC=C_B[SB−BS] + C_B[−BΩ] + C_B[J]
       −2ν Σ_l [(∂_lB)(∂_lB)ᵀ−(∂_lB)ᵀ(∂_lB)].
    L(S:C)=(−S²−Ω²−H):C+S:LC−2νΣ_l ∂_lS:∂_lC.

The convective integral vanishes since div u=0. Thus the exact **unweighted** rate is

    G' = K_S + K_Ω + K_H + K_J + K_ν,
    K_S = ∫ [−S²:C + S:C_B[SB−BS]],
    K_Ω = ∫ [−Ω²:C + S:C_B[−BΩ]],
    K_H = −∫ H:C,
    K_J = ∫ S:C_B[J],
    K_ν = ν∫ [ΔS:C + S:C_B[ΔB]].

The last expression is the integrated form of the diffusion contributions; it is not asserted nonpositive. No artificial sign on K_S, K_Ω, K_H or K_J. In particular K_J need not vanish even though ∫B:J=0. Spatial redistribution can change the next state without making an instantaneous global contribution to gradient production.

For B=Σ s_l a_l b_lᵀ its local pressure term is

    −H:C = −Σ s_l² (a_lᵀHa_l − b_lᵀHb_l).

tr C=0, so only the deviatoric Hessian acts here. Compare with the ordinary vortex production F=∫ωᵀSω, whose full material derivative includes the different pressure contraction

    F' = ∫|Sω|² −∫ωᵀHω
         +ν∫[2Δω·Sω+ωᵀΔSω].

They are not two independent pressures. The first is a difference of pressure curvatures along the component and spatial-variation directions of B, while the second samples curvature along ω itself. The signs need not be inferred from each other.

## 2. Coupling to the actual global turn

With X=∫|ω|², Z=X/2, N=∫|B|², M_ω=∫|Δω|²:

    Z'= F−ν N,
    N'= 2(G−ν M_ω),
    (F/(νN))' = [F'−2ν(F/(νN))(G−νM_ω)]/(νN).

Thus the same pressure can accelerate production F through its ω contraction while depressing **the rate of growth of G**, which then feeds future N. It does not directly produce vorticity or supply net kinetic energy. A negative K_H is not by itself a negative G or N'. Similarly positive pressure contribution to F' does not mean F'>0. Neither is by itself a turn signal.

The turn F=νN is an equality, not a cause by itself; the rate equation above locates upstream channels. A complete forward/backward ordering of physical events would need all tensors on the same interval. The archived early Taylor scalar timeline shows relative F/(νN) crest at 1.44–1.4625, Z' crest at 1.665–1.6875, Z crest at 2.7225–2.745 (N32/N48). At the final crest F is still rising. However the available full Taylor fields for this particular archive are **only** t=0 and t=12. Do not assign early pressure-curvature timing from those endpoints.

## 3. Archived field test (NUMERICAL)

`analyze.py` rereads the same sixteen spectral snapshots from the previous geometry report (three shear controls, two Taylor controls, including duplicated initial states). No time integration. Inputs are periodic Galerkin trigonometric polynomials; the continuum vector field and pressure are evaluated at those saved states. The full Poisson pressure is reconstructed from tr A², not from a clipped stored pressure. The 4K+2 evaluation grid resolves the quadratic Fourier input and quartic integrated products. The direct full RHS is −Π(u·∇u)+νΔu; its independent G derivative is tested against the five-term identity. A separate projected RHS gives the instantaneous derivative of the native Galerkin system; this is reported, not conflated with the continuum evaluation. Spatial averages are used throughout.

- Maximum |G'_split−G'_full RHS| = 6.395e−14.
- Maximum RMS pressure trace residual = 3.813e−16.
- Full Hessian term K_H<0 on 16/16 stored rows (controls and duplicate initials included).
- Pressure contribution to F' is >0 while K_H<0 on 13/16 rows.
- K_J changes sign and is nonzero even though the earlier direct J integral is zero.
- Rotational term is initially positive and becomes negative in the sampled later shear/Taylor states.
- The late shear N32→N64 quantitative changes and nonzero native truncation corrections prohibit a claim of converged continuum values. Signs of the listed pressure effects agree across available resolution/time-step controls.

| state | t | K_S | K_Ω | K_H | K_J | K_ν | G' | pressure contribution to F' |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| shear64 initial | 0 | .527261 | .005594 | −.007304 | .243612 | ~0 | .769164 | −.000864 |
| shear64 record 1 | 2.071995 | 15.152076 | −6.644539 | −.421851 | −1.534690 | −.345017 | 6.205979 | .000954 |
| shear64 record 2 | 3.744810 | 212.681733 | −131.697467 | −6.774800 | −27.386659 | −12.817917 | 34.004890 | .010842 |
| shear64 terminal | 4 | 299.873997 | −188.288451 | −9.837326 | −38.866559 | −19.885275 | 42.996387 | .015730 |
| Taylor48 initial | 0 | 1.322266 | .099609 | −.421875 | −.140625 | ~0 | .859375 | .046875 |
| Taylor48 terminal | 12 | .134488 | −.012895 | −.029616 | .000183 | −.166797 | −.074638 | .000118 |

The two pressure columns have different physical dimensions; their magnitudes are not to be added or compared as an energy budget. The late shear total G' stays positive in spite of four negative channels, whereas in Taylor at t=12 the total is negative. At shear64 t=4 the full instantaneous G' is +42.9964 and native projected G' is +41.8532; the numerical continuum/Galerkin difference is retained. At Taylor48 t=12 these are −.074638 and −.074657.

## 4. Physical interpretation and next discriminator

**Exact:** global gradient production has a five-channel derivative. The pressure-curvature difference is directional, not a scalar damping law. The local heterogeneity term which cancels globally in the first gradient balance may reappear in the subsequent evolution of that balance without contradiction.

**Observed:** within the available snapshots the same pressure Hessian supports one production rate and opposes another. That provides a plausible causal route from redistribution to changing relative production/viscous cost, and explains why a single pressure amplitude or scalar sign cannot identify the next event.

**Open:** whether this dual role, rotational change or other channels provide reliable *leading* signals for a common class of turns. These snapshots cannot establish onset times. Use stored full fields on actual pre-turn intervals if available, then compare the same intervals with predeclared sign/crossing rules and false alarms; do not infer missing tensors from scalar traces. Do not require a fixed order on all trajectories. No global proof is claimed.
