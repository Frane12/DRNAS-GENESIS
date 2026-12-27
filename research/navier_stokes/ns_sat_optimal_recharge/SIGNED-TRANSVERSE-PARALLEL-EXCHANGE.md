# YOYO — signed transverse/parallel exchange inside the adaptive critical stock

24 December 2026. **Exact signed identity on a smooth full unforced 3D solution, not a closed high-frequency bound.** Companion to ADAPTIVE-CRITICAL-COMPLEMENT.md. The purpose is to remove a real internal exchange algebraically before any estimate, not to assume its sign or spend the same viscous reserve twice.

Use full Z=||omega||², E=||u||²/2, M_p=max EZ, rho=log(M_p/M_p(0)), gamma=nu Z/E, N=M_p/E, ell=2nu² N/E. Both N and ell nondecreasing. All notations are in the same normalization. For nontrivial smooth solution E,Z>0. At an advancing product record N=Z and K=H-d0 with d0=nu Z²/(2E). Critical record action j_p is as in CRITICAL-PRODUCT-RECORDS.md.

## 1. Two actual pointwise stocks and one continuous companion
Let r=|omega|, g=u·omega, L=u×omega, chi=|L|²-ell r², eta=(|u|²-ell)r². Exactly eta=chi+g². Write B={chi>0}, C={eta>0}; B subset C. Define normalized nonnegative stocks
    S_B=N^-2 integral chi_+,
    S_C=N^-2 integral eta_+,
    S_parallel=S_C-S_B=N^-2 integral min(g²,eta_+) >=0.
The last expression is continuous across the B interface. In B it carries g²; in C\B it carries eta; it vanishes outside C. Thus it is not an independently specified field or a masked g² discontinuous at chi=0. In particular S_C>=S_B. For each fixed theta in [0,1] define
    S_theta=S_B+theta S_parallel=(1-theta)S_B+theta S_C.
The previously proved exact record estimate using the transverse square completion gives
    j_p <= Z S_B²/(16nu²) <= Z S_theta²/(16nu²).
Increasing theta makes the bound less geometrically selective; its purpose is to track the exact exchange, not establish a stronger static estimate.

## 2. Internal exchange: pressure and orientation are from the same field
Let T=D_t-nu Delta. Smooth incompressible NS yields
    Tg = omega·grad(e-p) -2nu sum_j partial_j u·partial_j omega, e=|u|²/2,
    T(g²) = 2g omega·grad(e-p) -4nu g sum_j partial_j u·partial_j omega
                   -2nu|grad g|².
Derivation: T u=-grad p, T omega=S_u omega, and u·S_u omega=omega·grad e since the antisymmetric part of grad u annihilates omega. This is the actual helicity density, not independently prescribed.

For r>0 put xi=omega/r, a_parallel=u·xi, v=u-a_parallel xi, alpha=xi·S_u xi. The pressure + strain terms of Tchi (excluding threshold motion and diffusion products) are
    C_chi = 2 alpha chi -2 r² v·(grad p + a_parallel S_u xi).
The corresponding terms for T(g²) are
    C_g = 2 alpha g² + 2 a_parallel r² v·S_u xi
                       -2 a_parallel r² xi·grad p.
Thus the transverse/parallel rotational exchange cancels exactly, before taking positive parts or absolute numbers:
    C_chi + C_g = 2 alpha eta -2r² u·grad p.
In the shared region B, the partially combined source is
    C_chi + theta C_g
      = 2alpha(chi+theta g²)
        -2r²[(v+theta a_parallel xi)·grad p
                           +(1-theta)a_parallel v·S_u xi].
Theta=1 cancels the entire tilt exchange, not the physical pressure. This is an identity of the complete nonlinear PDE, and pressure remains fixed by the Poisson equation. On C\B the chosen companion carries physical eta rather than g² alone. At nodal sets evaluate polynomial identities; do not divide by r.

## 3. Full total-amplitude source and exact diffusion
T eta = Q_eta - ell' r², where
    Q_eta = -2 r² u·grad p +2(|u|²-ell) omega·S_u omega
            -2nu r²|grad u|² -2nu(|u|²-ell)|grad omega|²
            -2nu grad(|u|²)·grad(r²).
This follows from the material heat product rule. Similarly Tchi=Q_chi-ell' r² where Q_chi is the actual full signed source in ADAPTIVE-CRITICAL-COMPLEMENT.md (called Q0 there). The equality Q_eta=Q_chi+T(g²) is exact, with all mixed gradient terms included. The two diagonal diffusion terms in Q_eta are nonpositive on C, but the last mixed term is signed; no selective cancellation assumed.

For smooth regular interfaces, convex truncation gives boundary diffusion defects B_chi=integral_(chi=0)|grad chi| and B_eta=integral_(eta=0)|grad eta|. In general they are nonnegative measures defined by smooth convex approximations. Since N'/N=rho'+gamma>=0 and ell'/ell=rho'+2gamma>=0, weighted addition of the two exact positive-part equations gives
    S_theta' +2(rho'+gamma)S_theta
       + nu/N²[(1-theta) B_chi + theta B_eta]
       + ell'/N²[(1-theta) integral_B r²+theta integral_C r²]
     = 1/N²[(1-theta) integral_B Q_chi+theta integral_C Q_eta].
There is no boundary source caused by discontinuously masked g²: S_parallel is continuous and this is a convex combination of two actual continuous positive-part balances. The boundary diffusion of S_parallel by itself is a DIFFERENCE of two measures and is not separately assumed negative. Only the displayed convex combination retains both favorable signs with correct weights.

On B, the RHS inner source is (Q_chi+theta T(g²)); on C\B it is theta Q_eta. This explicitly preserves the signed exchange and all pressure and mixed viscosity. At theta=1 the rotational source cancels completely but the extra total-amplitude region C\B must be paid. At theta=0 the earlier strictly geometric stock is recovered. If a time-dependent theta in [0,1] is chosen nonincreasing and absolutely continuous, the additional derivative term theta' S_parallel<=0 is favorable; no new positive gate source. Arbitrary increasing theta would require its corresponding recharge payment, not a free adaptation.

## 4. One joint critical-record storage and the exact remaining obstacle
Set F_theta=E S_theta²/(16nu³). Since E'=-nu Z and the j_p bound above,
    F_theta' + j_p <= E S_theta S_theta'/(8nu³).
Combining with the signed equation in section 3 gives one nonnegative composite ledger: original critical-record action, favorable normalization, convexly weighted boundary diffusion and cutoff sinks, plus the single joint RHS. No summing of the old transverse ledger, the new total-amplitude ledger and helicity as independent viscous budgets.

In particular, at theta=1 the source is just the total-energy-times-vorticity-amplitude law, and pure directional tilt no longer appears. Inside C two diagonal diffusion terms have known favorable signs; the pressure-work term -2r²u·grad p, signed pure stretching and the mixed amplitude-gradient term remain. Pressure work may be represented as -2div(pu r²)+2p u·grad(r²); a moving C-domain pressure flux would then be signed, not assumed zero. The choice theta trades orientation-exchange control for the additional C\B region. Neither option has yet controlled the full cumulative signed source. The result is a real signed cancellation and a continuous companion, not a new unproved bound advertised as a proof of regularity.

## 5. Next concrete evaluation target
In verified full N256 snapshots compare S_B,S_parallel and S_C at the SAME adaptive ell, not at the archived fixed lambda=1. Evaluate on B the paired rotational transfers ±2a_parallel r² v·S_u xi, pressure projections, and all mixed diffusion together, and separately the contribution on C\B. Use full Poisson pressure from the same velocity; no pressure-off dynamics. Test several fixed theta, preserving the identical total allocation, to identify whether geometric exchange cancels cumulatively and what source remains. No extrapolation from sparse temporal snapshots to an integral without adequate control.
