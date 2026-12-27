# FULL 3D periodic cross-plane recharge: a closed weighted forcing sector

24 December 2026. **Exact a priori estimate on arbitrary smooth mean-zero periodic full 3D solutions, up to each smooth prefix; no planar invariance of the solution is assumed.** It extends the physical source picture in INVARIANT-PLANE-LIFETIME-BRAKE.md. It is not a global regularity proof or a claim on R³ spatial averaging.

## 1. Exact decomposition of genuine cross-plane forcing
Fix a primitive integer direction n and average over its closed periodic translation orbit (normalized circle average). On the flat quotient 2-torus, write bar u=average u=v+theta n_hat, with v planar, and w=u-bar u. The fluctuation is divergence-free and has zero orbit average. All fields are from the same full 3D solution. Averaging the actual NS equations and using div u=0:
    bar u_t+(bar u·grad)bar u+div_perp R=-grad_perp bar p+nu Delta_perp bar u,
    R=average(w⊗w).
Only perpendicular derivatives survive in div_perp R. Let R_pp be the planar block; planar v satisfies
    v_t+v·grad_perp v+div_perp R_pp=-grad_perp bar p+nu Delta_perp v.
Its scalar vorticity xi obeys
    xi_t+v·grad_perp xi=nu Delta_perp xi-curl_perp div_perp R_pp.
This is the actual feedback that was absent in the invariant-plane class. No arbitrary forcing is introduced. Its global fluctuation-energy source is also exact:
    (||w||²/2)' +nu||grad w||² = -integral w·S_bar_u w.
The opposite signed transfer appears in the mean energy; it need not have either sign.

## 2. Averaging yields an improved estimate for the actual Reynolds stress
Use normalized torus means and the quotient derivatives. Define F=(average |w|²)^(1/2), G=(average |grad_perp w|²)^(1/2). Cauchy along each orbit gives |R|<=F² and |grad_perp R|<=2 F G. The norm-valued derivative inequality |grad_perp F|<=(average |grad_perp w|²)^(1/2) holds weakly, by regularization at zeros, and likewise for G with second derivatives. On the fixed quotient torus use the nonhomogeneous 2D Ladyzhenskaya inequality. All the relevant w Fourier modes have nonzero orbit frequency, so the full-space Poincare controls the lower terms. Consequently
    ||F||_4² <= C_n ||w||_2 ||grad w||_2,
    ||G||_4² <= C_n ||grad w||_2 ||Delta w||_2.
The constants can depend on fixed lattice direction. Thus, by Holder,
    ||R||_2² <= C_n ||w||_2² ||grad w||_2²,
    ||grad_perp R||_2² <= C_n ||w||_2 ||grad w||_2² ||Delta w||_2
                         <= C_n E0^(1/2) Z (D/nu)^(1/2).
Here E=||u||²/2, Z=||omega||², D=nu||Delta u||², and projection to w commutes with spatial derivatives and contracts L². The zeroth-order stress already satisfies integral ||R||²<=C_n E0²/nu using energy alone. The extra derivative is the physically relevant planar enstrophy source.

## 3. Prove the required weighted supply clock directly
M=max_{s<=t} Z(s), rho=log(M/M0), a=M^(-4/3) Z^(-2/3). All nontrivial smooth prefixes have E,Z>0. The usual 3D enstrophy estimate (Holder/Gagliardo-Nirenberg then Young) gives
    Z' + D <= C_nu Z³.
No assumption of regularity to the unknown endpoint. Multiply by a. Define W0=3 M^(-4/3) Z^(1/3)>=0. Since a Z'=W0'+(4/3)rho' W0, and a Z³<=Z:
    W0' + (4/3)rho' W0 + aD <= C_nu Z.
This derives the weighted D clock from one full dissipation ledger. Do not separately count its integral as an additional independent reserve.

Now the averaged-gradient estimate, divided by M^(3/2), gives
    ||grad_perp R||²/M^(3/2)
      <= C_n E0^(1/2) nu^(-1/2) (aD)^(1/2) M^(-5/6) Z^(4/3)
      <= C_n E0^(1/2) nu^(-1/2) (aD)^(1/2) Z^(1/2).
The last step is precisely Z<=M. Hence its cumulative bound is finite from this explicit ledger and the energy budget. This is stronger than using M^-2 on the forcing.

## 4. A single combined nonnegative ledger with unused reserve
Let X=||xi||², Y=||grad_perp xi||² on the quotient. Dot the forced planar vorticity equation with xi. Advection integrates to zero; integrating the curl once and Young,
    X'+nu Y <= C/nu ||grad_perp R||².
No independent pressure source has been assigned. Define W_p=X/M^(3/2). Then
    W_p'+(3/2)rho' W_p+nu Y/M^(3/2)
      <= C_n E0^(1/2) nu^(-3/2) (aD)^(1/2) Z^(1/2).
For any fixed positive coefficient c_p (to match chosen physical units) and fixed 0<eta<1, multiply this by c_p and use Young with exactly eta aD. Adding the single W0 budget:
    (W0+c_p W_p)'
     +(4/3)rho' W0+(3 c_p/2)rho' W_p
     +(1-eta)aD+c_p nu Y/M^(3/2)
      <= C(n,nu,E0,c_p,eta) Z.
All storages and left dissipation/record terms are nonnegative. By the energy identity their cumulative upper bound depends only on initial stock, E0, viscosity, direction, and allocation fraction. In particular integral Y/M^(3/2) is bounded on every smooth prefix and a fraction of aD is retained. The cross-plane Reynolds source with one spatial derivative is fully paid at this record weight. No duration, monotonicity of actual energy transfer, or assumption on the number of recharge events is used. This is an alternative explicit joint ledger; any subsequent integration into other existing composites must reconcile the full viscous allocation, not count multiple estimates as independent dissipative reserves.

## 5. Scope and remaining obstacle
This closes a real averaged feedback component of the general periodic dynamics. It is stronger than simply observing that planar energy decays when w=0. But averaged planar vorticity control with M^(-3/2) does not bound the full local strain, unaveraged geometry, or the full J_plus record/positive source. R controls only the mean-plane feedback; the fluctuation equation and normal theta-gradient dynamics still carry uncontrolled comparable-scale interactions. In R³ a finite translational-orbit average is not available in this form, so do not transfer the theorem without a new proof. The actual high-source cumulative closure remains open and global regularity is not claimed.
