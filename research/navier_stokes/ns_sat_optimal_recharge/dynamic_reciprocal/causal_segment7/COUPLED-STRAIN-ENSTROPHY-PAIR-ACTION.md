# Coupled strain/enstrophy: signed two-partner dynamics and cumulative overlap closure

24 December 2026. **Exact jointly coupled action and new logarithmic-square record-bound sector on R^3.** Unlike an isolated bound on the two partners, the equation below carries their joint state, signed nonlinear source interference and physical viscosity. It applies to one solution across any number of reactivations. The open strongly occupied residual after all proved masks is not declared closed.

Conventions: E=||u||_2^2/2, Z=||curl u||_2^2, D=nu||Delta u||_2^2, H=P-D=Z'/2, M=max Z, L=log(M/Z0), A={Z=M,H>0}, J_r=int_A H^2/M^3 dt. Full equation u_t+nu Lambda^2 u=b=Leray(u cross omega)=-Leray div(u tensor u). All prior direct-record masks, the one eta D viscous debit, the weighted palinstrophy and tangent clocks, and the cubic recharge proof remain valid. Work with nontrivial admissible smooth finite-energy H^1-continuation prefixes, with required higher initial regularity as in the previous direct masks. No future regularity or lower bound on E.

## 1. Exact paired low/high balances, not separate sign guesses

For fixed lower-frequency projector L_0 and higher band projector H_0 (even under reversal, with full helical resolution allowed), denote E_L, Z_L, E_H, Z_H as their actual kinetic energies/enstrophies, and T_L=<u_L,b_L>, T_H=<u_H,b_H>, P_H=< -Delta u_H,b_H>, D_H=nu||Delta u_H||^2. Then

 E_L'=T_L-nu Z_L,       Z_H'=2(P_H-D_H).

For the actual lower Fourier deformation A_L=int_L sum_sigma rho |U_sigma|, its signed balance is

 A_L' = F_L - nu C_L,
 F_L=int_L sum_sigma rho Re(conj(U_sigma) dot b_sigma)/|U_sigma|,
 C_L=int_L sum_sigma rho^3 |U_sigma|.

Use the zero-amplitude subgradient a.e. (on the zero set derivative of the absolute value is zero a.e.) and finite-mode/absolute-continuity approximation. Consequently the nonnegative joint stock satisfies the exact product identity

 (A_L^2 Z_H)' + 2nu A_L C_L Z_H + 2 A_L^2 D_H
       = 2 A_L Z_H F_L + 2 A_L^2 P_H.

The right side is the actual signed shared source, not a prescribed independent forcing. Positive or negative low deformation response and high production both occur. This scalar identity alone does NOT bound its right side. The next exact tensor equation captures joint temporal change without dividing by small amplitudes.

## 2. Full tensorized equation: actual partner state and signed interference

Let U(p)=hat u(p), B(p)=hat b(p), G(p,q)=U(p) tensor U(q), K(p,q)=|p|^2+|q|^2. Treat G as the observed product of two Fourier coefficients of the SAME solution, not an additional PDE with independent fields. Then exactly

 G_t + nu K G = F,
 F=B(p) tensor U(q)+U(p) tensor B(q).

The Duhamel relation over any past interval [s,t] is

 G(t)=exp(-nu K(t-s))G(s)+int_s^t exp(-nu K(t-r))F(r)dr.

This gives what is actually inherited from the preceding episode (both amplitudes and complex orientations), and includes both parts of the low/high feedback through their original projected nonlinear b.

In the Hilbert space of the two wavevectors, square the equation:

 ||G_t||^2 + nu^2||K G||^2 + nu d||K^(1/2)G||^2/dt = ||F||^2.    (1)

For any pair of fixed even spectral windows L_0,H_0,

 ||F_LH||^2 = ||b_L||^2||u_H||^2 + ||u_L||^2||b_H||^2
               +2 Re(<b_L,u_L><u_H,b_H>).

Here the cross term is exactly 2 T_L T_H for real solenoidal windows. In particular actual opposite-direction transfers oppose the squared source; same-direction transfers reinforce it. For a full fixed partition into modal/shell/helical windows, summing over ALL ordered pairs cross-cancels exactly:

 2(sum_L T_L)(sum_H T_H)=2< b,u>^2=0.

This is the actual nonlinear kinetic-energy cancellation. Independently taking absolute values of the interference across the windows would destroy it. In particular no pressure work has been lost, since b is full Leray nonlinearity. The exact global identity is

 ||F||^2=2 ||u||^2 ||b||^2 +2 |<b,u>|^2 =4 E ||b||^2.

The paired positive viscous term also has a genuine joint contribution. For any fixed windows,

 ||K G_LH||^2=||Delta u_L||^2||u_H||^2
                +2 Z_L Z_H +||u_L||^2||Delta u_H||^2,
 ||K^(1/2)G_LH||^2=Z_L||u_H||^2+||u_L||^2 Z_H.

Thus simultaneous gradient/enstrophy occupation increases the pair action's positive viscous response, including the actual cross product 2Z_L Z_H. This is bookkeeping in the joint state, not a second physical dissipation. Window motion is not differentiated; exact identities are at fixed windows or full Fourier space. Adaptive masks later only select actual products from this full history.

## 3. Uniform full-history pair action from the same existing finite clock

Let g2=M^-2. Previously from the full NS energy and weighted palinstrophy clocks,

 int_0^T g2 ||b||^2 dt <= C(u0,nu).

Multiply (1) by g2 and integrate, using its nonpositive time derivative and the exact joint cross cancellation. One obtains

 Q_pair(T)=int_0^T g2 [||G_t||^2+nu^2||K G||^2]dt <= C(u0,nu),
 nu g2(T)||K^(1/2)G(T)||^2 + nu int(-g2')||K^(1/2)G||^2 dt <= C.

Initial ||K^(1/2)G(0)||^2=2||u0||^2 Z0 is finite. The same inequalities hold after summing all helical assignments with fixed orthogonal projectors in both wavevectors. Thus no uncontrolled number of repetitions of a mode or scale is charged separately. This is a new joint representation of a previously finite clock, not a new independent physical energy budget.

For each pair of fixed frequencies and arbitrary disjoint renewal intervals [s_j,t_j] per pair, the exact endpoint minimum of the unweighted positive quadratic action is

 nu K [ (||G(s_j)||^2+||G(t_j)||^2)coth(nu K tau_j)
          -2 Re<G(s_j),G(t_j)> csch(nu K tau_j) ],
 tau_j=t_j-s_j.

As in the scalar recharge note, prove by writing G as the hyperbolic-interpolating minimizer plus a zero-endpoint path and integrating the cross term by parts. Multiply this lower bound by g2(t_j), sum the intervals, and integrate all pairs; it is bounded by the SAME Q_pair. This retains orientation and amplitude change of the joint pair and charges the inverse-duration cost as well as residence, even if one partner does not change and the other does. No assumption of later weakening, no arbitrary duplicate control of kinetic dissipation.

## 4. Close additional actual strong intermediate triads by their conditional partner overlap

Previous direct record masks close low-touching triads, weak effective complete helical triads, complete viscous debit P_T, and the two complete shell-mass subsets S1,S2. They are all symmetric in the assigned wavevector/helicity triples. Let C be the remaining complete all-high strong assigned complement BEFORE the old receiving-channel split. At each time it is contained within the proved active max bands k_j<=C_eta M/nu^2. We now extract an additional complete mask from C, keeping all receiving partners. The previously selected receiving-channel bound is valid on every smaller remaining receiving mask; the same is true of the initial heat-memory and analytic-tail estimates. Hence the new extraction does not overlap old sectors.

For a prescribed high member c and helicity sigma_c define its actual conditional compatible lower-partner volume

 V(c,sigma_c,t) = sum_{sigma_p,sigma_q} int_{p in R^3}
       1_C(p,q,c; sigma_p,sigma_q,sigma_c,t)
       1_{|p|<=min(|q|,|c|)}
       (|p|^2 |q|^2) / (|p|^2+|q|^2)^2 dp,
 q=-p-c.

Only the actual unclosed helical assignments count, including their strong-amplitude and shell-mass constraints. This measure is finite at a smooth prefix by the already proved spectral max-band restriction. It is not a guessed local cascade or a production-sign approximation. A high member c has at most two orientations with the other high partner, and the definition counts all compatible low partners, not a single interaction. For comparable high partners the kernel is of order |p|^2/|c|^2; in particular real sparse angular or radial partner support can make V small even when each individual partner amplitude is strong.

Choose the additional COMPLETE triad sector O by the symmetric test: there exists a minimum-radius member p and a choice of one of the other (high) members c with

 V(c,sigma_c,t) <= V_0 (1+L(t))^2.

Use a fixed reference V_0>0. This test preserves all six signed permutation contractions; it can include arbitrarily large amplifications in the individual permitted modes. A membership change is not interpreted as physical damping.

After the exact complete-triad transport cancellation, the signed production is bounded by the cubic derivative product rho_p rho_q rho_c |U_p||U_q||U_c|. Sum over the finitely many admissible label orientations (union bound on the nonnegative majorant AFTER exact signed summation), and apply Cauchy-Schwarz in p,q:

 |P_O|^2 <= C [
    sum_sigmas int dp dq K(p,q)^2 |U_p|^2 |U_q|^2
 ] [
    sum_sigmas int_{allowed} dp dq
       (rho_p^2 rho_q^2/K(p,q)^2) rho_c^2 |U_c|^2
 ].

The first factor is bounded by the SAME coupled heat-pair norm ||K G||^2 (finite multiplicity for the label orientations). For the second, change variables to c=-p-q at fixed p (unit Jacobian); the conditional volume bound gives

 second factor <= C V_0(1+L)^2 Z.

Therefore on the actual record set,

 |P_O|^2/M^3 <= C V_0(1+L)^2 ||K G||^2/M^2.

Integrate the jointly coupled positive heat action using section 3:

 B_O(T)=int_A |P_O|^2/M^3 dt <= C(u0,nu,V_0)(1+L(T))^2.

Hence

 |int_A H P_O/M^3 dt| <= epsilon J_r+C_epsilon(1+L^2).

This is a new direct cumulative closure, not just a condition on an isolated low or high mass. It prices actual joint occupation of the two partners using the full tensor evolution, AND uses the actual compatible third-partner measure to prevent multiplying the price by an uncontrolled number of nonlinear interactions. It does not impose a numerical frequency limit, a count of reactivations, or any individual band monotonicity.

## 5. Exact narrowed residual and honest boundary

Use the disjoint complete extraction order: P_touch, P_W, P_T, S1/S2, then P_O; the older receiving-channel selection is restricted to their complement; within that exact remainder separate heat-initial-memory and analytic tail as previously proved. No old closed contribution is counted again. Keep the one eta D direct debit for P_T and the whole remaining (1-eta)D in the genuine residual. The resulting signed inequality remains

 (1-epsilon) J_r <= C_epsilon(1+L^2)
      + int_A (H/M^3)[P_active,new-(1-eta)D] dt.

A remaining triad now must fail the conditional volume test for BOTH high-member choices, in addition to the prior necessary simultaneous strong low deformation, high partner enstrophy, low-sector palinstrophy, and effective helical-amplitude conditions. Thus a possible singular-driving sector would need a densely compatible collective source rather than just a few very strong individual triads. This is a rigorous narrowing, not evidence that such a sector can realize infinitely many doubling records.

The pair action is uniform on every finite smooth prefix independent of frequency resolution, number of reactivations, and overlap of concurrent partner episodes. It is not an estimate of the full conditional compatible volume of the residual: none of the established clocks proves that all high members satisfy the volume threshold, or supplies enough cancellations in the densely occupied remainder. The final strong signed integral is still open. The actual N384 numerical path is not a premise and the earlier fixed-energy short strong-episode counterexample remains valid. No global regularity claim.
