# Remaining active high-frequency record sector: complete effective helical triads

24 December 2026. **Exact partial continuum closure, not global regularity.** This extends UNIVERSAL-RECORD-TRIAD-SECTOR.md on the direct record ledger (not an additional subtraction from the causal gradient reserve). The new sector allows noncollinear, widely radially separated and arbitrarily high modes, without assuming local cascade or instantaneous viscous dominance.

## 1. Retain the previous ledger and its actual high-frequency remainder

Use the same E, Z, H=P-D, M, L, record set A, J_r and low radius r0. Set v=1_{|k|>r0}u. The previous P_touch is exactly P(u)-P(v), with all low-touching triads included together. On the full high part P(v) we now partition by complete signed helical triads first, THEN apply the previous receiving-channel mask on the other triads only. Its earlier convolution size estimate holds unchanged with this smaller mask; no overlapped triad or old reserve is counted twice.

Write v_sigma=Pi_sigma v, sigma=+,-, with the orthogonal helical projectors onto eigenvalues sigma |k| of i k cross; v_sigma is solenoidal and v_sigma(-k)=conj(v_sigma(k)) in Fourier variables. Any valid measurable choice at nonzero k gives the same projections. All high fields are classifications of the original full 3D solution, not modified equations.

For a+b+c=0 assign the helicities and write U_a=hat v_{sigma_a}(a), U_b, U_c likewise, with magnitudes A_i=|U_i|, radii rho_i=|i|, normalized complex vectors e_i=U_i/A_i when A_i>0. A zero coefficient gives zero triad production and can be assigned arbitrarily. Dot products in cubic Fourier contractions are bilinear, with reality enforced by the conjugate negative triad.

The exact signed integrand for P(v) can be written as

  real[ i (a dot b) (c dot U_b) (U_a dot U_c) ]

up to a fixed Fourier-normalization factor. This is the cubic deformation identity -integral partial_j v_i partial_j v_k partial_k v_i. To check for any complete triad mask, start instead from the full projected advection contribution

  real[ -i |a|^2 (c dot U_b)(U_a dot U_c) ].

The pressure projection drops from the global contraction only because a dot U_a=0. Pair receiver a with c at fixed advector b. Since (a+c) dot U_b=0, their average is exactly

  real[ -i/2 (|a|^2-|c|^2)(c dot U_b)(U_a dot U_c) ].

The two derivative-triple terms averaged in the same way give the identical expression because (a-c) dot b=-(|a|^2-|c|^2). This justifies the cancellation for EVERY mask invariant under permutations of the three wavevector/helicity pairs (and conjugation). It is not a deletion of transport from the equations.

Define the real effective coefficient gamma(a,b,c;sigmas,t) by

 gamma = Re[(i/6) sum_{permutations (x,y,z)}
              (x dot y)(z dot e_y)(e_x dot e_z)]/(rho_a rho_b rho_c).

Thus gamma is the exact sum of all six signed deformation contractions, normalized by the product of radii. It is symmetric under permutations of the assigned pairs, even under simultaneous conjugation/reversal, and |gamma|<=1 by the ordinary Cauchy bound for each term. The complete triad integrand of P(v) is gamma rho_a rho_b rho_c A_a A_b A_c. In particular phase, relative helical geometry and transport cancellation enter before any absolute value or modulus estimate. This includes the solenoidal pressure projection, not a purported independent pressure-force dissipation. We make no sign assumption on gamma.

## 2. Adaptive effective-amplitude subset of the all-high part

Let B_v=||Lambda^(3/2)v||_2^2. If v is zero there is nothing to bound. Otherwise, using the same actual total D=nu||Delta u||_2^2, take

 alpha(t)=kappa (1+L(t)) sqrt(M(t) D(t)/nu)/B_v(t),

where kappa>0 is a fixed reference constant. Cauchy-Schwarz B_v^2<=Z_v D_v/nu<=M D/nu shows alpha>=kappa(1+L). The ratio only enlarges the selected subset if the high fields carry less of the actual weighted moment.

Call a complete assigned helical triad W if

  |gamma| min_i [rho_i^3 A_i] <= alpha.

This symmetric classification includes all weak-helicity-input or receiver assignments, but ALSO large-amplitude assignments for which the full signed phase/geometric contraction is weak. The condition places no upper bound on the radii, no lower bound on angles and no restriction to equal shells. It is an instantaneous diagnostic partition of exact nonlinear terms; no derivative of a moving mask is taken. In particular we are not claiming W contains the full complement.

If the minimum is attained at a, then the absolute value of the *already combined* signed complete triad contribution obeys

  |gamma| rho_a rho_b rho_c A_a A_b A_c
      <= alpha rho_b rho_c A_b A_c / rho_a^2.

For the other two possibilities the same bound follows by permutation. Therefore exact symmetrization first gives

  |P_W| <= C alpha int int f(p) f(q) / |p+q|^2 dp dq,
  f(k)=sum_sigma |k| |hat v_sigma(k)|.

We need no HLS endpoint assumption. Indeed for nonnegative f, by weighted 2ab,

  2 f(p)f(q) <= f(p)^2 |p|^2/|q|^2 + f(q)^2 |q|^2/|p|^2.

Integration against the positive symmetric kernel |p+q|^-2 gives

  int int f(p)f(q)/|p+q|^2 dp dq
    <= int f(p)^2 |p|^2 [int |p+q|^-2 |q|^-2 dq] dp
    = C int |p| f(p)^2 dp <= C B_v.

The inner convolution is exactly C/|p| by scaling and rotation invariance: the singularities at q=0 and q=-p are locally integrable in three dimensions, and the tail is integrable like |q|^-4. Truncation/Tonelli justifies the nonnegative estimates. The last inequality uses (x+y)^2<=2(x^2+y^2) and orthogonality of helicities.

Consequently

  |P_W| <= C alpha B_v = C kappa (1+L) sqrt(M D/nu),
  |P_W|^2/M^3 <= C kappa^2/nu (1+L)^2 D/M^2.

This is an actual closed sector, not a monotonicity or future-reaction assumption. It covers arbitrarily many changes of triad signs and membership.

## 3. Weighted palinstrophy and entire-history record action

Recall the established finite weighted palinstrophy clock. For completeness its elementary derivation: the cubic derivative identity and standard three-dimensional Sobolev interpolation yield |P|<=C Z^(3/4)(D/nu)^(3/4)<=D/2+C nu^(-3)Z^3. Thus D<=-Z'+C nu^(-3) Z^3. Since M>=Z and M is nondecreasing,

  int_0^T D/M^2 dt <= 1/Z0 + C nu^(-3) int_0^T Z dt
                    <= 1/Z0 + C nu^(-4) E0.

Integration by parts in -int Z'/M^2 gives -[Z/M^2]+int Z (M^-2)'<=1/Z0. This is the actual full D, not a separate heat sink. The estimates are uniform on the smooth finite-energy H^1 prefixes; start with admissible nontrivial H^1 data, and justify Fourier contractions by Sobolev approximation on compact smooth H^m prefixes.

Set B_W= int_A |P_W|^2/M^3. Then

  B_W(T) <= C(u0,nu,kappa)(1+L(T))^2,
  |int_A H P_W/M^3| <= sqrt(J_r B_W)
                    <= epsilon J_r+B_W/(4 epsilon).

For any unbounded sequence of records approaching a hypothetical finite smoothness endpoint, dominated convergence on the finite measure (D/M^2)dt also gives B_W/(1+L)^2 ->0. In combination with the established superquadratic necessary condition for J_r, the entire new sector is o(J_r) on that hypothetical sequence. It cannot alone sustain a singularity.

## 4. No overlap, one signed record balance and one physical dissipation

Define P_S_notW by the previous low-output/remote-input receiving-channel mask restricted to the complement of W. For each receiving helicity apply exactly the same mask to the signed Fourier sums of all remaining input helicities. The pointwise convolution estimate previously proved is unchanged by restriction (at most fixed finite helical factors). In particular int_A |P_S_notW|^2/M^3 <= C int Z(1+L)^2 dt. No permutation symmetry needed for this receiving-channel bound, and no claim that that group alone conserves energy.

Define P_R to be the exact remaining receiving contributions: all three modes high, complete triad NOT W, and receiving channel not in the previous mask. Then

  P = P_touch + P_W + P_S_notW + P_R

exactly. In particular W intersecting the previously bounded mask has not been added twice: it is excluded from P_S_notW. This repartition also avoids making an invalid complete-triad transport cancellation on a subset of its receiving partners.

On the true record set,

  J_r = int_A H(P_touch+P_W+P_S_notW)/M^3
        + int_A H(P_R-D)/M^3.

Apply Cauchy-Schwarz once to the sum of the three closed terms followed by Young:

  |int_A H(P_touch+P_W+P_S_notW)/M^3|
       <= epsilon J_r + C_epsilon(u0,nu)(1+L)^2.

All prior energy/helicity/pressure identities remain valid; the single viscosity D remains exactly once in the complementary signed ledger. Using the established weighted D clock in an upper estimate does not introduce another negative term or spend the causal pressure-deformation reserve. The coefficients are independent of frequency cutoff, time to a possible singularity, and number of reactivations. No empirical coefficient.

In particular, on hypothetical unbounded dyadic records the remaining integral int_A H(P_R-D)/M^3 must supply (1+o(1))J_r. Its triads must be all-high, outside the previous selected receiving channels, AND satisfy

  |gamma| rho_i^3 A_i > alpha   for EACH assigned mode i.

This eliminates a broad additional sector of geometrically generic triads with weak effective helical feeding, not just special equal shells or near-collinear cases.

## 5. What is still open

The finite clocks do not show that the strong-effective complement P_R is cumulatively dominated by D. The lower bounds defining membership in this complement do not give a new universal upper bound, and in particular no delay/feedback sign has been derived there. Do not equate this narrowed necessary condition with a regularity proof. No Taylor–Green behavior is used as a premise; no simulation is needed for the algebraic estimate. The previously established dynamical/causal balance remains available for the genuine strong complement, subject to its original non-overlapping viscous allocations.

## 6. Supplemental exact arithmetic sign regression

A deterministic 256-triad Gaussian-free integer check (LCG seed 16237; a,b generated in [-9,9]^3, c=-a-b; each real transverse vector is wavevector-cross-integer-vector) verified the transport/deformation paired coefficient identity before multiplication by i. All 256 checks passed, 253 had a nonzero common paired coefficient. This checks signs of the algebra only, not the analytic bound independently and not a PDE regularity test.
