# Active intermediate band: genuine shell-mass cumulative capacity

24 December 2026. **Exact log-square record bound for another portion of the active band, using actual high-pair enstrophy masses.** We keep the preceding complete-triad viscous debit and all previously closed sectors; no second piece of D is subtracted. This narrows the still-open strong intermediate band.

Use the same E, Z, D, P, H, M, L, A, J_r as in ACTIVE-BAND-NONLOCAL-VISCOUS-DEBIT.md. The previous new complete-triad sector P_T used |P_T|<=eta D (eta fixed small). Extract only new whole triads from the all-high strong assigned complement of P_touch, P_W and P_T, before the old receiving-channel split. The preceding bounds on the restricted receiving channels, heat-memory split and analytic tail remain valid for every smaller mask. Thus each term is assigned once.

## 1. Number of actual relevant max bands is logarithmic, with no numerical cutoff assumption

Let B_j=[k_j,2k_j) be dyadic max bands and B'_j=[k_j/2,2k_j] the neighboring high-pair annulus. Use actual z_j=||Lambda u_{B'_j}||^2; sum_j z_j<=C Z because the annuli have bounded overlap. The signed full-triad derivative identity and Fourier partner estimate in the preceding note gives, for any symmetric selection with smallest radius <=s in B_j,

 |P_j| <= C A_l(s) z_j,

where A_l(s)=int_{rho<=s}sum_sigma rho|hat u_sigma| is the actual lower spectral deformation. This is a bound after exact complete-triad symmetrization; no unbalanced receiving transport assumption.

Nonempty unabsorbed max bands must satisfy k_j <= C_eta M/nu^2 by the previous complete viscous debit. Every participating radius exceeds the actual old low-touch cutoff

 r0(t)=k0 (M/Z0)^(2/5)(E0/E)^(1/5)(1+L)^(2/5).

Since E<=E0, this is at least k0 exp(2L/5). Consequently the number N(t) of potentially relevant dyadic j is at most C(u0,nu,eta)(1+L). This is an analytical consequence of proven prior sectors, not a discretization, not a restriction on physical modes, and not an a priori assumption on a number of scales activated over time. N(t)=0 if the band is empty.

## 2. Two disjoint cumulative-capacity masks using actual z_j

For each remaining complete triad of max band j and minimum radius l, let a_j=A_l(l). At z_j=0 its production is zero. Otherwise classify as S1 when

 a_j z_j <= b_1 := M^2 + sqrt(M D/nu).

Among the remaining complete triads, classify as S2 when

 a_j sqrt(z_j) <= b_2 := sqrt(1+L) [ M^(3/2)+sqrt(D/nu) ].

Fixed reference units/constants can be inserted in these tests without changing the exponents or estimate. These are explicit instantaneous classifications, invariant under permutation of assigned wavevector/helicity triples. Because A_l is nondecreasing and continuous, the selected low radii for each j are contained in the corresponding cutoff, so the complete signed partner bound applies even if some of the triads in that cutoff have previously been removed. No equation is changed by the test.

For S1, |P_{S1,j}|<=C b_1, hence

 |P_S1|^2/M^3 <= C N(t)^2 [M + D/(nu M^2)].

For S2, |P_{S2,j}|<=C b_2 sqrt(z_j). Cauchy-Schwarz across the actual high bands, using their bounded overlap, gives

 sum_j sqrt(z_j) <= sqrt(N sum_j z_j) <= C sqrt(N M).

Therefore

 |P_S2|^2/M^3 <= C N(t)(1+L)[M+D/(nu M^2)].

We do not pay a physical D separately for every scale. The full sum is estimated first and the finite logarithmic band count and bounded overlap give one common bound. Both estimates hold with arbitrary signed histories or refeeding. They do not assume that any one selected band is permanently weak.

On A, M=Z. Thus with the already proved clocks int Z <=E0/nu and int D/M^2<=C(u0,nu),

 B_S(T)=int_A |P_S1+P_S2|^2/M^3 dt
       <= C(u0,nu,eta)(1+L(T))^2.

And by Cauchy-Schwarz on the entire record history,

 |int_A H(P_S1+P_S2)/M^3 dt|
     <= epsilon J_r + C_epsilon(u0,nu,eta)(1+L)^2.

This is the desired actual cumulative upper estimate for the newly selected sectors, even if they temporarily overcome viscosity. No instantaneous dominance premise or empirical coefficient. The exact record energy-price theorem additionally gives o(J_r) for their contribution along hypothetical infinitely many records.

## 3. Concrete physical meaning of these new masks and their complement

Recall the exact elementary estimates

 A_l(l)<=C min(sqrt(E_l) l^(5/2), sqrt(Z_l) l^(3/2), sqrt(D_l/nu) l^(1/2)).

This allows explicit sufficient portions of S1 (for example z_j^2 l <= c M or E_l z_j^2 l^5 <= c M^4), and S2 (for example z_j l <= c(1+L) or E_l z_j l^5 <= c(1+L) M^3). Similar sufficient estimates can use actual Z_l or D_l in place of their larger totals. The test itself uses actual collective strain and is at least as permissive as these elementary sufficient cases. It can remove very large individual helical coefficients if the two receiving high bands do not have enough jointly occupied enstrophy.

Any truly remaining complete assignment now fails ALL three new/previous absorption tests:
 A_l(l)>c eta nu k_j^2,
 A_l(l) z_j> M^2+sqrt(M D/nu),
 A_l(l) sqrt(z_j)>sqrt(1+L)(M^(3/2)+sqrt(D/nu)).

In particular, using the elementary bounds in reverse,

 z_j^2 l >= c M,          z_j l >= c(1+L),
 E_l z_j^2 l^5 >= c M^4,  E_l z_j l^5 >= c(1+L) M^3,

along with the earlier necessary low-sector palinstrophy D_l >= c_eta nu^3 k_j^4/l. These are simultaneous lower constraints on ACTUAL high-pair enstrophy occupation and lowest spectral strain; they are not independent additive physical costs and do not by themselves prove cumulative compensation. The remaining pure nonlinear contribution thus must have both strong low-sector deformation AND substantial high annular occupation. This is more restrictive than any individual triad-amplitude threshold, allowing nonlocal interactions, backscatter and phase reversals.

## 4. One exact residual and what remains

Partition full signed P in this order:
- previous P_touch,P_W;
- previous complete viscous debit P_T;
- newly selected whole P_S1,P_S2;
- previous selected receiving channels restricted to the complement of all those complete masks;
- initial-memory terms expanded within the remaining receiving mask, and pure nonlinear tail if needed;
- actual final strong receiving product P_active,new.

All previous closed bounds remain valid for these smaller relevant receiving submasks. Only eta D is allocated as an actual debit in the DIRECT formulation, once, to P_T. The new S1,S2 use the previously established integral clocks without subtracting any additional heat.

The exact record identity is therefore

 J_r=int_A (H/M^3)[ P_closed,new + P_T-eta D
                     + P_active,new-(1-eta)D ]dt

and the established estimates yield

 (1-epsilon) J_r <= C_epsilon(1+L^2)
      + int_A (H/M^3)[P_active,new-(1-eta)D]dt .

N upper bound and the exact sum prove uniformity in frequency and number of triggered episodes for the newly closed sectors. The final strongly occupied band satisfying the joint necessary constraints above remains the open term. The signed cubic Duhamel recharge action has been proved on one trajectory, but the missing conversion to this last integral has not been justified. No proof of global regularity, no claim of inevitable future braking. N384/Taylor-Green observations are separate numerical evidence and are not premises.
