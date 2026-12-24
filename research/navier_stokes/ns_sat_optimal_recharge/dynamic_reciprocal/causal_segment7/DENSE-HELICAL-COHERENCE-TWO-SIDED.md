# Dense compatible partners: two-sided signed coherence and exact low-energy exchange

24 December 2026. **Additional cumulative closure within the densely occupied strong sector.** Retains every previous mask, the one direct viscous debit, the shared pair action and the pure nonlinear-memory decomposition. This result bounds genuinely dense but mutually canceling coherent groups, rather than demanding small individual amplitudes or few partners. The joint strongly coherent remainder is not declared solved.

Conventions: E=||u||_2^2/2, Z=||curl u||_2^2, D=nu||Delta u||_2^2, P=< -Delta u,b>, H=P-D=Z'/2, M=max Z, L=log(M/Z0), A={Z=M,H>0}, J_r=int_A H^2/M^3 dt. Work on one actual smooth finite-energy solenoidal R^3 solution, all Fourier projectors and helical assignments as in the direct record ledger. b is the full projected nonlinearity. The already proved joint tensor clock COUPLED-STRAIN-ENSTROPHY-PAIR-ACTION.md gives

 int_0^T M^-2 int dp dq (|p|^2+|q|^2)^2 |hat u(p)|^2 |hat u(q)|^2 dt <= C(u0,nu).

This is the single full pair heat-action bound (constant includes nu^-2), derived from the exact tensor equation with the signed cross cancellation. We use its positive integral to bound contributions; no further D is subtracted.

## 1. Exact complete helical low-energy transfer identity

For an unordered assigned triad a+b+c=0, let sigma_i=+/-1 and lambda_i=sigma_i |i|, normalized helical curl eigenvalues. The actual three complex modal coefficients U_i are solenoidal and in the indicated helicities. Let T_a,T_b,T_c denote the real kinetic-energy transfer to each receiving leg after BOTH partner orders are summed. In the rotational form b=Leray(u cross omega), these have the exact common scalar form (up to fixed Fourier normalization)

 T_a = F (lambda_c-lambda_b),
 T_b = F (lambda_a-lambda_c),
 T_c = F (lambda_b-lambda_a),
 F=Re[U_a dot (U_b cross U_c)].

Indeed the pair contribution U_b cross (lambda_c U_c)+U_c cross (lambda_b U_b) is (lambda_c-lambda_b) U_b cross U_c, and the receiving Leray projection vanishes against the solenoidal U_a. Cyclic permutations preserve the triple product. Thus sum T_i=0 and sum lambda_i T_i=0 exactly. The complete enstrophy-production channel is P_tri=sum lambda_i^2 T_i. Polynomial division WITHOUT any singular division by eigenvalue differences yields for EVERY assigned triad:

 P_tri=(lambda_a-lambda_b)(lambda_a-lambda_c) T_a.            (1)

This follows by subtracting (lambda_b+lambda_c) sum lambda_i T_i and adding lambda_b lambda_c sum T_i. It remains valid for equal eigenvalues or vanishing individual coefficients. Exact BigInt regression of the common-coefficient identities and (1) on 512 deterministic integer rows: 512 passed, 460 nonzero enstrophy coefficients, 38 rows with repeated eigenvalues. Algebra regression, not PDE evidence.

If a is the smallest radius, then for equal signs of the two larger helicities the multiplier in (1) is nonnegative, whereas for opposite high signs it is nonpositive. This is the exact two-way energy feedback: positive complete production with like high helicities transfers energy T_a toward the low mode, whereas with opposite high helicities it transfers energy away from that mode, apart from zero degeneracies. Such signed contributions may cancel in low energy yet reinforce production; an unweighted low-energy budget alone is not the desired record bound.

The actual receiving energy coefficient can also be expressed using projected advection. Each partner order is bounded by rho_a |U_a||U_b||U_c| since c dot U_b=-a dot U_b, and likewise for the other. Thus

 |T_a| <= C rho_a |U_a||U_b||U_c|.

Writing K_bc=rho_b^2+rho_c^2 and taking rho_a<=min(rho_b,rho_c), (1) gives

 P_tri = rho_a |U_a| K_bc |U_b||U_c| Gamma_L,

where Gamma_L is a real signed dimensionless coefficient with |Gamma_L|<=C because |(lambda_a-lambda_b)(lambda_a-lambda_c)|<=C K_bc. Use coefficient zero if any amplitude vanishes. The exact low-mode transfer sign and both high helicities remain in Gamma_L; terms with strong amplitudes and opposing energy fluxes are not separately absolutized.

## 2. First coherent extraction, by largest member

Let C be the actual remaining COMPLETE triad complement after previous low-touch, weak-effective, viscous-debit, shell-mass and conditional geometric-overlap complete masks, BEFORE the old receiving-mask split. Canonically order the radii rho_p<rho_q<rho_c; ties are Lebesgue null sets on R^3, or can be label-symmetrized. Include the same fixed factor of six as the symmetrized complete contraction. Thus every complete assigned triad belongs to one high group, and no partner is lost.

For fixed high c and its helicity, q=-p-c, let the signed grouped source and its actual paired heat density be

 B_H(c) = sum_(sigmap,sigmaq) int_{C,ordered} gamma(p,q,c) rho_p rho_q |U_p||U_q| dp,
 Q_H(c) = sum_(sigmap,sigmaq) int_{C,ordered} K_pq^2 |U_p|^2 |U_q|^2 dp,

where gamma is the exact real complete deformation coefficient of the former helical note (all six terms averaged, |gamma|<=1). Then the total production of these groups is C_F int rho_c |U_c| B_H(c) dc summed over c helicity. Constants absorb the complete-permutation normalization throughout.

Define the ACTUAL effective coherent overlap Theta_H(c)=|B_H(c)|^2/Q_H(c), with zero when Q_H=0. This quotient is **not the geometric volume**; it uses the signed sum across every compatible partner for a high member. Cauchy-Schwarz shows

 Theta_H(c) <= sum_(partners) int gamma^2 rho_p^2 rho_q^2/K_pq^2 dp
               <= previous geometrical overlap.

The actual ratio can be much smaller when dense groups cancel among their strong contributions. It is finite on a smooth prefix since the earlier max-band bound bounds the spectral domain. It is calculated after summing ALL partners, not after retaining only favorable signs.

Select ENTIRE high groups (not individual contributions within them) whenever Theta_H(c)<=V_H (1+L)^2 for fixed reference V_H>0. This creates a complete symmetric triad mask SH: assignment is by canonical max, invariant under relabeling. Denote the signed production of these whole groups by P_SH. Cauchy across the high modes gives

 |P_SH|^2 <= C Z int_selected |B_H(c)|^2 dc
           <= C Z V_H(1+L)^2 int Q_H(c) dc.

The last integral is bounded by a fixed multiplicity times the original global paired heat density int K_pq^2 |U(p)|^2|U(q)|^2 dp dq. The variable transform is linear of Jacobian 1. Thus on true records,

 int_A |P_SH|^2/M^3 dt <= C(u0,nu,V_H)(1+L(T))^2.

This closes genuinely dense high groups if their NET coherent contribution is small relative to actual partner heat action. It makes no sign assumptions for any separate triad.

## 3. Second coherent extraction, by smallest member and signed low-energy exchange

Remove SH before recalculating the next groups: a partial removal inside a previously summed group could destroy its cancellations. In the remaining complete complement canonically group by the smallest radius a (and helicity); b,c are the two higher partners, ordered once. Use (1), NOT a sum of independent bounds on strain and enstrophy. Set

 B_L(a) = sum_(sigmab,sigmac) int_{remaining,ordered} Gamma_L K_bc |U_b||U_c| db,
 Q_L(a) = sum_(sigmab,sigmac) int_{remaining,ordered} K_bc^2 |U_b|^2|U_c|^2 db,
 Theta_L(a)=|B_L(a)|^2/Q_L(a) (0 at Q_L=0).

The actual production is C_F int rho_a |U_a| B_L(a) da. This groups high-pair effects on the same low mode with the **actual sign reversal** between the like- and opposite-helicity high partners from (1). In physical terms it accounts simultaneously for feedback that returns energy to the lower mode and that draws energy from it; a recurrence in low energy alone is insufficient to know the net production.

Select all triads of each WHOLE low group when Theta_L(a)<=V_L (1+L)^2. This gives another complete symmetric sector SL disjoint from SH. Again Cauchy across low members and the actual partner action gives

 int_A |P_SL|^2/M^3 dt <= C(u0,nu,V_L)(1+L(T))^2.

No extra heat is subtracted: both bounds are consequences of the same finite positive pair action, with only fixed multiplicity constants. Combining the actual signed totals yields

 |int_A H(P_SH+P_SL)/M^3 dt| <= epsilon J_r+C_epsilon(1+L^2).

This is a new closeable sector even among geometrically dense groups with strong individual amplitudes, provided their signed aggregated coherence is small at the given member. It does NOT assert all groups meet one of these explicit tests.

## 4. Inherited signed group response is an exact joint Duhamel relation

For any group at a fixed member c (or a), freeze its selected partner set and wavevector/helicity labels while taking a time history. The unnormalized complex vector source before contracting with the receiving U is a fixed linear integral map L_c of the partner product G(p,q)=U_p tensor U_q; for the low-based form include the exact multiplier (lambda_a-lambda_b)(lambda_a-lambda_c) in the kernel. All geometry and pressure projection factors depend on fixed wavevectors and helicity projectors, not on time. Thus the exact joint partner equation gives

 Xi_c(t) = L_c[ exp(-nu K(t-s)) G(s) ]
               + int_s^t L_c[exp(-nu K(t-r)) (b_p tensor U_q+U_p tensor b_q)(r)] dr.

The production is the real contraction of Xi with the receiving mode. This separates the actual inherited partner coherence, its viscous response and newly generated full signed nonlinear source. For the instantaneous masks of sections 2 and 3 one may take the chosen set at t as the fixed set in this identity; earlier modes need not have been classified active then. No differentiation of changing strong masks or assumed constant phase is used. It is an exact dynamical representation, not a proof of a universal decay or bounded Theta.

## 5. Precise remaining obstruction and cumulative necessary condition for one fluid

Use the disjoint extraction order: P_touch, P_W, P_T, S1/S2, O, SH, SL, then previous selected receiving channels restricted to their complement, initial-memory terms and analytic tail within that remaining receiving sector. The earlier smaller-mask estimates remain valid. One eta D debit remains only in the direct ledger and the residual retains (1-eta)D.

In an alternative exact identity stop the partition after SL, so that the residual C' is made of the complete LOW groups failing Theta_L after high-group extraction. Later receiving/memory/tail closures are still valid but are not added a second time to this identity. In this alternative identity the earlier complete sectors satisfy cumulative epsilon J_r+C_epsilon(1+L^2) and P_T-eta D<=0 on A. Hence at hypothetical infinitely many dyadic records, where the established energy-price theorem gives J_r/(1+L)^2 -> infinity,

 int_A H P_C'/M^3 dt >= (1-o(1)) J_r,

and Cauchy-Schwarz implies int_A |P_C'|^2/M^3 dt >=(1-o(1)) J_r. But the exact summed low-group inequality without a threshold is

 |P_C'|^2/M^3 <= C/M^2 int Theta_L(a) Q_L(a) da,

with Theta_L and Q_L for these entire remaining low groups. Therefore a hypothetical singularity would require

 int_A M^-2 int Theta_L Q_L da dt / (1+L(T))^2 -> infinity

along its unbounded record sequence. The measure dmu=1_A M^-2 Q_L da dt has finite total mass by the full pair action. This lower condition says that a singular record history needs superquadratic accumulated SIGNED partner coherence on a finite joint physical-action measure, not merely a large unsigned geometric overlap, many nonzero interactions or an isolated strong episode. High-group tests were taken before low-group extraction; we do not claim their coherent ratios cannot change when entire low groups are removed.

This is a necessary statement and an additional exact bounded sector, not a universal bound on the remaining coherent density. The proven pair and cubic renewal actions do not yet bound this final weighted coherence on one trajectory or exclude concentration of coherence on small portions of its finite action measure. The original signed residual P_active-(1-eta)D remains open. The fixed-energy continuum stress example remains a required local control. No global regularity claim; no repeated numerical campaigns or heat expenditures.
