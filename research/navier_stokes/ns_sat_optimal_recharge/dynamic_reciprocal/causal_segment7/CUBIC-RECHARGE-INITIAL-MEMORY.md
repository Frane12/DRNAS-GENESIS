# Exact strong remainder: close initial heat memory and charge full cubic nonlinear refeeding

24 December 2026. **Two actual continuum estimates on one solution.** Extends the former minimal-effective-amplitude action to the full cubic product, even when both partners strengthen while the minimum barely changes. The remaining direct record action is not declared closed.

Conventions: E=||u||_2^2/2, Z=||curl u||_2^2, D=nu||Delta u||_2^2, H=P-D=Z'/2, M=max Z, L=log(M/Z0), g=M^-3, A={Z=M,H>0}, J_r=int_A g H^2. Work on smooth prefixes with admissible nontrivial initial data and enough Sobolev regularity (H^m, m>9/2, is sufficient for the initial-memory estimate; Clay smooth rapidly decaying data meet it). For rougher finite-energy data already smooth at a positive time, apply the same construction from that time with its initial field. No finite spectral cutoff is used and no positive energy lower bound is assumed.

## 1. Exact Duhamel split, with one full projected nonlinear source

 h(t)=exp(nu t Delta)u0,    w(t)=u(t)-h(t),
 w_t+nu Lambda^2 w=b=Leray(u cross omega), w(0)=0.

This is an identity of the actual fluid, not a split into independent fluids or suppression of interactions. In Fourier variables solenoidality gives b=-Leray div(u tensor u), hence

 |hat b(k,s)| <= C |k| E(s).

Consequently the nonlinear memory has a pointwise amplitude envelope, valid for every nonzero k and all later or earlier choices of time anchor:

 |k| |hat w(k,t)| <= C |k|^2 int_0^t exp(-nu|k|^2(t-s)) E(s) ds <= A0=C E0/nu.

The exact Duhamel recurrence from a later s includes the decayed previous w(k,s) plus the SAME full source on [s,t]; no renewed forcing is imposed. The exponential kernel is the actual viscous multiplier, including positive or negative incoming projected source. Only its magnitude is used for the envelope, not to assert an actual sign. The result requires no pointwise amplitude hypothesis on hat u0.

The joint fractional action for w follows by squaring its exact forced equation:

 ||Lambda^(1/2)w_t||^2 + nu^2||Lambda^(5/2)w||^2
       + nu d||Lambda^(3/2)w||^2/dt = ||Lambda^(1/2)b||^2.

Multiply by g, integrate, use w(0)=0 and g'<=0. The previously established absolute forcing bound int g||Lambda^(1/2)b||^2<=C(u0,nu) gives

 A_w(T)=int_0^T g[||Lambda^(1/2)w_t||^2+nu^2||Lambda^(5/2)w||^2]dt <= C,
 nu g(T)||Lambda^(3/2)w(T)||^2 + nu int(-g')||Lambda^(3/2)w||^2 dt <= C.

These are views of the SAME full nonlinear forcing and weighted clocks, not additional physical dissipations to subtract from D.

## 2. Close the initial-memory terms INSIDE the actual previous strong remainder

Use precisely the P_R left by ACTIVE-HELICAL-TRIAD-EFFECTIVE-AMPLITUDE.md: all high, assigned helical triad not W (not weak effective amplitude), receiver not in the earlier receiving mask. Keep this mask from the actual original u FIXED as an instantaneous classification; do not reclassify h or w. For every receiving contribution expand the three factors linearly as u=h+w, with the original high projection and the original helicity assignment. Let P_R,h collect the seven terms with at least one h factor, P_R,w the pure w term. This is the identity P_R=P_R,h+P_R,w, including partial receiving masks. No prior sector is counted again.

The absolute projected receiving coefficient for a+b+c=0 has norm bound C rho_a^3, since a dot U_a=0 and c dot U_b=-a dot U_b (the advector is solenoidal). Consider any term with one heat factor at label j among the three. If j is one of the two largest radii, triangle inequality gives rho_a^3<=8 rho_j^3. If j is the smallest radius, the other two radii are comparable, and rho_a^3<=C (rho_i rho_l)^(3/2). In the first region Young/Cauchy on the two partner amplitudes gives an entire bound by

 C ||rho^3 hat h||_1 (||u||_2+||h||_2)^2.

In the second region it gives

 C ||hat h||_1 (||Lambda^(3/2)u||_2+||Lambda^(3/2)h||_2)^2.

All these estimates remain true with ARBITRARY receiving and triad masks and the exact finite helicity sums. They do not use complete-triad cancellations incorrectly on partial receiving partners. The Fourier L1 norms of h with the indicated weights are uniformly bounded by the initial H^m norm via Cauchy-Schwarz (m>9/2); the heat H^(3/2) norm is nonincreasing. Thus, writing X=||Lambda^(3/2)u||^2, obtain

 |P_R,h| <= C(u0)(1+X).

For record times M=Z, X^2<=Z D/nu, so

 B_h(T)=int_A g |P_R,h|^2 dt
       <= C(u0,nu) int_A [D/M^2 + M^-3]dt
       <= C(u0,nu).

Here int_A M^-3 <= Z0^-4 int Z; the other finite clock is the established weighted palinstrophy. Thus

 |int_A g H P_R,h| <= sqrt(J_r B_h) <= epsilon J_r + C_epsilon(u0,nu).

This actually closes a new part of the ORIGINAL unbounded strong sector with a UNIFORM (no logarithmic factor needed) bound. All preceding P_closed remain as proved. The only remaining signed production in the direct record balance is P_R,w-D, with the original D appearing once.

In particular, at hypothetical infinitely many records the initial-memory terms cannot sustain the superquadratic record action; it must originate in the ongoing nonlinear memory of the same solution. The assertion is not that h is zero after a finite time.

## 3. Full signed cubic state: both partners included, not merely the minimum

For any given triad a+b+c=0, assign helicities, take its FULL unmasked nonlinear-memory Fourier vectors V_i=hat w_sigma(i), and set rho_i=|i|, r_i=rho_i^3 |V_i|, K=sum rho_i^2, and W=(rho_a^2 rho_b^2 rho_c^2)^-1. From section 1,

 r_i <= A0 rho_i^2.

Use a real trilinear form F_i on the vectors rho_j^3 V_j. For the complete signed triad take the exactly symmetrized deformation contraction of the previous note (operator norm <=1 after normalizing by rho_a rho_b rho_c), so its contribution to P(w) is C_F W F. For each individual ordered receiving channel a;b,c use its actual real projected coefficient

 p_(a;b,c)=Re[-i rho_a^2 (c dot V_b)(V_a dot V_c)].

It has |coefficient| <=rho_a^2 min(rho_a,rho_c). Relative to rho_a rho_b rho_c this is at most rho_a/rho_b. Let chi=max(1,rho_a/rho_b) for the individual receiver; chi=1 for the complete symmetrized triad. Then define exactly F= p_(a;b,c)/(W chi) for the receiver, or its complete signed counterpart for the full triad. In either case it is a fixed real trilinear form on rho_i^3 V_i of norm <=1; no unit-vector derivatives or phase denominators are needed, and all signs are retained.

Define z=F/K^2. This time z includes the FULL cubic product, NOT just the minimum effective factor. Since product of the other two r_j r_l <= A0^2 rho_j^2 rho_l^2 <= A0^2 K^2, multilinearity gives

 |z| <= A0^2 r_i  for EACH i,
 |z_t| <= A0^2 sum_i rho_i^3 |dV_i/dt|.

This includes either partner becoming much larger while the minimum remains fixed. No comparability of amplitudes is assumed, and the bound remains valid across zero modes. The coefficients in F and K are fixed functions of the three wavevectors and helicity labels, not fitted to data.

## 4. Full cubic history action and explicit endpoint price

Use the same partner kernel identities as SINGLE-TRAJECTORY-HELICAL-RECHARGE-ACTION.md: int W over partners = C rho_i^-3; int W/K over partners <=C rho_i^-5. Then

 int dTri (W/K) |z_t|^2 <= C A0^4 ||Lambda^(1/2) w_t||^2,
 int dTri W K |z|^2 <= C A0^4 ||Lambda^(5/2) w||^2.

Proof: square the preceding derivative sum and use the W/K partner integral. For the second K |z|^2<=A0^4 sum_i rho_i^8 |V_i|^2, then use the W partner integral. The same argument applies to the complete symmetric signed coefficient and to each individual raw receiver with its exact chi. Finite sums over receivers/helicities cost only a fixed constant.

Combining with the one A_w clock,

 Q_cub(T)=int_0^T g int dTri W [|z_t|^2/K+nu^2 K |z|^2]dt <= C(u0,nu).

No mask derivative is inserted: this action is on full unmasked paths; restrict attention to actual strong episodes afterwards. The actual residual mask can change arbitrarily. Because the individual ordered receiving action is also controlled, partial receiving partners in P_R,w are not silently canceled.

For ANY disjoint intervals [s_j,t_j] per triad and ordered receiver (different triads/receivers may overlap), summing and integrating the exact endpoint price of the previous note gives

 sum_j g(t_j) W nu [
   (z(s_j)^2+z(t_j)^2)coth(nu K tau_j)
      -2 z(s_j)z(t_j)csch(nu K tau_j)
 ] <= the corresponding total action, after dTri integration.

Alternatively the inverse-duration cost is

 g(t_j) W |Delta z|^2/(K tau_j).

For a receiving coefficient p with actual fixed wavevectors, Delta z=Delta p/(W chi K^2). Thus this price directly charges the actual signed cubic change even if the minimal helical amplitude does not recover or change. It also charges phase sign reversal and sustained occupation. No assumption of diluting future reactivations. The normalized joint positive and negative stocks nu g int W(z_+)^2 and nu g int W((-z)_+)^2 have finite raw variation by 2nu |z z_t| <= |z_t|^2/K + nu^2 K |z|^2, and the normalization term with g' is bounded by the w^(3/2) clock. These are positive bookkeeping functionals of the exact signed cubic path, not separate physical energy reservoirs.

## 5. A further exact sufficient receiving-sector estimate with the cubic action

For clarity about what this action does and does not buy, the actual residual nonlinear receiving production is

 P_R,w = C_F int_(actual residual) W chi K^2 z dTri

with the sector chosen by the original full u. For any explicitly selected subregion S(t) of that residual let
 V_S(t)=int_S W chi^2 K^3 dTri. This is a geometric weighted triad volume, not an energy loss. Then the entirely signed coefficient satisfies

 |P_S,w|^2 <= C V_S(t) int_S W K z^2 dTri.

Thus every subregion with V_S(t)<=C(1+L(t))^2 has int_A g |P_S,w|^2 <= C(1+L(T))^2 by the one Q_cub action. This is an actual sufficient sparse-partner-volume sector, not a claim that the full residual obeys the volume bound. No assumed angular locality or monotonic decay is used. It demonstrates exactly how the new cubic control can feed the direct record estimate in the part with controlled weighted receiving volume.

## 6. Honest remainder

We retain the exact record identity

 J_r = int_A g H [P_closed + P_R,h + P_R,w - D] dt.

The first two groups have the required epsilon J_r+C_epsilon(1+L^2) bound (P_R,h even with constant). The cubic history action (and finite partner-renewal cost) of the last nonlinear term is now uniform along one solution, not just for a succession of different initial conditions. But the reconstruction of actual cubic production contains the frequency/partner factor chi K^2. In general its weighted receiving volume has not been bounded, and one must still control the signed cumulative cubic excess of that genuine remaining sector. Neither Q_cub alone nor its finite positive/negative stocks is J_r. The complete triad positive stress example remains consistent with every estimate here. No proof of global regularity, no claim of inevitable future instantaneous braking, and no expenditure of the earlier independent causal reserves.
