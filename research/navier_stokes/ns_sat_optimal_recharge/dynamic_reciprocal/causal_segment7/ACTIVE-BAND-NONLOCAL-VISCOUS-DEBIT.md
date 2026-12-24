# Active intermediate band: complete nonlocal triads and a single direct viscous debit

24 December 2026. **Exact additional sector closure on R^3.** This is a new allocation in the DIRECT record-action ledger, not the separate causal pressure/strain storage ledger. It removes weak collective advectors and strongly separated radial partners even when their individual effective helical amplitudes were large. The truly active remaining band is still open; the known strong initial-time stress family remains valid.

## 1. Same exact record ledger, with the original dissipation still unallocated

Use E=||u||_2^2/2, Z=||curl u||_2^2, D=nu||Delta u||_2^2, P=< -Delta u,b>, H=P-D=Z'/2 and the same M=max Z, L=log(M/Z0), A={Z=M,H>0}, J_r=int_A H^2/M^3 dt.

Previous direct bounds:
- low-touching complete triads P_touch;
- weak effective assigned helical COMPLETE triads P_W;
- previous selected receiving channels in the complement (low output and very remote inputs);
- all heat-initial-memory terms in the actual strong remainder;
- extreme absolute spectral tail of the pure nonlinear remainder.

Each is bounded in the record ledger by arbitrarily small epsilon J_r+C_epsilon(1+L^2). None required subtracting a piece of D in this direct ledger. The other causal tensor/pressure ledger is a separate representation and may not be added as independent heat.

We now choose additional WHOLE triads from the all-high, strong assigned complement of the first two masks, BEFORE applying the old receiving-channel split. This order restores exact signed transport cancellation across all receiving partners in the new sector. All previously selected receiving terms will be restricted to the complement of the new mask; the previous bound holds for every such smaller mask. Hence no overlap.

## 2. Actual collective strain and adaptive viscous acceptance test

At each time define the nonnegative Fourier deformation amplitude f(k)=sum_sigma |k| |hat u_sigma(k)| using the complete orthogonal helical decomposition of the actual solution. Write

 A_l(s)=int_{|k|<=s} f(k) dk.

This is an instantaneous norm majorant of deformation, not a physical energy or a hypothetical sign-restricted flow. It is finite and continuous on finite radii. Denote by E_s,Z_s,D_s the actual cumulative kinetic energy, enstrophy and viscous palinstrophy restricted to |k|<=s. Elementary Fourier Cauchy-Schwarz, with at most a fixed factor for two helicities, gives

 A_l(s) <= C min( sqrt(E_s) s^(5/2), sqrt(Z_s) s^(3/2),
                        sqrt(D_s/nu) s^(1/2) ).                (1)

Now take an arbitrary small chosen fraction 0<eta<1 of the original direct D. For each dyadic maximum band B_j=[k_j,2k_j), k_j=2^j times a fixed reference inverse length, let l=min_i rho_i where rho_i=|i| are radii of a+b+c=0. Select a whole assigned helical triad T exactly when all of the following hold:
- it belongs to the all-high strong COMPLETE sector left after P_touch and P_W;
- its maximum radius lies in B_j;
- A_l(l) <= c eta nu k_j^2, with a universal small c chosen below.

Equivalently define the largest admissible low radius in [0,2k_j] by this cumulative Fourier strain threshold. In particular selection includes even very strong individual amplitudes if the combined set of possible lower-scale advectors has sufficiently bounded strain relative to the actual high viscous spatial rate. No assumption of smallness for the full solution.

## 3. Exact whole-triad sum absorbs into eta D for the entire trajectory

For a complete assigned helical triad mask invariant under permutations of the three wavevector/helicity pairs, the global pressure-projected advection contribution is exactly the derivative-triple contraction, by the pairwise transport identity already proved. Thus a bound on the signed sum of the newly selected whole triads T_j is obtained using the product of the three deformation amplitudes f at their respective wavevectors. This would not be justified on a lone receiving term; the whole selection is essential.

The two largest radii of any triad with maximum in B_j are in the annulus B'_j=[k_j/2,2k_j]. The third has radius at most the adaptive admissible low radius s_j. This covers all permutations (ties harmless). Put Z_{B'_j}=int_{B'_j} |k|^2|hat u|^2. Then convolution Cauchy-Schwarz in the two high partners gives

 |P_{T_j}| <= C A_l(s_j) Z_{B'_j}
             <= C c eta nu k_j^2 Z_{B'_j}.

For each fixed receiving/advecting pairing the bound uses int f_high(q)f_high(-p-q)dq <= ||f_high||_2^2 <= 2 Z_{B'_j}. The finite number of permutations is included in C. The actual signed sum and pressure projection have been taken before the absolute estimate. No assumption about direction of energy cascade or future sign.

Because k_j^2<=4|k|^2 on B'_j and these enlarged annuli overlap only a fixed finite number of times,

 sum_j nu k_j^2 Z_{B'_j} <= C D.

Choose c so that all fixed constants are included. Thus, with NO dependence on number of active dyadic bands or any cutoffs,

 |P_T| <= sum_j |P_{T_j}| <= eta D.                           (2)

The sum is absolutely controlled by the original D on each smooth time, and approximation by finite mode/radial partitions passes to R^3 by convergence. No time derivatives of masks have been used; time-dependent membership is merely classification of the original production. There is no moving-band flux omitted from a differentiated stock.

On record A, H>=0; therefore

 int_A (H/M^3)(P_T-eta D) dt <= 0

for the ENTIRE history, including arbitrary sign changes or renewed stronger feeding. This is an actual closed sector. It is not a claim that H<=0, nor that the fluid must turn over.

## 4. Explicit nonlocal and high-frequency closures and necessary active-band cost

Using (1), a guaranteed sufficient range for admission for each max k_j is

 l <= min(2k_j, max[ (c' eta nu k_j^2/sqrt(E))^(2/5),
                       (c' eta nu k_j^2/sqrt(Z))^(2/3) ]),

with c' small and the positive denominator conventions (zero velocity implies zero production). The actual A_l test can include much more, because it uses the real spectrum and not total energy alone. The E condition closes all sufficiently radially separated strong triads, with low extent growing like k_j^(4/5) at fixed energy, even far above the old low-touch cutoff. The same test allows comparable triads when actual strain occupation is small.

Moreover, at k_j >= C_eta M/nu^2, (1) with s<=2k_j and Z<=M guarantees A_l(s)<=c eta nu k_j^2 for EVERY possible smallest radius. Thus ALL complete remaining triads at those absolute high bands are absorbed by the same eta D, improving the preceding independent analytic tail (M(1+L)) threshold to order M in this direct debit. The earlier uniform analytic-tail bound remains true and is not rerun or separately added.

For a genuine unabsorbed triad the strict reverse of the test implies, from (1),

 E_l >= c_eta nu^2 k_j^4/l^5,
 Z_l >= c_eta nu^2 k_j^4/l^3,
 D_l >= c_eta nu^3 k_j^4/l.

These are simultaneous necessary conditions on the ACTUAL low-spectral state of the same field (the three different bounds may use the same physical energy and are not additive costs). In particular D_l>=c_eta nu^3 k_j^3 since l<=2k_j. Large active high bands must have substantial lower-sector strain/palinstrophy; mere existence of Fourier interactions is insufficient. Near k_j~M/nu^2, finite Z<=M enforces smallest radii comparable to the maximum scale up to fixed constants. This is a rigorous narrowing of the physical mechanism, not a proof of spectral locality of all flows.

The established int D/M^2 clock also gives, for the highest unabsorbed band k_active on any nonempty active time, int k_active^3/M^2 dt <= C(u0,nu,eta). This is a history constraint on active-band occupancy, not a new independent drain or the target J_r bound. When the remaining set is empty set k_active=0.

## 5. Preserve every previous sector through non-overlapping repartition

The exact algebraic partition of original P is now:
1. P_touch and P_W unchanged;
2. P_T (complete newly selected strong all-high triads);
3. previous selected receiving channels restricted to NOT P_T (their absolute convolution bound is unchanged);
4. on the remaining original receiving channels, expand h+w as previously and bound the initial-memory terms; that proof holds for every receiving submask, hence also for this restricted complement;
5. the pure w tail of the remaining channels (same analytic bound, if needed), and the actual remaining band P_active.

All groups are disjoint in this order; in particular a receiving member of P_T is not also counted as a previously selected channel. No evolution of a masked field has been introduced. Earlier exact cancellations remain preserved in the full production and the pressure projection is retained.

Let P_closed,new denote groups 1,3,4 and the closed remainder tail. Then

 J_r = int_A (H/M^3) [
     P_closed,new + (P_T-eta D) + P_active -(1-eta)D
     ] dt,

exactly. With (2),

 (1-epsilon) J_r <= C_epsilon(1+L^2)
      + int_A (H/M^3)[P_active-(1-eta)D] dt.

The eta D is subtracted ONCE in this direct representation; at least (1-eta) remains. Do not separately spend the previous pressure-gradient causal allocations on the same ledger without an explicit common reconciliation. Earlier P_closed bounds use established finite clocks but make no additional subtraction of D.

## 6. Open boundary

The remaining P_active contains strong pure nonlinear-memory receiving contributions at genuinely active intermediate scales, whose complete triads fail A_l(l)<=c eta nu k_j^2. They satisfy the explicit energy/enstrophy/palinstrophy necessary conditions above and lie below order M. The single-trajectory joint cubic recharging action still applies, but its conversion to the desired upper bound on this remaining signed integral has not been completed. In particular high-band occupation constrained by finite weighted palinstrophy is not yet a proof of cumulative dominance of viscosity. The short fixed-energy continuum stress family remains a counterexample to universal immediate braking, consistent with (2) because its strong feeding lies outside the accepted sectors. No global regularity claim.
