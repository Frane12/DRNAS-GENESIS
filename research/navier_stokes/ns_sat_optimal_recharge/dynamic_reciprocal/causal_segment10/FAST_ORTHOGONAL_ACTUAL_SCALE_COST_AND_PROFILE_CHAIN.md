# Fast orthogonal sector: actual scale inequalities, one-history profile matching, and terminal energy branch
28 Dec 2026. **PROVED necessary inequalities for true R^3 NS stages, conditional exclusion of one fast U*=0 sector, conditional profile-chain obstruction; GLOBAL REGULARITY OPEN.** CORE independently attacked the scale inference and checked the adjacent-stage and energy-tail exponents. No new simulation; no additional dissipation account, 3/4 D3 and J_E/A unchanged. Codex's local A8/lower-bound documents are not assumed as verified premises.

## 1. Actual stage and full Leray estimate (no extra scale hypotheses)
Use the fixed receiver B of RECORD_DOUBLING_CAUSAL_FRESH_BAND_NECESSITY.md and the exact e,I,delta,Theta,q,P of 3e834f7. Let a,b be adjacent first passages, Delta=b-a, M=Z(a), Z(b)=2M, Z<=2M throughout. Write
  Eclock=int_a^b Z dt, Amax=sup_[a,b] ||Lu||^2,
  lambda_e=||Le||^2/||grad e||^2, I=||grad e||^2/M >= kappa^2>0,
  P=M delta Theta, 0<Theta<=4, 0<delta<1.
Eclock is time-integrated enstrophy, NOT the kinetic mass of the regenerated e. No assumed positive lower bound on U or Z and no assumption on internal returns.

For the actual normalized spectral probability dmu(lambda)=lambda |ehat(k)|^2 dk/(MI), lambda=|k|^2, one has
  delta=int (1-exp(-2nu lambda Delta)) dmu(lambda).
Jensen yields delta<=1-exp(-2nu lambda_e Delta)<=2nu lambda_e Delta. Also ||Le||<=||Lu(b)||+||Lu(a)||<=2sqrt(Amax), since the receiving projection and heat commute with L and contract its L^2 norm. Consequently
  lambda_e Delta >= -(1/(2nu)) log(1-P/(4M)),
  lambda_e <= 4 Amax/(kappa^2 M),
  Amax Delta >= kappa^2 P/(32nu).
The exact first inequality follows from P/(4M)<=delta and concavity of 1-exp(-x). It is a LOWER condition on the time-frequency product, not an upper bound on full palinstrophy. If the bin B is truncated at b_j=4 Abar(2M)/M=O(M^2), it only implies Delta>=c P/M^3 with data/nu factors. There is no equality fixing one physical scale.

A second nontrivial necessary bound uses the whole actual Leray nonlinear product, not an assigned force. Let N=-Pi[(u.grad)u]. Duhamel and heat self-adjointness give
  MI=int_a^b <N,L H_t e> dt,
  int ||L H_t e||^2 dt=MI delta/(2nu).
Cauchy gives int ||N||^2 dt >= 2nu MI/delta. On true R^3 fields, Holder/Sobolev with the complete pressure projection gives
  ||N||_2 <= ||u||_6 ||grad u||_3 <= C Z^(3/4) A^(1/4),
  int ||N||^2 dt <= C sqrt(2M Amax) Eclock.
Thus the **actual kinetic-cost lower bound**
  Eclock >= c nu sqrt(M)/(delta sqrt(Amax))
         = c nu M^(3/2) Theta/(P sqrt(Amax)).                      (1)
Constants use only universal Sobolev and kappa. No pressure sign, no separate donor maximum and no new dissipation. Combining the upper delta<=8nu Delta Amax/(kappa^2 M) with (1) gives
  Eclock Delta Amax^(3/2) >= c M^(3/2),
  Delta >= c M^(1/4)/Amax^(3/4),                                  (2)
where Eclock<=2M Delta. If Amax<=C M K^2 this recovers K^3 M Delta^2>=c. Conversely (1) also gives Amax>=c nu^2 M^3 Theta^2/(P^2 Eclock^2). At Eclock=O(M^(2-3p)), P=O(M^p), Theta>=theta0 this forces Amax>=c M^(4p-1), NOT Amax<=that scale.

The exact energy identity on the disjoint complete first-passage stages now yields
  sum_j M_j^(3/2) Theta_j/(P_j sqrt(Amax_j)) <= C U0/nu^2.         (3)
This is a necessary mixed heat/frequency/orientation cost directly from the same kinetic budget. If an earlier count uses Eclock, (1) is an alternative lower bound on the SAME Eclock: take a maximum of simultaneous whole-stage bounds, do NOT add them unless separately disjoint windows are proved. (3) can exclude an infinite set with uniformly bounded delta sqrt(Amax)/sqrt(M). Under the conjectured fast scale Amax~M^(4p-1), delta~M^(p-1), Theta~1 it only requires summing M^(2-3p), geometric and finite. It does not close that sector.

## 2. CORE's scale-nonuniqueness stress test (NOT an actual NS solution)

Extend the relaxed even-field model of a32c. Fix p in (3/4,1) and choose any a_exp in (1,4p-2]. (This a_exp is an exponent, not the starting time a.) Use narrow disjoint principal annuli lambda~M^a_exp, Delta~M^(p-1-a_exp), and the same exact U'=-2nu Z, Z first-passage smooth cosine/sine switches. Then
  kinetic mass of high part ~M^(1-a_exp),
  actual heat delta~M^(p-1), Theta~1, P~M^p,
  Eclock~M^(p-a_exp), Amax~M^(1+a_exp),
  int A/Z^2~M^(p-2), int ||F||^2/Z^2~M^(-p),
  ||L^(5/4)e||~M^(1/2+3a_exp/4),
where F=v_t+nu Lv is the assigned neutral force. Its squared amplitude order M^(3+a_exp-2p) is no larger than the true Sobolev surrogate M^(2+a_exp/2) precisely for a_exp<=4p-2. The exact actual cost (1) ALSO holds at the level of compatible powers of this relaxed model since its RHS scales as M^(1-p-a_exp/2), no larger than Eclock for that range. The previously reported Eclock>=c M^2/P^3 and A8-like first spectral term likewise have compatible powers (requiring a_exp<=4p-2), without asserting their unretrieved premises or constants. The model satisfies the genuine heat/orthogonal/energy identities and all these summable clocks with a nonzero full Leray residual already proved by parity.

At p=7/8, a_exp=5/4 and 3/2 give the same P exponent, but durations M^(-11/8) and M^(-13/8) and A orders M^(9/4), M^(5/2). Thus P plus these bounds does not fix a unique scale in the relaxed equations. These are not counterexamples to a bound proved using all unforced NS nonlinear phase constraints.

Moreover full A can exceed the principal regenerative-frequency estimate without changing the product order in the relaxed system. Add a second thin-annulus ladder of even solenoidal Schwartz fields in angular supports disjoint from the principal ladder. Assign it a fraction epsilon(t)=Z(t)^(-r) of the excess gradient energy Z-U, so stage joins remain smooth and the exact U,Z accounting is unchanged. Set a_exp=4p-2, r=3(1-p)/2 and c_exp=2p, the tail squared frequency exponent. Then r>1-p, c_exp-r>a_exp, c_exp+r<2. The tail fraction in e's gradient measure is O(M^-r) = o(M^(p-1)), so it changes the genuine heat delta by a lower-order amount even if its heat loss fraction saturates. Total high kinetic mass still tends to zero and Theta stays separated from zero. But tail A contributes M^(1+c_exp-r)>M^(1+a_exp). The added normalized A and viscosity-force clocks have exponent p+c_exp-a_exp-r-2=-p-r<0. Tail switching force is lower order because a_exp-c_exp-r<0. All support remains inside the O(M^2) band upper cap and above its O(M) lower threshold for U bounded below. For p=7/8 this gives a_exp=3/2, r=3/16, c_exp=7/4: A_tail~M^(41/16) rather than principal M^(5/2), delta still ~M^(-1/8). Again assigned force is even, full Leray N is odd, so this is not a solution. It isolates why an effective e-frequency estimate cannot be substituted for an actual full A upper bound. CORE preserves this adverse model.

## 3. Exact adjacent-stage matching for true rescaled profiles

Assume now (only for this section) every sufficiently late stage has actual scales K_j comparable to M_j^(2p-1), Delta_j comparable to M_j^(1-3p), Amax_j<=C M_j K_j^2. Then the earlier conditional positive-flux profile lemma applies. For arbitrary actual centers x_j let V_j(y,s)=K_j Delta_j u(x_j+y/K_j,a_j+Delta_j s). The equality of the old stage's actual endpoint to the new stage's actual initial field gives the *exact entire-field* relation
  V_{j+1}(y,0) =
   (K_{j+1} Delta_{j+1}/(K_j Delta_j))
   V_j(K_j y/K_{j+1} + K_j(x_{j+1}-x_j),1).
It is a relation of the vector fields, not just energies or separately chosen phases. Its Fourier scaling/translation is exact and preserves the full complex triad compatibility (translation phases cancel on k=l+m). There is no independent restart. In the exact power case, amplitude factor=2^-p, coordinate factor=2^(1-2p); squared kinetic norm factor=2^(4p-3), squared gradient norm factor=1/2.

Choose a nonzero positive-transfer limit profile at one sequence of stages n (as in 02c3aa4); consider every finite relative stage n+h and use the SAME physical center x_n for all of them. On each fixed integer h, the scale ratios have positive subsequential limits. Diagonal extraction gives actual distributional Euler profiles W_h in L^infty dot H^1 intersect dot H^2 with W_{h,s} in L^infty L^2 and the matching relation above (with zero displacement). For bounded h this follows from local convergence including endpoints and the exact adjacency; the pressure is full as before. No claim that all W_h retain the positive flux of W_0.

If a profile has finite kinetic energy at one time, its global kinetic energy is finite and conserved throughout this stage: W_s L^2 implies time differences L^2 and W in L^2 throughout; W in L^2 intersect L^infty with grad W L^2 gives <W,N(W)>=0 by integrations by parts. The ODE for ||W||^2 follows in L^2. In particular a profile which is zero at either endpoint is identically zero; hence the nonzero profile at h=0 has nonzero coherent predecessors/successors at every fixed h. Finite L^2 at W_0 propagates to all h by the exact matching. This is a genuine temporal compatibility constraint. It does NOT prove that independently selected active profiles at each stage have bounded relative displacements or are all finite-L^2.

For such a coherent finite-kinetic-energy chain the endpoint rescaling and conservation on each Euler stage give
  ||W_h||^2 / ||W_0||^2 =
     lim_n (K_(n+h)^5 Delta_(n+h)^2)/(K_n^5 Delta_n^2)
      comparable to 2^((4p-3)h),
with constants uniform in h by the original comparability gates. Thus for p>3/4 the chain cannot be uniformly bounded in rescaled L^2. For every fixed lambda0>0 the kinetic mass of |k|^2>lambda0 is <=C/lambda0 by the uniform homogeneous gradient bound, while the total norm grows. Its low-frequency fraction therefore tends to one as h increases. It cannot be uniformly tight in rescaled physical space relative to its total energy either: on a fixed ball local L^2 is bounded by the uniform L^6 norm and volume, whereas total energy grows. A putative fast finite-energy chain MUST have loss of uniform kinetic compactness (large-scale/low-frequency reservoir), or the assumed coherent active-chain characterization must break. A fixed finite-energy self-similar recurrent profile is excluded under these hypotheses; arbitrary migrating/fragmenting profiles or infinite-rescaled-energy profiles are not excluded.

For a fixed positive bounded profile mass the physical energy conversion factor is (K_j^5 Delta_j^2)^(-1)~M_j^(3-4p), summable for p>3/4. The energy identity itself therefore still permits a sequence of separate vanishing-mass active donors on paper. In the coherent Euler chain energy is conserved in the unscaled limit while it is redistributed spectrally; phase compatibility does not turn a Helmholtz projection into an extra viscosity. A non-summable price for repeated regeneration of distinct/migrating active profiles has not been proved.

## 4. CORE's new terminal U*=0 contradiction and explicit scale-escape alternative

On one actual fixed-datum history let U_*=lim_{t->T*}U(t), stages exhaust the late interval as usual. Suppose only all sufficiently late durations Delta_j<=C M_j^(1-3p), with fixed 3/4<p<1. Then
  U(a_j)-U_* = 2nu sum_{n>=j} Eclock_n
             <=4nu sum_{n>=j} M_n Delta_n <= Cnu M_j^(2-3p).
In particular on the U_*=0 branch this and **the exact spectral Gram inequality** Z(a_j)^2<=U(a_j) A(a_j) imply
  A(a_j) >= c M_j^(3p)/nu.
This uses no conjectured palinstrophy gate. Relative to the fast proposed scale M^(4p-1), the required full A is larger by order M^(1-p). Consequently if the actual full A gate Amax_j<=C M_j^(4p-1) also holds for all sufficiently late such stages, U_*=0 is impossible. At p=7/8 the energy upper is M^(-5/8), while Gram plus full A gate forces a lower M^(-1/2); equivalently A must be at least M^(21/8), above the proposed M^(5/2) by M^(1/8). No positive energy floor was assumed; a zero-energy branch under the simultaneous gates was excluded.

For merely a gated subsequence j (A at start <=C M^(4p-1)) on a U_*=0 branch, define d_n=M_n^(3p-1) Delta_n for ALL late stages, including ungated ones. The same tail identity gives
  sum_{h>=0} 2^(-(3p-2)h) d_(j+h) >= c M_j^(1-p)/nu.
Thus future normalized duration tails must be increasingly large to finance a zero-energy history at gated records. We cannot simply replace these interleaves by short stages. This is an exact necessary escape condition, not a contradiction for the arbitrary complement.

At variable p_j increasing to 1, the scaled viscosity epsilon_j~nu M_j^(p_j-1) tends to zero only if (1-p_j)log M_j tends to infinity (with the stated uniform scale comparabilities). Otherwise a viscous limit may survive. The above fixed-p energy contradiction loses its power at p=1, since exponents coincide. The unforced NS scaling u_l(x,t)=l u(lx,l^2 t) of a real finite-energy stage with matching scaled receiver preserves delta and Theta, scales Z and P by l, A by l^3, duration by l^-2 and kinetic-time cost by l^-1. This is a varying-data check at the boundary, not a fixed-fluid infinite cascade.

## 5. Conclusion and exact accounting
The actual inequalities (1)-(3) and matching identity are valid without inserting an extra energy reserve. The normalized profile chain and U*=0 exclusion require the displayed actual scale gates; those gates have not been derived universally from P. CORE's relaxed constructions refute attempts to deduce them just from the scalar clocks and heat identities, not from all full NS phase dynamics. The unresolved joint sector includes U_*>0 with fast active profiles and nonuniform normalized low-frequency reservoirs or migration, the nonconforming duration/full-palinstrophy complement, and p near 1. We still need a genuine non-summable cost or dynamical incompatibility for these actual histories. No declaration of global regularity; embargo stands.
