# Multi-record logarithmic discrimination: finite deficit and deep rebuild cost
28 Dec 2026. **PROVED stronger necessary cost with an absolutely summable defect on actual smooth finite prefixes. Independent CORE audit.** No upper coefficient established, no fixed p, no U floor, no additional 3/4 D3 debit.

## 1. Reference standard and exact ownership
Keep the same full selective record ledger (e627042, c064ee7). Let Z0>0, X=M/Z0, ell=log(1+log X), w=(1+log X)^(-1), h=h0 X^(1/4), H=w S_h, Q=int w D_h, kappa=3nu³/C_S³=(3^(5/2)pi²/4)nu³, where C_S is the scalar R³ Sobolev constant. No reset. For complete first-passage stages I_j=[tau_j,tau_(j+1)], M_j=2^j Z0, L_j=log(1+j log2), dL_j=L_(j+1)-L_j,
  R_j=int_(I_j) w P_h dt - int_(I_j) (w²S_h+wh J_h/4)dlogM
     = H(tau_(j+1))-H(tau_j)+Q_j,
  Q_j=int_(I_j) w D_h.
All are actual signed quantities, include off-record periods, and telescope on consecutive full stages only. The first accepted 438-node matched numerical reference has R_0=-81.57519644879945, Q_0=6.773775364780478e-6 (periodic numerical measures, not R³ continuum theorem). A negative R_0 is entirely compatible with Q_0>0 because H decreased. Later reactivation would erase the negative cumulative R exactly when H(t)+Q(t)>H(0), with equality as the crossing. Equivalently after the accepted endpoint a, R(t)=R(a)+H(t)-H(a)+Q(t)-Q(a). This is an exact criterion, neither a prediction of the sign nor a universal brake. A later positive R_j is not by itself a proof of sustained positive accumulation. Do not initialize a new history at an unaccepted pilot.

## 2. Necessity with finite additive defect, not merely liminf
For any 0<delta<1, original unforced NS satisfies on Z>0
  Z'/Z ≤ h²/(2delta nu)+D_h/[kappa(1−delta)²].
On the active part of any complete stage Z=M≥M_j, h²=h0² sqrt(Z/Z0). Thus with E_j=int_(I_j) Z and using U'=-2nu Z,
  b_j^low=int_(active I_j) h² ≤ (h0²/Z0^.5) E_j /sqrt(M_j).
The total E_j≤U0/(2nu), and geometric M_j imply sum_j sqrt(b_j^low) finite by Cauchy. Alternatively choose the explicit deterministic delta_j=min(1/2,2^(-j/4)), so sum_j delta_j and sum_j b_j^low/delta_j are both finite. The index j is the actual complete first-passage index, not an assumed growing geometric spatial scale.
Integrate the inequality with unit weight on active record times only:
  log2 ≤ b_j^low/(2delta_j nu)+1/[kappa(1−delta_j)²] int_(I_j) D_h.
All non-record D_h is nonnegative, so extending its integral is valid. Consequently the whole stage satisfies
  int_(I_j) D_h ≥ kappa log2−eps_j,
  eps_j=2kappa delta_j log2 + kappa b_j^low/(2delta_j nu),
  sum_j eps_j≤C_data.
If the right side is negative, it is still a valid lower bound. No assumed minimal duration or return orientation.
Exactly the same argument with the actual weight w on active records gives
  dL_j ≤ b_j^low/(2delta_j nu)+Q_j/[kappa(1−delta_j)²],
  Q_j ≥ kappa dL_j−eta_j,   sum_j eta_j≤C_data,
where eta_j=2kappa delta_j dL_j + kappa b_j^low/(2delta_j nu). Keeping w in the low term can sharpen this finite deficit but is unnecessary.
Summing consecutive complete stages and H>=0 yields the explicit coefficient with finite additive defect:
  Q(tau_N) ≥ kappa L_N−C_data,
  Rsharp(tau_N) ≥ kappa L_N−C_data−H(0).
For arbitrary incomplete ending time t, L(t)−L_N≤log(1+log2) and Q(t)≥Q(tau_N), so adjust constant by a single bounded term. Thus a divergent deficit even with leading coefficient equal to kappa is sufficient to stop any hypothetical finite-time singularity: an upper Rsharp≤kappa ell−g(ell)+C for g→infinity contradicts this lower bound. A strict smaller leading coefficient or little-o is sufficient but stronger than needed.
Per-stage signed R_j lower is kappa dL_j+H_(j+1)−H_j−eta_j; H_j may be large and cannot be dropped stage by stage. The cumulative deficit must be judged with exact boundary storage. A subset of stages cannot be freely telescoped across missing intervals. No use of the original reserved dissipative term.

## 3. Deep off-record rebuilds impose extra real cost
For a fixed 1/2≤beta<1, use the actual region Z≥Z0 X^beta. There h²≤C_data Z, even off-record. Define the actual weighted positive-log variation in that region:
  V_beta(t)=int_0^t w 1_{Z≥Z0 X^beta} (dlog Z)_+.
Apply the same pointwise inequality on positive-Z-derivative times and integrate. For each fixed delta>0,
  V_beta≤ C_data/delta + Q/[kappa(1−delta)²].
Thus if V_beta→infinity, liminf Q/V_beta≥kappa (fixed delta first, then delta→0). Oscillatory growth contributes fully; no condition of monotone enstrophy.
For a stronger finite-error necessary bound, choose fixed 1/2<beta<1 and let m_j=min_(I_j) Z be the actual deepest trough. Let
  r_j=max(m_j,Z0 (2M_j/Z0)^beta),
  Lambda_j=log(2M_j/r_j)≥0.
For all t in I_j, Z0 X(t)^beta≤Z0 (2M_j/Z0)^beta. Continuity from the trough to terminal first record gives at least Lambda_j positive log rise on the actual portion with Z≥r_j, regardless of intervening decreases. Since w≥w_(j+1), the required weighted rise is v_j=w_(j+1)Lambda_j. It is uniformly O(1), since Lambda_j≤(1−beta)(j+1)log2. On this region,
  int h²≤ C_data (M_j/Z0)^(1/2−beta) E_j.
Take delta_j=min(1/2,2^(−j(beta−1/2)/2)). Applying the optimized inequality to the relevant rise yields
  Q_j ≥ kappa v_j−eps_j^beta,
  sum_j eps_j^beta≤C_data,
since sum delta_j v_j and sum E_j 2^(j(1/2−beta))/delta_j both finite.
This estimate uses a lower bound for the required single rebuild variation. Do NOT assert a finite additive defect for the entire (potentially much larger) oscillatory V_beta,j using this same delta_j; only the fixed-delta asymptotic ratio above is established for its full variation.
If m_j stays at order M_j, Lambda_j≥log2 and the weighted cost gives the baseline logarithm of j (difference between lower w_(j+1)log2 and exact dL_j summable). If m_j≤C M_j^alpha for some fixed alpha<1 on a positive-density set of j, Lambda_j≥[1−max(alpha,beta)]j log2−C and v_j bounded below positively there for large j. Then total required Q_N and Rsharp_N grow at least linearly in N, not just log N. More generally the actual sequence v_j provides the finite-data-required cumulative rate without choosing any fast-stage model. Deep inter-record falls therefore do not create free recharge; they demand additional physical cost through later positive variation. This is a necessary statement; neither such falls nor this rate are asserted universal.

## 4. CORE countermodel for scalar clocks only
Choose alpha in (1/2,1) and M_j=2^j Z0. On each stage let Z decrease from M_j to M_j^alpha (with fixed dimensional scaling) at rate Z'=-c Z³ and then increase to 2M_j at rate Z'=c Z³; smooth the corners preserving orders and actual multiplicative changes. The stage duration is O(M_j^(-2alpha)), enstrophy action E_j=O(M_j^(-alpha)); both summable. Set A=a Z³, B=b Z⁵ with b≥a², P=nu A+Z'/2 and U=U_*+2nu int_t^T Z. These satisfy the scalar signed kinetic and enstrophy identities, and the basic finite action clocks (int A/Z² finite; total absolute decline/rise in 1/Z finite). Choose coefficients within the corresponding basic envelopes. Define relaxed D_h=d Z², constant positive S_h, J_h consistent only as a formal variable, and P_h=D_h+h'J_h. The imposed signed ledger then produces Q_N of order N, far larger than baseline log N, though scalar kinetic costs finite. This is NOT a realization of u, q_h, p or the actual Leray dynamics. It is a countermodel to deductions from the limited scalar identities alone, not a counterexample to any genuine NS upper theorem. No inference of physical existence.

## 5. Remaining obstruction
The necessary bound is now stronger than a liminf, with all complete and partial histories included. The full true pressure-memory upper coefficient or divergent deficit remains OPEN. Earlier independently proved finite pressure sectors remain paid only once; the actual scale-free high-speed donor gate and middle fresh Reynolds interaction are the unresolved upper direction. A finite negative first-record observation (however tight the matcher) cannot furnish a limit as N→infinity. No claim of global regularity.
