# CORE: exact temporal Gram, count-free aged interference and coherent real donor packets

28 Dec 2026. **PROVED exact signed identities, paid aged Gram sector and actual local R³ phase coherence.** No new viscosity or J_E/A debit; 3/4 D3 untouched. Same causal record history of 7f2194a, 3e834f7, 51f4e3f and 10b25d43. Global regularity remains open.

## 1. Actual signed temporal and spectral Gram

On the entire first passage I_j=[a,b] with M=M_j, Z≤2M, actual receiver band B={a_j<λ≤b_j^λ}, λ=|k|², put H_s=exp(−νL(b−s)), e=∫_I H_sP_BN ds, e_g=∇e and I=||e_g||²/M. We retain all donors in N=−Π div(u⊗u). Let J_i partition I into any finite or countable measurable disjoint windows; further time-frequency masks χ_l(k,s) nonnegative summing to one can be used, with actual mild integral and no PDE truncation. For simplicity use one combined index i for these weighted integrals, define
e_i=∫ H_s χ_i P_B N ds, g_i=∇e_i,
where ∑χ_i=1 on I×B and partitions in time are the special indicator case. Work first with finite partitions: e_g=Σg_i, hence
I=Σ_i||g_i||²/M+2 Σ_(i<k)<g_i,g_k>/M.
All entries real, signed; positive means genuine constructive terminal interference, negative means destructive. For actual per-entry source, put Φ_k(s)=L H_s e_k/M. Then exactly
∫<N,χ_i P_B Φ_k> ds=<g_i,g_k>/M.
For a pure temporal partition the mask on row i is simply the time indicator, since Φ_k is already band-supported. The moving-source mask introduces no untracked boundary because this is the mild integral; if differentiating a separate stock instead, all its mask derivatives must be retained. Counts may be refined without resetting e. On smooth finite prefixes with finite B, absolute norm sum for countable **temporal** intervals follows from the bounded heat gradient operator and ∫_I||N||; for arbitrary countable frequency subdivisions one must not assume absolute summability of Gram entries without proof (limit via norm of aggregate).

The global orbit projection q_k=Φ_k−h_k u, h_k=<Φ_k,u>/U preserves each entry of a temporal Gram partition by exact <N,u>=0. For a receiving-mask entry the correct projected direction is first χ_iP_BΦ_k and then its own orbit removal; applying the receiving mask to q_k would instead insert the masked neutral term, which is not neutral individually. An extra low orbit projection of q_k, as in 51f4e3f with v=P_Lu disjoint from B, gives QΦ_k=q_k+h_k v. The resulting temporal-matrix entry is
∫_{J_i}<N,QΦ_k>ds=<g_i,g_k>/M+∫_{J_i}h_k F_L ds,
F_L=<N,v>.
Individual projected entries generally are **not symmetric**. The previously paid low correction is the **summed** hF_L, h=Σ h_k; its bound does not imply absolute summability of arbitrary individual signed low corrections. For pure Fourier disjoint receiving subbands, g_i and g_k have exactly zero cross terms irrespective of their time overlap or nonlinear donor sharing. This exact orthogonality pertains to the true terminal velocity gradients, not projected q_i stocks.

## 2. Aged temporal Gram: a count-independent physical bound

Choose the hard old mask χ_o(k,s)=1_{νλ(b−s)≥L_j}, χ_f=1−χ_o, with L_j=1+½log X_j, X_j=M_j/Z0. Define actual g_o and g_f by the two mild integrals (not a different terminal adjoint). Let a_clock,j=∫_I||N||²/Z², a known finite summed donor clock. Pointwise Fourier Cauchy and Z≤2M give
|√λ ∫_I H_s χ_o Nhat ds|²
≤ [∫_I λ H_s² χ_o Z² ds][∫_I χ_o |Nhat|²/Z² ds]
≤ (2 M²/ν) e^(−2L_j) ∫_I |Nhat|²/Z² ds.
After integrating k over B, ||g_o||²/M≤(2M/ν)e^(−2L_j) a_clock,j. Thus Σ||g_o||²/M<∞. Since true total ||e_g||/√M≤√2+1, the normalized fresh norm is bounded by √2+1+||g_o||/√M. With harmonic w_j=1/(1+j log2),
Σ w_j |<g_o,g_f>|/M ≤ Σ w_j(||g_o||/√M)(√2+1+||g_o||/√M)<∞
by Cauchy and Σ w_j²<∞. This closes the old–fresh **aggregate signed interference**, plus old self energy, as an alternative exact ownership of the previously closed aged action, not an extra master payment. In fact e_g=g_o+g_f, and <e_g,g_o>/M is exactly ∫<N,χ_oΦ> by Duhamel, so this is the same physical contribution with its sign separated into Gram pieces.

A stronger count-free result controls internal aged temporal interference even under arbitrary episode subdivisions. Select L_j=1+(1/2+ε)log X_j for fixed ε>0. For any temporal partition J_i, by triangle and one time Cauchy:
Σ_i||g_(o,i)||/√M ≤ (1/√M)∫_I||∇H_s χ_oP_B N||₂ ds
≤ 2√(M a_clock,j) [∫_0^(b−a) K_o(τ) dτ]^(1/2),
K_o(τ)=sup_{a_j<λ≤b_j^λ} λ exp(−2νλτ) 1_{νλτ≥L_j}.
Because L_j≥1, the function x exp(−2x) is decreasing when x≥L_j. K_o=0 for τ<L_j/(νb_j^λ), and otherwise K_o≤ (L_j/(ντ))exp(−2L_j). Hence
∫ K_o ≤ (L_j/ν)e^(−2L_j) log_+(ν b_j^λ T/L_j).
The previously established H² record barrier ensures b_j^λ≤C(u0,ν) M_j² for all M_j≥Z0. Thus the product M_j L_j e^(−2L_j) log_+(ν b_j^λ T/L_j) is bounded by a data-dependent constant, since X_j^(−2ε)(1+log X_j)² is bounded. Consequently
Σ_j [Σ_i ||g_(o,i)||/√M_j]² ≤ C Σ_j a_clock,j <∞.
This covers the absolute sum of **all aged–aged** temporal Gram entries, including overlapping source masks provided they form a nonnegative temporal partition of unity. No lower bound U, no episode number, no phase assumptions. It also retains the old aggregate–fresh cross proof above using this new cutoff. Arbitrary individual aged–fresh entries against unbounded fresh total variation are not claimed summable. Only aggregate aged–fresh and aged–aged internal variation are asserted. Neither result pays the still-open fresh–fresh Gram.

## 3. Actual coherent donor pairs in a full R³ smooth local NS evolution

Construct four donor centers
p=(1,0,0), q=(0,1,0),
r=(2,0,1), s=(−1,1,−1),
with two distinct pairs p+q=r+s=k=(1,1,0). The center polarizations are
a_p=e2, a_q=e3, a_r=e2, a_s=(−1,0,1).
All divergence constraints are exact; centers span three dimensions. At target k, the two full projected convective coefficients are
Π_k[(a_p·q)a_q+(a_q·p)a_p]=Π_k e3=e3,
Π_k[(a_r·s)a_s+(a_s·r)a_r]=Π_k[ (−1,−1,1) ]=e3.
The last equality is an exact pressure-bearing cancellation of the longitudinal component. Both output −i times the same positive vertical vector, not opposite directions. The second pair includes nonzero out-of-plane wavevectors and cannot be reduced to the original planar donor pair.

Make real, solenoidal Schwartz finite-energy R³ data by choosing a real even C∞ bump φ compact in the unit ball and positive near zero, fixing sufficiently small width η>0 and defining
û0(k′)=η^(−3/2) Σ_{d∈{±p,±q,±r,±s}} Π_(k′) a_d φ((k′−d)/η),
a_−d=a_d. All centers are nonzero and smooth projector multipliers are well-defined on each support. This is genuinely three-dimensional, with no infinite-energy periodic assumption. Choose a smooth or sharp bounded receiving band neighborhood B of ±k small enough that no other pair sum of these signed centers is in B. Conjugate symmetry and all full pressure coefficients are retained. For the positive target packet, rescale k′=k+η z. In each ordered pair convolution substitute partner frequencies d+η x, (k−d)+η(z−x). The product amplitude η^(−3) cancels integration volume η³; the smooth coefficients converge uniformly on compact supports to their center values. Thus, for both pair contributions after scaling,
N̂_pq(k+η z), N̂_rs(k+η z) → −i (2π)^−3/2 e3 (φ*φ)(z)
uniformly and in L²_z. Both outputs are nonzero at small η, aligned in the limit, including their common negative-frequency conjugates. Therefore their real gradient inner product in B is strictly positive for every sufficiently small fixed η, and normalized coherence tends to +1 as η→0. This computation uses the two actual cross-advection terms per pair, not a pressure truncation or arbitrary terminal adjoint.

Fix one such η. For arbitrary fixed ν>0 the initial field gives a local classical smooth NS solution by standard smooth local existence. Define actual donor contributions N_pq(t), N_rs(t) from the same evolving u(t), with fixed donor Fourier masks around these packets; the rest of the full N(t) is NOT discarded from the PDE. Their high receiving contributions are continuous in L² on a small interval by Sobolev smoothness. Their terminal Duhamel contributions over any two intervals of positive duration in a sufficiently short common window have positive cross Gram: after dividing each by its duration, each true mild contribution converges in gradient norm to its corresponding initial term as the encompassing window shrinks. For time cells e.g. [0,Δ/2] and [Δ/2,Δ], no arbitrarily chosen forcing is involved. Hence destructive decorrelation is not automatic even across temporally separated distinct donor pairs. This signed cross term persists through a genuine small physical time evolution with the same fixed initial field.

Moreover full N0 in B is just the sum of those two initial contributions (up to the symmetric negative target); all further modes of the evolving full N are initially absent in B and continuous. Let g_1,g_2 be the **full** actual Duhamel gradient increments on [0,Δ/2] and [Δ/2,Δ] for terminal b=Δ. Then
g_1/(Δ/2),g_2/(Δ/2)→∇P_B N0 in L², as Δ→0.
The limiting vector is nonzero, so <g_1,g_2>/(||g_1||||g_2||)→1. Likewise any finite number of equal temporal subdivisions is asymptotically coherent; the total terminal norm-squared is quadratic in the coherent number relative to individual equal increments. No fixed strict decorrelation factor less than one can follow merely from separated time windows, full Leray pressure, genuine regenerating Duhamel amplitude, or positive viscosity. All modes in this bounded B are fresh for small Δ (νλΔ→0).

These are true finite intervals of one fixed smooth R³ velocity evolution, with full physical fields, not complete enstrophy doubling stages. They do not prove infinite recurrence or defeat a possible data-dependent bound across completed record stages. The η→0 family merely proves existence of strict pair alignment; the time-coherence limit then uses one fixed η and one fixed datum. The current record gate was built precisely to require actual stage I≥κ², which is not asserted on our infinitesimal test. A rigorous cumulative mechanism must account for reactivation and the time/scale price of coherence, not infer decorrelation as a law. No singularity construction or false UNSAT.

## 4. Honest remainder

The old–old and aggregate old–fresh Gram costs now admit an explicit count-free upper bound, using a slightly larger logarithmic age gate for arbitrary temporal subdivisions. The full fresh–fresh Gram matrix may have large constructive cross contributions and the full signed low correction remains necessary under projection. The new actual 3D coherent donor example prevents substituting an ad hoc uniform decorrelation factor. Controlling the remaining fresh coherent supply on infinitely many *complete* first passages of a single datum is OPEN. No further dissipation debit or conditioning on future regularity.

## 5. Independent audit of the doubly projected near-diagonal temporal gate

For Q=P_v^⊥P_u^⊥, Q*=P_u^⊥P_v^⊥, v=P_Lu with low λ<a_j, the exact full force satisfies
P_B Q* N = P_B N + (F_L/U)P_Bu.
Indeed P_v^⊥N=N−F_L v/U_L, <v,u>=U_L and <N,u>=0. For v=0 the identity is immediate with F_L=0. Thus the original terminal gradient E=e_g splits as E=F+O+C, F/O being respectively fresh/old mild integrals of the actual Q* N, C=−∫(F_L/U)∇H_s P_Bu. From |F_L|/U≤Λ^(5/4)√U_L/(π√10) and ||∇H_sP_Bu||/√M≤√(Z/M) exp(−ν a_j(b−s)), the same off-record return-time estimate of 51f4e3f proves ∑||C_j||/√M_j≤C∫Z<∞. No positive lower energy is assumed; no moving-projector derivatives introduced. Since ||Q*N||≤||N||, all old Gram estimates of section 2 apply directly to this actual projected donor with the same constants. Then ||F||/√M≤√2+1+||O||/√M+||C||/√M is uniformly bounded. The harmonic weighted cross actions <F,O>/M and <F,C>/M are summable by the already proved old-square/low-absolute bounds. Use this alternative ledger once, not an extra payment of the old source or low correction.

For fresh f(k,s)=χ_f(k,s)P_B Q_s* Nhat(k,s), normalized fresh Gram kernel is
M^−1 λ exp(−νλ(2b−s−r)) Re[f(k,s)·conj f(k,r)].
On |s−r|≤Λ_time/(Mλ), using exp factors ≤1 and 2|a||b|≤|a|²+|b|² at fixed k, the absolute double time integral is bounded by (2Λ_time/(M²))∫_I|f(k,s)|²ds. Integrating k and using Z≤2M yields ≤8Λ_time a_clock,j. This constant is correct for arbitrary stage length, masks, and phase coherence. No assumption of donor locality. Therefore all near-diagonal temporal interference at this genuine parabolic scale is absolutely paid uniformly when Λ_time is fixed (or on any selector with ∑Λ_time,j a_clock,j finite). Same-window interference beyond this narrow scaled-lag sector is not automatically paid. This audit leaves intermediate-lag fresh coherence open, exactly as the parent's new estimate states.
