# Universal filtered temporal reduction: compatible gates, absolute pair costs and exact double time integration
28 Dec 2026. **PROVED partial uniform reductions and algebra.** From Angela's fourfold loss obstruction and user FINAL UNIVERSAL FILTERED TEMPORAL REDUCTION. No new energy storage/debit. Same original fixed-data NS history, 3/4 D3 and J_E/A untouched. GLOBAL REGULARITY — OPEN.

## 1. One common admissible set of gates (not a mixture of incompatible estimates)

At each actual complete enstrophy first passage I_j=[a,b], M=M_j=2^jZ₀, X=M/Z₀, U_j=U(a), Z≤2M. Actual receiver band B={a_j<λ≤b_j^λ}, λ=|k|², a_j=M/(4U_j), b_j^λ≤C(u₀,ν)M². Set E_j=∫_I Z, A_clock,j=∫||N||²/Z², both summable on a possible finite singular branch. Define c_j=M/U_j, c₀=Z₀/U₀. Choose once:
- fixed stage low threshold Λ_j=min(a_j/2, Λ_* (c_j/c₀)^(2/5)), Λ_* a fixed squared-frequency dimensional scale. It lies in the preceding low-N gate (c_j/c₀)^(3/5) since c_j/c₀≥1, and in the narrower actual N_t/differentiated orbit correction gate of CORE14076f6. No U floor. It is disjoint from B.
- age L_j=1+(1+ε) log X, with any fixed ε>0. Smooth nondecreasing old mask χ_o=m_age(νλ(b−s)/L_j) is 0 for argument≤1,1 for ≥2; χ_f=1−χ_o. Choosing this larger logarithmic age satisfies all already paid old estimates and makes all time-pair cross entries below summable. All prior low transportation proofs requiring L_j=O(1+logX) still hold. The fresh window can enlarge, never silently delete it.
- fixed dimensional lag constant Λ_time>0 with units [M][λ][t], δ_λ=Λ_time/(Mλ), and smooth nonnegative even m_λ(h)=m_lag(|h|/δ_λ), m_lag=0 below 1 and =1 above 2, smooth. Difference from a sharp lower-lag cut lies entirely inside the already paid wider near strip. No moving derivative of m_λ along fixed physical lag; both derivatives retained in the integration below.
This family is nonempty for arbitrary nonzero fixed initial datum and positive ν; choose any fixed positive Λ_*, ε, Λ_time and cap as displayed. The actual B is nonempty on completed stages by the previously proved endpoint gap. All estimates below use these SAME gates.

## 2. Absolute cumulative cost of every temporal pair involving low correction, old source or age migration

Use Q*=P_u^⊥ P_v^⊥, v=P_Lu, rank projections in real physical L², F_L=<N,v>. H_s=e^(−νL(b−s)), P_B actual original band. Let g(s)=∇H_s P_B N(s) (full receiver force), f(s)=∇H_s P_B χ_f Q_s*N, o(s)=∇H_s P_B χ_oQ_s*N, c(s)=∇H_s P_B(N−Q_s*N)=−(F_L/U)∇H_sP_Bu. Exact g=f+o+c; no new trajectory and no pressure donor cutoff. Denote normalized absolute time norm T_x=∫_I||x(s)||/√M.

For full/raw or projected fresh g/f, write K(τ)=sup_{λ∈B} λ e^(−2νλτ). Split the τ integral at 1/(2ν b_j^λ),1/(2ν a_j): before first K≤b_j^λ, between K≤1/(2eντ), after second K≤a_j e^(−2νa_jτ). Hence ∫₀∞K≤Cν^−1(1+log(b_j^λ/a_j))≤C(1+logX), using a_j≥M/(4U₀), b_j^λ≤CM². (Same estimate even if finite time interval is shorter.) Since ∫ ||N||²≤4M² A_clock,j, actual contractions of Q* and heat give
T_g, T_f, T_{∇Hχ_fP_B N} ≤ C√(M A_clock,j(1+logX)).

For old source, the operator squared norm with χ_o support age≥L_j is bounded by (L_j/(ντ)) e^(-2L_j) on nonempty support, since x e^(-2x) decreasing for x≥1. Support τ≥L_j/(ν b_j^λ) and for τ≥L_j/(νa_j) one may still use the same upper to finite horizon T. Thus ∫_0^Δ K_o≤(L_j/ν)e^-2L_j log_+(ν b_j^λ T/L_j) ≤ C e^-2L_j(1+logX)². Hence
T_o≤C√(M A_clock,j) e^-L_j(1+logX).
The same bound for raw unprojected old source. The stronger age choice pays old-fresh **all ordered pair cross entries**, not merely their aggregate integral.

From the exact physical Fourier low bound, |F_L/U|≤C Λ_j^(5/4)√U_L≤C√M at our narrower Λ_j~c_j^(2/5). Consequently ||c(s)||/√M≤C√Z(s)e^(−νa_jτ_s). Cauchy in time gives
T_c≤C√(E_j/(νa_j))≤C√(U_j E_j/M).
The fresh-only low correction r(s)=(F_L/U)∇H_sP_Bχ_f u has the same bound. These estimates use the real physical orbit correction, not an assumed zero low transfer, no positive U floor, no new energy debit.

For actual unprojected filtered high velocity
Y(s)=∇H_s P_B χ_f u(s),
the exact equation on the stage is
Y′=∇H_sP_Bχ_f N+D_f, D_f=∇H_s P_B χ_f′u.
Original f=Y′+r−D_f. The true migration D_f is supported in L_j≤νλτ_s≤2L_j, |χ_f′|≤2||m_age′||∞/τ_s and heat at most e^(-L_j). Therefore
T_Df≤C e^-L_j log(2 b_j^λ/a_j)≤C e^-L_j(1+logX).
This is a genuine bound on normalized absolute variation of the actual moving mask, not a reset.

For any measurable time-frequency **contraction multiplier** C(s,r;k) with |C|≤1, the absolute density of each mixed pair x(s),y(r) is bounded after k integration by ||x(s)||||y(r)||, so its double time integral normalized by M is ≤T_x T_y. This also handles any disjoint temporal subdivision (or nonnegative partition of unity) without a count of pieces. In particular with w_j=1/(1+logX):
- Σ w_j T_c T_f and Σ w_j T_r T_f ≤C Σ√(E_j A_clock,j U_j) (w_j√(1+logX)≤1), finite by Cauchy of the two known clocks.
- Σ w_j T_o T_f finite even unweighted, since M e^-L_j=O(X^-ε) and the remaining polynomial in logX is bounded after multiplication by that factor.
- Σ w_j T_Df T_f finite even unweighted from geometric e^-L_j√M times log powers and √A_clock,j.
- Each correction T_x² has finite sum; mixed correction-correction products follow by Cauchy. Same argument if f replaced by g or its unprojected fresh portion; and by Y′ via exact relation and paid corrections.
Thus **all absolute old/low/migration time-pair crosses in the actual lag-filtered Gram are paid on the SAME critical harmonic history**, not merely aggregate annual or stage endpoint vector products. This stronger result replaces the earlier aggregate proof on these admitted gates. It does NOT assert the unweighted full N_t angular primitive is controlled when heat removes information, nor that all fresh phases become independent.

In particular the original same-stage intermediate Gram of actual projected fresh f differs from that of Y′ solely by a summable absolute cumulative correction on critical weight:
G_mid,j^Y = (1/M)∫_{k∈B}∫_I∫_I m_λ(s−r) Re[Y_hat′(s,k)·conj Y_hat′(r,k)] ds dr dk.
No new physical functional is being charged. The original lower stagewise liminf ≥κ² remains since the individual correction bounds above tend to zero on the harmonic scale; for an unweighted per-stage difference need use the next clarification: T_cT_f≤C√(E_j A_clock,j (1+logX)) need not tend to zero for all j from sum clocks alone, but is harmonically summable. Thus the original and reduced Gram have a difference tending to zero on a subset of divergent harmonic weight (for every fixed δ>0, the bad set has finite harmonic sum). This is sufficient for the intended subsequence contradiction. Aggregate full-stage vector difference still gives unweighted liminf ||∫Y′||²/M≥κ² because T_c,T_D→0. Do not confuse these two facts.

## 3. Exact double integration by parts on the actual intermediate lag region

Work frequency by frequency on each original stage, with real C(s,r;k)=Re<Y_hat(s,k),Y_hat(r,k)>, and D(s,r;k)=|Y_hat(s,k)−Y_hat(r,k)|². Then ∂s∂r C=Re<Y_hat′(s),Y_hat′(r)>, ∂s∂r D=−2∂s∂r C. The actual Y includes both physical heat and age-mask migration, no hidden endpoint at a_f. Smooth age and bounded receiver band give differentiability on finite true smooth stages. Use symmetric even m_λ with m(0)=0 (and m′(0)=0). Exact rectangular double integration by parts gives, for each k,
∫_I∫_I m_λ(s−r) Re<Y′(s),Y′(r)> ds dr
= m_λ(Δ) D(b,a)
  −∫_a^b m_λ′(b−t) D(b,t)dt
  −∫_a^b m_λ′(t−a) D(t,a)dt
  +(1/2)∫_I∫_I m_λ″(s−r) D(s,r)dsdr.
Here D is at the same k, Δ=b−a. Signs: ∂s∂r m(s−r)=−m″; m′ odd, D symmetric; corners at same time vanish. Both boundary edges and the corner across actual endpoints are explicit; m″ changes sign and cannot be dropped. A sharp lag cutoff instead requires its distributional boundary terms; we use the smooth cutoff whose difference is already paid. No initial heat-filtered field is artificially set to zero. If age makes Y(a)=0 that is the actual field.

## 4. All narrow-lag difference terms are themselves paid; the real endpoint displacement remains

This double integration does not magically eliminate the endpoint. Use at each k
D(s,r)≤|s−r|∫_{between s,r}|Y′(t,k)|²dt.
For either endpoint edge, m′ supported on δ_λ≤|h|≤2δ_λ with |m′|≤C/δ_λ, so |∫m′D|≤Cδ_λ∫_I|Y′|². For the interior, |m″|≤C/δ_λ² on same support. At lag ℓ, ∫_{a}^{b−ℓ}D(t+ℓ,t)dt≤ℓ² ∫|Y′|², by Fubini over the actual intervening times. Therefore |∬m″D|≤Cδ_λ∫|Y′|². Truncated edges or narrow stages only reduce these bounds. The difference of the corner m_λ(Δ)D(b,a) from D(b,a) is nonzero only if Δ≤2δ_λ, hence also bounded by 2δ_λ ∫|Y′|². Every one of these is separately bounded in absolute value by the SAME narrow-lag derivative clock before integrating k/M:
(1/M)∫_B δ_λ ∫|Y_hat′|² ≤
 C Λ_time/M² [∫||N||² + (ν²/L_j²)e^-2L_j∫ A_B] 
≤ C Λ_time A_clock,j + CΛ_time(ν²/L_j²)e^-2L_j E_j,
using actual Y′=∇Hχ_fN+∇Hχ_f′u, χ′ bounded by Cνλ/L_j on its aged support, A_B≤b_j^λ Z≤CM² Z. These are summable unweighted. No new hidden temporal regularity, no physical dissipation spent a second time; this is the same near-lag finite clock written in difference variables.

Consequently G_mid,j^Y differs from **the actual normalized endpoint displacement**
J_end,j=||Y(b)−Y(a)||²/M
by an absolutely summable sequence. But ||Y(b)||≥√(3M/2) at the actual crossing (H_b=Id, χ_f(b)=1), ||Y(a)||≤√M. Hence J_end,j≥κ² on every complete true stage. The double temporal integration is an exact reduction, NOT a proof of compactness or a cancellation of this endpoint. It explains why one cannot close the proof by integrating by parts alone or omitting the boundary stock.

## 5. Minimum remaining universal assertion, truthful dependency graph

Actual smooth finite-energy NS → energy and donor clocks → true record stage geometry (κ>0) → paid low/stale/migration vector + arbitrary temporal cross Gates (section 2; no incompatible cutoffs) → derivative Gram of actual heat-filtered velocity → exact time-difference IBP (sections 3–4), paid narrow-lag terms → actual critical endpoint displacement J_end,j.

A sufficient alternative continuation/contradiction would be a data-dependent genuine uniform critical time compactness of the normalized actual high heat-filtered velocities on shrinking record intervals, e.g. a bound forcing J_end,j→0 on any unbounded subsequence of completed stages (or a fixed deficit below κ² on a subset whose error pairing is controlled). Uniform equicontinuity in physical time of Y_j(s)/√M would suffice since Δ_j→0, but **it is not established by the original energy and donor clocks**. Simple negative-Sobolev or time-integrated L² translation (435ae4e) has no high critical gradient gain. Note endpoint lower itself excludes this compactness under the singular hypothesis; proving it from the full NS dynamics is precisely the hard universal step, not a new supposedly solved lemma.

CORE actual joint finite-window coherence/heat/cross-band rotation-loss witness and scalar infinite-clock countermodel (not NS) warn that no universal decorrelation or unconditional compactness emerges just from these bookkeeping identities. The required proof must exploit additional actual joint physical compatibility, not give a new label to the same endpoint lower bound. Keep all adverse cases. **GLOBAL REGULARITY — OPEN.**
