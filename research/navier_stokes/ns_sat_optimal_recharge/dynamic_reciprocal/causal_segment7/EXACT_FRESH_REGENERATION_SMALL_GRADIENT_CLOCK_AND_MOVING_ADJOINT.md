# Actual fresh regeneration: arbitrarily small late gradient clock, moving anchors, and exact signed adjoint

DOKAZANO on one fixed smooth R³ ν>0 unforced history under hypothetical finite maximal T*. Exact fresh/old split of actual transport-diffusion, no NS restart, no future norm upper, no lower U assumed. Original clocks ∫Z,∫A/Z²,∫|Z′|/Z² finite on candidate by 457cfdd6. A=||Δu||²₂=||∇ω||²₂, Z=||ω||²₂, M=max past Z. No new D_h/J_E/A/¾D3.

## 1. True forcing in divergence form, including full pressure

Let Lν=∂t+u·∇−νΔ with actual full u. For total ω, Lνω=Sω=(ω·∇)u, and F_{ik}=u_iω_k gives fω=∂_k F_{ik} since div ω=0. Thus ∥F∥²₂≤||u||₆²||ω||₃²≤C Z^(3/2)A^(1/2). No assumption passive split ω_o separately divergence-free.

Likewise actual gradient tensor G=∇u, G_{ij}=∂_j u_i, obeys LνG=−G²−H_p. Exact divergence form fG=∂_k F_{ijk}, F_{ijk}=−u_i∂_j u_k−δ_{kj}∂_i p. The derivative of div u vanishes, and true H_p=∇²p reconstructed from full Reynolds pressure. Standard pressure-gradient multiplier ∇p=−(I−Leray)(u·∇u) exact and L² bounded; ||∇p||₂≤C||u||₆||∇u||₃≤C Z^(3/4)A^(1/4). Consequently ||F_G||²₂≤C Z^(3/2)A^(1/2), same true combined flux bound. This uses full shared physical source and divergence, not a stand-alone absolute forcing norm of H_p or G². No L∞ Leray. General vector/tensor f=div F below applies to either case. All signs retained up to optional Young.

Let X=ω or G, so ||X(t)||²₂=Z(t). Fix any actual late a before T*. Passive inherited X_o(t)=P(t,a)X(a) solves LνX_o=0 on actual drift; X_r=X−X_o=∫_a^t P(t,s)div F(s)ds, X_r(a)=0. Here P scalar transport diffusion componentwise. True passive energy ||X_o(t)||²+2ν∫_a^t||∇X_o||²=Z(a) exact. No claim independent X_r smooth dynamics, no future state reset.

## 2. Arbitrarily small fresh M-normalized gradient clock, all fixed late anchors

For positive scalar weight h(t), differentiate exact fresh gradient *production* energy
 (.5h||X_r||²)′ +ν h||∇X_r||² = −h⟨∇X_r,F⟩ + .5 h′||X_r||².
This is the actual signed contraction; source and diffusion can be combined before absolute:
 −ν||∇X_r||²−⟨∇X_r,F⟩=−ν||∇X_r+F/(2ν)||²+||F||²/(4ν).
This is a diagnostic passive-regenerated subequation, not another original pressure or D3 reaction credit.

Take h=M^-2, M locally AC nondecreasing. Exact
 (.5||X_r||²/M²)′ +ν||∇X_r||²/M² +(M′/M)||X_r||²/M² = −⟨∇X_r,F⟩/M² .
Use at most half of this identity's own ν term to bound flux. Since X_r(a)=0 and terminal/normalization terms nonnegative,
 ∫_a^b ||∇X_r||²/M² ≤ ν^-2∫_a^b||F||²/M² ≤ Cν^-2∫_a^b (A/Z²)^(1/2) Z^(1/2) dt.
Last integral tends to zero as a→T*, uniformly b<T*, by existing clocks. This is stronger than merely a finite clock with constants involving large inherited Z(a). At any true enstrophy record M=Z, so same arbitrarily small late bound on record subset with Z^-2. On off-record intervals M^-2≤Z^-2 applies to nonnegative quantities only; cannot replace denominators inside signed source integral by inequality.

## 3. Stronger all-history Z-normalized fresh smallness along fixed tail-minimizing anchors

Standard local H¹ strong continuation implies hypothetical finite maximal T* requires Z(t)→∞ as t→T*: if bounded along any sequence approaching T*, U≤U0 and uniform local H¹ lifespan gives extension. No assumed upper future norm; this is a necessary singularity condition, including U→0. For every a0 sufficiently late, choose one actual a≥a0 attaining minimum Z on [a0,T*) (continuous and diverges, hence attained). Fix this a for the whole following analysis, independent of final b. Then Z(t)≥Z(a) for every t≥a. This is an existence choice in a contradiction proof, not a causal numerical prediction or a reset. It does not assert such minima are records.

By passive energy ||X_o||²≤Z(a), actual ||X_r||²≤2Z(t)+2Z(a)≤4Z(t). Taking h=Z^-2 instead gives exact earlier equation with +(Z′/Z)||X_r||²/Z² on left; adverse normalization is bounded by 4|Z′|/Z². Thus
 ∫_a^b ||∇X_r||²/Z² ≤ Cν^-2∫_a^b (A/Z²)^(1/2) Z^(1/2)dt + 8ν^-1∫_a^b|Z′|/Z² dt.
Both right tails tend to zero uniformly b<T* as a0→T*. This proves genuinely arbitrary small fresh gradient clock on **all** late times along these fixed anchor choices. No requirement Z′≥0, enstrophy monotonicity, ν small, finite count of regenerations, or positive lower U. If U→0, all clocks still valid by small-product exclusion Z floor from 457cfdd6; no independent terminal-energy proof assumed. For arbitrary (not tail-minimizing) a, bound includes factor 1+Z(a)/inf_{t≥a}Z(t), potentially large; do not claim uniform smallness for arbitrary anchors.

For the previously genuine extreme regenerated donor gate (99635e30), actual cost ∫w U A_r√A/(D√Z)≤C∫A_r/Z² when D≥C w U√A Z^(3/2). The bound now tends to zero for fixed tail-minimizing a→T*, no inherited constant there. If shrink D by a fixed ε-factor, cost increases by ε^-1 while fresh clock still can be made small by fixed late anchor. This remains a selected extreme donor bound with its previously allocated pressure fraction only, not a proof overlapping low/intermediate regimes cover all high transport. Inherited constants may vary with a; fixed a for each desired smallness, never summing arbitrarily many inherited stocks.

## 4. Moving fresh/old anchors and exact Gram transfer

For actual locally AC a(t)≤t, define X_f(t)=∫_{a(t)}^t P(t,s)f(s)ds, X_old=X−X_f. Exact moving-time transfer B(t)=a′(t)P(t,a(t))f(a(t)); then LνX_f=f−B, LνX_old=B (for a(t)=t there is complete cancellation as X_f=0). This follows by Leibniz on smooth prefix. No monotone a assumption for identity. Gradient equations Lν∂_i X_f=∂_if−∂_iB−(∂_iu_j)∂_j X_f, and Lν∂_i X_old=∂_iB−(∂_iu_j)∂_j X_old. Same weight h as above. Write g_f=∇X_f,g_o=∇X_old. In .5h||g_f||²′ and .5h||g_o||²′, boundary contributions −h⟨g_f,∇B⟩ and +h⟨g_o,∇B⟩ do NOT cancel in general. But in cross h⟨g_f,g_o⟩′ contribution h⟨g_f,∇B⟩−h⟨g_o,∇B⟩ cancels exactly. Diffusion sum similarly −νh(||∇g_f||²+||∇g_o||²+2⟨∇g_f,∇g_o⟩)=−νh||∇(g_f+g_o)||²; no extra reserve from two diagonals. Transport strain and source also sum full actual gradient laws. Same formula for undifferentiated X. This is exact only with cross Gram; cannot claim positive separate fresh clock for moving a(t) without its transfer.

For arbitrary measurable partition of source times into overlapping windows a_i etc, weight partition unity preserves exact summed f and actual fields; differentiation of moving cutoffs yields opposite boundary transfer only for total sum (and full cross Gram for squared norms). Positive fresh clock of fixed late anchor is already enough to include all subsequent episodes; no need choose independent fresh resets per episode.

## 5. Exact fresh-window adjoint including endpoints and negative return measure

For observation g_t^* of actual regenerated pressure donor (07737984) or general fixed compact-prefix observation, β(t)=wξ U/(2ν²Z²) actual current coefficient, fresh J=∫_a^b β(t)⟨X_f(t),g_t^*⟩dt. Signed Fubini using exact P yields
 J=∫_a^b⟨f(s),Φ_b(s)⟩ds,
 Φ_b(s)=∫_s^b 1_{a(t)≤s} P(t,s)^*[β(t)g_t^*]dt.
Assume a(t)∈[a,t] for this full interval. The adjoint terminal is zero at b but no physical reset. Distributional −∂_sΦ_b−u(s)·∇Φ_b−νΔΦ_b equals β(s)g_s^* minus actual pushforward measure of P(t,a(t))^*β(t)g_t^* dt under s=a(t), on open interval (a,b). If a(t)=t contributes exactly cancellation of corresponding direct term. Constant a contributes only at initial boundary, accounted by original Fubini; no spurious interior forcing. Justification: distributional test and differentiate indicator 1_{s≥a(t)} wrt s; no monotonicity requirement, measure can have atoms from flat windows. Equivalent exact signed endpoint law via moving lower time derivative. If f=div F, pair integral −∫⟨F,∇Φ_b⟩, all pressure and Reynolds fluxes together. **No** drift-independent H¹ estimate for arbitrary backward gradient follows from heat L²→L∞ smoothing alone: differentiating adjoint produces actual ∇u terms. Earlier Nash heat estimate remains legal for scalar adjoint itself.

If comparing Z² and M² normalized signed adjoint observations, use actual β_Z and β_M separately. Their difference in reverse force β_Z−β_M paired with signed f is exact; not upper bounded merely because β_M≤β_Z. Likewise for weighted energy endpoint E, (.5(h_Z−h_M)||X_r||²)′ includes actual derivative (h_Z′−h_M′), which is fully known from Z′,M′, not necessarily favorable. The fixed tail-minimizing anchor proof above specifically controls the adverse derivative return and avoids this invalid comparison.

## 6. Status and remaining obstruction

This is real smallness of a fresh same-history gradient clock in full nonlinear 3D, via exact divergence structure and current physical normalization. The pressure force is included in fresh gradient-tensor equation; no artificial independence assumption. However, the remaining intermediate regenerated donor commutator and centered geometric coupling involve unbounded time-dependent spectral weights and can amplify a small gradient clock. No proof that all those weights are integrable, that a small fresh clock implies a small full signed PS net, or that fixed late inherited bounds can be reused across arbitrary anchors. Need actual signed combined pressure/transport/geometry upper bound as before. No new lemma presumed closed. GLOBAL REGULARITY — OPEN.
