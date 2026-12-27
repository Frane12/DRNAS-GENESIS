# Material stretching, interparticle diffusion and concentration migration: exact record threshold ledger

Status: PROVED material and weak threshold identities, genuine necessary fast-record normalized high-amplitude production, and precise two-clock obstruction. OPEN uniform signed bound of that production and global regularity. Existing J_E/A and 3D3/4 untouched.

Use raw U=||u||²,Z=||ω||²,A=||∇ω||²,P=∫ω·Sω, Z'=2(P−νA), U'=-2νZ. On smooth finite prefixes X(a,t) is the material flow, F=∇_aX, detF=1, metric m=F^(-1)F^(-T). Matrix S is physical rate of strain. To avoid confusion, denote running enstrophy record by M=max_{τ≤t} Z(τ)>0, distinct from material metric m.

## Exact material interparticle equation

Let Ω(a,t)=ω(X(a,t),t), z=F^(-1)Ω, e=|Ω|²/2. Since D_tω=(∇u)ω+νΔω and F'=∇u(X,t)F,
 z_t=ν F^(-1) div_a(m∇_a(F z)),
 e_t=Ω·S(X,t)Ω−ν m_ij∂_iΩ·∂_jΩ+ν div_a(m∇_a e).
The diffusion in z retains both evolving F and m inside the original operator, not a local damping of z. The energy e is also 1/2 zᵀ FᵀF z, with its metric time derivative giving precisely Ω·SΩ. Pressure enters through the true S evolution D_tS=−S²−Ω_rot²−H_p+νΔS (rotation tensor Ω_rot), not as an additional independent source in e_t.

For any smooth spatial mask w(a,t), AC in t, with integrable terms and controlled boundary terms (compact support, or justified limit), exact
 d/dt∫w e da
 =∫w_t e+∫w Ω·SΩ−ν∫w m_ij∂_iΩ·∂_jΩ−ν∫∇_a w·m∇_a e.
Alternatively the last term is ν∫e div_a(m∇_a w) if the integration by parts is justified. Time AC alone is not enough to define arbitrary spatial diffusion interface flux; use smooth approximations with proved limits for nonsmooth ownership. For Eulerian masks the pulled-back derivative w_t is D_t of the Eulerian mask, so migration is explicit.

## Moving convex threshold, including nonregular levels

Let λ(t)>0 be AC on the prefix and h=(e−λ)_+. Choose smooth convex β_ε approximating positive part, β_ε'=0 for argument≤0, =1 for argument≥ε. The exact chain rule yields distributional positive measure
 μ_λ = weak limit β_ε''(e−λ) ∇e·m∇e da dt ≥0,
with uniqueness from the chain rule identity. On compact smooth prefixes it is locally finite by the bounded source and distributional divergence/time terms; positive distribution is a Radon measure. This defines the diffusion level contribution without assuming regular levels. For regular levels it equals the appropriate coarea surface density; no such regularity is needed. The a.e. time/space chain rule uses 1_{e>λ}; on the equality set the derivative of e−λ is zero a.e. wherever required.
The exact weak weighted law, integrated over time if needed, is
 d/dt∫w h da
 =∫w_t h+∫w 1_{e>λ}[Ω·SΩ−ν m_ij∂_iΩ·∂_jΩ−λ']
   −ν∫∇w·m∇h−ν∫w dμ_λ/dt.
The last notation denotes the time-integrated measure, not an assumption of pointwise density. For w≥0 it is a nonpositive contribution. For w=1 and full space, exhaust cutoffs with the finite smooth-prefix norms; no boundary term at infinity remains under those assumptions. All terms are actual signed. A complete partition Σ_j w_j=1 applied to identical h cancels the sums of w_j,t h and ∇w_j·m∇h exactly, including internal transfers before estimates. Distinct thresholds/densities give corresponding true differences of h and its diffusion flux, not interchangeable cancellation. Countably many masks require justified convergence; finite partition identities alone do not ensure it.

Physical stretching is related to available metric action by
 |∫w 1_{e>λ} Ω·SΩ da dt|
 ≤(∫|S(X,t)|² da dt)^(1/2) (∫w² 1_{e>λ}|Ω|⁴ da dt)^(1/2).
The first factor has the already-known energy bound, since metric speed squared is 4|S|². The critical amplitude factor is not controlled by that bound. Therefore geometry plus changing membership is not sufficient by itself.

## Genuine fast-record threshold and actual active mass

Let C_P be a fixed bound |P|≤C_P Z^(3/4)A^(3/4). On Z'≥0 this gives A≤C_P⁴ ν^-4 Z³. Fix σ>0 (or a positive deterministic function of log M with conditions below). Define monotone record threshold
 λ(M)=σ² ν^-6 M⁴/16.
At true fast increasing record t with Z=M and M'=Z'≥σ ν^-3 M³, we have P≥σ ν^-3 M³/2. The low threshold portion e≤λ obeys
 |∫_{e≤λ} Ω·SΩ|≤||S||₂(∫_{e≤λ}|Ω|⁴)^(1/2)≤M sqrt(λ)=σ ν^-3 M³/4.
Thus signed high stretching on E={e>λ} is ≥σ ν^-3 M³/4. Sobolev gives ∫_E |S||Ω|²≤C_* A^(3/2)|E|^(1/2), where C_* can be taken as C_S³/sqrt(2) with the common Sobolev constant. Hence
 |E|≥σ² ν⁶ M^-3 /(16 C_*² C_P^12)=c_* σ² ν⁶/M³.
Also Markov |E|≤M/(2λ)=8 σ^-2 ν⁶/M³. These are actual high vorticity threshold volumes on fast records, not an assumed material parcel or fixed volume. X preserves volume, so E in Eulerian or Lagrangian labels has the same measure.

For constant σ and running M, λ'≥0 globally, =0 a.e. where M'=0; on fast record
 λ'|E| =4λ(M'/M)|E|≥(c_*/4)σ⁴ M'.
Upper bound λ'|E|≤2M' follows from Markov. Thus the actual threshold migration debit has a quantified lower cost on fast records and no rebate from falling Z. This is a true storage threshold term, NOT new physical dissipation.

Let H_λ=∫(e−λ)_+ da; 0≤H_λ≤Z/2≤M/2. The exact whole-history signed ledger becomes
 d(H_λ/M)/dt = [P_high−ν A_high]/M − ν μ_λ(total)/M
                −λ'|E|/M−M'H_λ/M²,
 P_high=∫_{e>λ} Ω·SΩ, A_high=∫_{e>λ}m_ij∂_iΩ·∂_jΩ.
All last three terms are nonpositive for monotone λ,M. Consequently
 ∫₀^t (P_high−ν A_high)/M dτ
 ≥(c_*/4)σ⁴∫_{fast true records up to t} dlog M −1/2.
No assumption of disjoint favorable episodes or future reversal, no reset, actual high net source retains both stretching and viscosity once. If infinitely much log-record growth occurs on these fast records, the normalized high net physical source must diverge. This is a rigorous necessary non-summable production statement, not an upper bound or contradiction. It cannot be counted against an original reserve without proved ownership transfer. Slow records might carry all divergent log growth.

## Adaptive threshold and precise fast/slow obstruction

Set L=log(M/M0), σ=σ(L)>0, λ=ν^-6 M⁴ σ(L)²/16. Then
 λ'/λ=(4+2σ_L/σ) M'/M.
For σ(L)=1/log(e+L), this factor is at least 4−2/e>0, so λ monotone, no rebate on declining Z. Fast mask uses current σ(L). The same high-volume bound and weighted ledger give λ'|E|/M≥c σ(L)^4 M'/M there, with c>0 independent of record, because the logarithmic derivative factor stays above a positive constant. The whole integral ∫₀^∞σ(L)^4 dL diverges for this choice. It does NOT prove divergence restricted to fast mask.

On slow increasing records 0<M'<σ(L)ν^-3 M³, the existing energy/metric clock only guarantees
 ∫_slow Zdt≥ν³/M0 ∫_slow e^-L/σ(L) dL.
For σ=1/log(e+L), even the latter integral over the entire record axis is finite. More generally the two available necessary per-log-record lower weights (up to fixed constants) are fast σ⁴ and slow e^-L/σ. For every σ>0,
 min(σ⁴,e^-L/σ) ≤ e^(-4L/5),
by balancing at σ=e^-L/5. Thus these two lower bounds alone cannot force a divergent cost for arbitrary fast/slow partition of an unbounded record axis. Choosing a different damping threshold does not solve this deficiency without an additional true temporal relation selecting or coupling the masks. This elementary limitation does not assert existence of an actual NS solution following the cheaper partition.

Actual missing step: a uniform signed upper bound of the high net physical source plus an order-independent link to slow-record histories, or stronger full pressure/deformation/diffusion necessity, derived from the same fluid. The metric bank remains finite but critical amplitude, migration and pressure coupling remain unresolved. No monotonicity of Q, concentration, or separate sources is assumed. GLOBAL REGULARITY — OPEN.

## Full high-stretching evolution and actual pressure-boundary transfer

In Eulerian coordinates put p_st=ω·q, q=Sω, F_tensor=∇p_NS⊗ω+2νΣ_j∂j u⊗∂jω. Exact full NS equations D_tω=q+νΔω and D_tq=νΔq−div F_tensor imply
 D_t p_st=|q|²+νΔp_st−2ν∇ω:∇q−ω·div F_tensor.
Let ψ_ε(e−λ) be a smooth increasing approximation to the high indicator, P_ε=∫ψ_ε p_st dx, with λ running from the actual initial M(0) onwards, never reset. Then
 P_ε'
 =∫ψ_ε(|q|²−2ν∇ω:∇q)+∫∇(ψ_ε ω):F_tensor
   −ν∫∇ψ_ε·∇p_st
   +∫ψ_ε' p_st[p_st−ν|∇ω|²+νΔe−λ'].
Here ∫∇(ψ_εω):F_tensor includes actual pressure/mixed diffusion boundary ψ_ε'(ω⊗∇e):F_tensor. Integrating the +νψ_ε' p_st Δe term by parts combines the moving diffusion terms to
 −2ν∫ψ_ε'∇e·∇p_st−ν∫ψ_ε''p_st|∇e|².
Thus pressure redistribution, stretching variance, viscosity and moving threshold have exact signed co-evolution. A sharp indicator time derivative cannot be claimed by assuming ψ_ε'' is a positive finite measure or regular levels. For each fixed ε identity valid; the original high indicator remains defined by direct time integral where integrable on prefixes. Both positive and negative P_ε contributions persist through all history.

For h=(e−λ)_+ the product ledger ∫h p_st has the analogous exact weak formula with ψ=h, ψ'=1_{e>λ}, and −νp_st μ_λ in place of the last level second derivative. Even though μ_λ≥0, p_st has either sign, so this is not universal damping. This product contains an extra amplitude factor; it must not be identified with the original P_high/M. It only records the precise forcing structure.

## Existing weighted coarea budget (one ownership only)

Optimize 2C_P Z^(3/4)A^(3/4)−νA ≥? its upper maximum is (27 C_P⁴/16)ν^-3Z³. Hence
 Z'+νA≤(27 C_P⁴/16)ν^-3Z³.
Divide by running M² and use Z³/M²≤Z and exact
 −Z'/M²=−(Z/M²)'−2ZM'/M³.
Integrating on any smooth prefix gives
 ν∫A/M² dt≤(27 C_P⁴/16) U0/(2ν⁴)+1/M0.
No factor of this existing energy-derived estimate is counted as a new D3 contribution.

For scalar v=|ω|, |∇v|²≤|∇ω|² a.e., and the coarea formula on prefixes gives
 ∫|∇v|² dx=∫₀^∞dℓ ∫_{v=ℓ}|∇v| dH².
Equivalently e=v²/2,
 ∫₀^∞ dλ/(2λ) ∫_{e=λ}|∇e| dH²
 =∫_{e>0}|∇e|²/(2e) dx≤A.
The equality is an all-level integral; any exceptional levels are irrelevant to that Lebesgue integral. In material labels, volume preservation gives the equivalent expression with level density
 ∇_a e·m∇_a e / |∇_a e|
integrated over material level e=λ, and zero on undefined gradient-zero portions according to coarea. Thus the all-level weighted ν/M² cost is finite uniformly through the actual history. This does not give a trace bound at an arbitrary selected moving level λ(M), which is measure zero in the all-level λ integral. Nor can M⁻² be silently upgraded to M⁻¹ or unweighted critical production.

For the original high source /M, even retaining sign until the final Cauchy step, an absolute estimate would require ∫∫_{e>λ}|ω|⁴/M². GN gives at best from full fields
 ||ω||₄⁴/M²≤C (A/M²)√(ZA),
with uncontrolled extra critical amplitude √(ZA). The true high-pressure-boundary contractions above are signed but no exact cancellation has been shown to remove that factor. Fast-record necessary lower production and the finite weighted coarea clock therefore remain compatible. This is the actual missing bound, not a substitute open criterion presented as closure.
