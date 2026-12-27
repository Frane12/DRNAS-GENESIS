# Exact transfer from paid record entropy to critical and unweighted feeding

Status: PROVED exact whole-history identities, actual fast-record lower bounds and signed layer-cake redistribution. OPEN required upper estimate of critical/unweighted source, or actual temporal incompatibility; no new dissipation. Earlier density covariance/paid entropy note is prerequisite.

Let M=max_{τ≤t} Z(τ)>0, g=|ω|²/M on actual material labels, h(g)=g log(1+g/ρ*) with fixed positive density unit ρ*. Put H=∫h(g), S=H/M, D=(ν/M)∫h''(g)|∇g|_m², B=(2/M²)∫ h'(g)(p_st−ν|∇ω|²), p_st=ω·S_tensorω. The exact earlier ledger is
 S'+D+(M'/M²)∫[h(g)+g h'(g)] =B.
D≥0 and its integral is bounded by the existing weighted A/M² budget. The moving record term is nonnegative, finite cumulatively; S at growing record endpoints satisfies S≤3log(1+B_*M)/M and tends zero on diverging records. This does not mean H or MH tends to zero.

## Exact unweighting with all derivative and endpoint terms

Multiply by M and differentiate S=H/M:
 H'+M D+(M'/M)∫g h'(g)=M B.
Multiply by M again, using (MH)'=M H'+M'H:
 (MH)'+M² D+M'∫[g h'(g)−h(g)] = M² B.
The last bracket is EXACTLY g²/(ρ*+g)≥0. These equations hold a.e. on each smooth prefix for the full history, including falling Z, where M' may vanish. No restart, no assumed sign of B. The explicit integrated versions for any T are
 ∫₀ᵀ M B=H(T)−H(0)+∫₀ᵀ M D+∫₀ᵀ(M'/M)∫g h',
 ∫₀ᵀ M² B=M(T)H(T)−M0H(0)+∫₀ᵀ M²D+∫₀ᵀ M'∫g²/(ρ*+g).
All added integrals are nonnegative, but previous paid ∫D finite gives no bound after multiplication by M or M². Similarly S→0 at growing records does not bound H=MS (prior upper O(log M)) or MH (prior upper O(M log M)). Thus critical/unweighted feeding can persist while the normalized storage decreases or tends to zero; weighted algebra does not exclude it.

## Actual fast-record density mass and necessary critical source

At fast true record Z=M, M'≥σ ν^-3 M³ with σ>0, previous actual high threshold e=|ω|²/2>λ(M)=σ²ν^-6 M⁴/16 has volume |E|≥c_*σ²ν⁶/M³. On E, g>g_min=σ²ν^-6 M³/8. Therefore actual mass ∫_E g≥c_*σ⁴/8. Since h'≥log(1+g/ρ*),
 ∫g h'≥(c_*/8)σ⁴ log(1+g_min/ρ*),
 ∫g²/(ρ*+g)≥(c_*/8)σ⁴ g_min/(ρ*+g_min).
These lower bounds use actual fields and the previous exact stretching-based volume necessity. They do not assume any sustained high alignment, no arbitrary spatial concentration model.

Use in signed integrated unweighting:
 ∫₀ᵀ M B ≥−H(0)+(c_*/8)∫_{fast true records} σ⁴ log(1+g_min/ρ*) dlogM,
 ∫₀ᵀ M² B ≥−M0H(0)+(c_*/8)∫_{fast true records} σ⁴ [g_min/(ρ*+g_min)] dM.
These are necessary lower bounds of actual critical/logarithmic and unweighted net feeding, not upper estimates. Negative B contributions elsewhere are retained in the left side integral. An adaptive σ(L)>0, L=log(M/M0), e.g. 1/log(e+L), gives g_min proportional σ²M³ so log(1+g_min/ρ*) grows as 3L−2loglog(e+L)+constant on large records. Thus if fast records carry enough log growth, the critical lower integral grows at least by a weight of order Lσ⁴ per log record; unweighted lower by order Mσ⁴ when g_min≫ρ*. Slow records may instead carry all divergent growth.

Even comparing these weights to the existing slow-record metric lower cost e^-L/σ does not force arbitrary-partition divergence: for L>0,
 min(L σ⁴,e^-L/σ)≤L^(1/5)e^(-4L/5),
 min(e^L σ⁴,e^-L/σ)≤e^(-3L/5).
These integrable balances show that the current separate lower estimates cannot alone prove universal non-summability. The pressure and nonlinear redistribution must actually constrain the fast/slow sets or the production itself; no actual singular flow realizing the cheaper partition is claimed.

## Exact critical source and normalized covariance

For each smooth prefix, h'(0)=0 and h''≥0, so exact signed layer-cake, justified by positive/negative part integrability on that prefix:
 M B=(2/M)∫₀∞ h''(z) [∫_{g>z}(p_st−ν|∇ω|²)dx] dz.
This is logarithmically weighted superposition of actual high-amplitude net sources with thresholds e>Mz/2, since h''∼1/z for large z. It does not impose the sign of any selected level. A bound on B only provides another factor 1/M; recovering a selected threshold or the original alpha remainder from this superposition is not justified.

At true records g=ρ=|ω|²/Z, M'/M=Z'/Z=2k̄, f=(p_st−ν|∇ω|²)/Z, C=∫h'(ρ)(f−k̄ρ), B_b=∫ρh'(ρ). Then
 M B=2C+2k̄ B_b,
 H'+M D=2C.
The necessary lower bound of MB includes actual mean amplification 2k̄ B_b and does not by itself prove a positive regenerated covariance. Even bounded/negative covariance can be compatible with positive MB while S→0. The earlier exact covariance law identifies the remaining centered pressure, strain and diffusion interaction; no bound on its critical signed integral is supplied by the paid weighted entropy. Off-record, correct g=(Z/M)ρ must stay in the full-history ledger, not replaced by ρ.

Therefore the exact passage exposes additional positive drift and derivative terms instead of eliminating them. A genuine absolute dynamical incompatibility would require further causal sign/integral constraints on the same nonlinear covariance and threshold migration, or proved matching transfer into the original I_b/L−I_rem. None is established by this unweighting. Existing J_E/A and 3D3/4 remain untouched. GLOBAL REGULARITY — OPEN.
