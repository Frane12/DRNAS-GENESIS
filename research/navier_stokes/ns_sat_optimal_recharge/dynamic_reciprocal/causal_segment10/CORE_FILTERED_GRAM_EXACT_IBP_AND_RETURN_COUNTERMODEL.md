# CORE: exact filtered Gram double-time integration by parts and rapid-return compatible proxy

28 Dec 2026. **PROVED exact per-frequency identity and independent near-strip/activation audit; synthetic scalar/curve countertests only.** No new viscosity or J_E/A debit; 3/4 D3 untouched. GLOBAL REGULARITY — OPEN.

## 1. Actual filtered velocity and joint cutoffs

On a real complete stage I=[a,b], record M, fixed causal band B, H_s=e^(−νL(b−s)), smooth fresh receiving mask χ_f as in CORE_JOINT_HEAT_ANGULAR_MIGRATION_AND_COHERENCE.md, define
Y_f(s)=∇H_s χ_f(L,s)P_Bu(s).
Then the exact derivative is
Y_f′=∇H_s χ_f P_B N + D,  D=∇H_s (∂sχ_f)P_Bu.
This uses H_s′=ν L H_s and the unforced full Leray equation. It includes the actual smooth moving mask derivative, not just a differentiated frozen mode. For the actual Q* projected force with low cutoff disjoint from B, the mild source differs by the signed orbit correction h_L u_B as already proved; derivatives of Q* must remain if differentiating Q*N instead. We use Y_f, not an arbitrary terminal vector.

Choose fixed stage low threshold Λ≤min(a_j/2,C[(M/U_j)/(Z0/U0)]^(2/5)) and heat age L_j=1+(1+ε)log X_j, X=M/Z0, ε>0. These gates are jointly admissible. In particular P_L fixed within each stage has no moving derivative; the smooth χ_f has actual derivative |χ_f′|≤Cνλ/L_j supported at age≥L_j. All actual receiver modes satisfy λ≤b_j^λ≤C M² from the existing record barrier.

Independently audit the parent's count-free time norm estimates. For any stage source g(s)=∇H_s P_B N(s) (or replace N with Q*N by contraction), with a_j^clock=∫||N||²/Z², Z≤2M,
(1/√M)∫||g||≤2√(M a_j^clock) [∫_0^(b−a) sup_(λ∈B) λ exp(−2νλτ)dτ]^(1/2)
≤C√(M a_j^clock(1+logX_j)).
The final integral is bounded by using min(b_j^λ,(2eντ)^−1) and finite horizon T. For its old masked counterpart O, age≥L_j gives ≤C√(M a_j^clock)e^−L_j(1+logX_j) (a possible factor sqrt(L_j log X_j), of same order). For the actual orbit correction c(s)=h_L ∇H_s χ P_Bu, |h_L|≤C √M by the cutoff, so
(1/√M)∫||c|| ≤ C ∫√Z exp(−ν a_j^λ(b−s))ds ≤C√(U_j E_j/M),
E_j=∫ Z, a_j^λ=M/(4U_j). For mask migration,
(1/√M)∫||D||≤C(ν/L_j)∫ sup_B λ exp(−νλτ)1_(νλτ≥L_j)dτ
≤C e^−L_j log_+(ν b_j^λ T/L_j)≤C e^−L_j(1+logX_j),
since x e^−x decreases for x≥1. No pointwise lower U. All gates share the same record clock. Products of these absolute time-norm bounds control lag-masked cross terms for any bounded contraction multiplier; their harmonic weighted sums are finite: for c*g use w_j sqrt(U_j E_j a_j^clock(1+logX_j)) and Cauchy over ∑E,∑a; for O*g use w_j M a_j^clock e^−L_j(1+logX_j)^(3/2), bounded coefficient with the chosen L_j; for D*g use w_j e^−L_j sqrt(M a_j^clock)(1+logX_j)^(3/2), summable by Cauchy and geometric M. Diagonal low/old/migration combinations follow from the same bounds; no separate physical budget. This is a joint admissibility check, not an independent extra payment of the already removed terms.

## 2. Exact double-time integration by parts

At a fixed spatial Fourier k in B, Y(s)=Yhat_f(k,s) is a complex vector; use the real inner product Re(x·conj y). For any smooth real even lag profile m(s−r) (k-dependent but fixed along s,r except through lag), let
G_m(k)=∫_a^b∫_a^b m(s−r) Re<Y′(s),Y′(r)> ds dr.
Set Z_Y(s)=Y(s)−Y(a). This subtraction is merely an exact algebraic reference at the original stage start, not a velocity reset; Y(a) need not vanish. Integrating s and r successively and using parity m′ odd:
G_m = m(0)||Y(b)−Y(a)||²
+2∫_a^b m′(b−r) Re<Z_Y(b),Z_Y(r)> dr
−∫_a^b∫_a^b m″(s−r) Re<Z_Y(s),Z_Y(r)> ds dr.
All four corner terms involving Z_Y(a)=0 vanish because of the subtraction, leaving the true b corner. Rewrite every inner product using the exact square difference identity D(s,r)=||Y(s)−Y(r)||². Since ∫_a^b m″(s−r)dr=m′(s−a)+m′(b−s), the exact endpoint and relative form is
**G_m=m(b−a)D(b,a)−∫_a^b m′(b−r)D(b,r)dr−∫_a^b m′(r−a)D(r,a)dr+(1/2)∫_a^b∫_a^b m″(s−r) D(s,r)dsdr.**
It keeps both initial and terminal actual displacements and all time differences. If m rises monotonically with positive lag, the two edge terms are nonpositive, while m″ generally changes sign and its interior term cannot be called negative. There is no universal dropping of this signed contribution. For a sharp intermediate-lag cutoff m=1_(|lag|>δ), the simple exact formula avoiding distributions is
G_m=2∫_(a+δ)^b Re<Y′(s),Y(s−δ)−Y(a)>ds
when b−a>δ, otherwise zero. If using the double IBP with sharp m, m′ and m″ are distributions, with actual δ/δ′ contributions (not identically zero). Smooth profiles avoid this ambiguity.

All derivatives of Y include χ_f′ through section 1. A smooth age-defined actual support start a_f(k) may occur after a; one may use the full stage a with Y=0 where χ_f=0. If separately choosing a_f as boundary, its actual Y value (zero only at the genuinely vanishing mask, not a generic start) and crossing contributions must be retained. No unaccounted diagonal term: the smooth full-square IBP has the m(0) corner above, and hard-mask formula contains the exact integration limits.

## 3. Independent audit of the near-lag edge and interior cost

Choose an even smooth m=0 for |lag|≤δ_k, m=1 for |lag|≥2δ_k with fixed positive δ_k=Λ_time/(Mλ). Derivative bounds |m′|≤C/δ, |m″|≤C/δ² supported within δ≤|lag|≤2δ. For every actual differentiable Y,
D(s,r)≤|s−r|∫_between ||Y′(t)||²dt.
Thus each edge integral of |m′|D≤C δ∫||Y′||². Indeed its lag is at most 2δ, edge length Oδ, and the bound integrates a subset of the full action. For interior, fixed ℓ>0,
∫_a^(b−ℓ) D(t+ℓ,t)dt≤ℓ²∫_a^b||Y′||²dt,
by time Fubini with each t' counted at most ℓ. Integrating over the Oδ support of m″ gives
∫∫ |m″|D≤Cδ∫||Y′||².
The corner factor loss |1−m(b−a)|D(b,a) is zero unless b−a<2δ, and then ≤2δ∫||Y′||². These inequalities are exact consequences of actual Y, including arbitrary returns, no finite episode assumption.

Divide by M and integrate over k. For the N part of Y′, δ λ/M=Λ_time/M² and H²χ²≤1 gives cost ≤C Λ_time a_j^clock. For migration, |χ′|≤Cνλ/L, support age≥L:
(δ/M) ∫ |√λ Hχ′ û_B|²≤C Λ_time ν² e^−2L/(M² L²) ∫ λ²|û_B|² .
Integration in k,t gives A_B clock bounded by b_j^λ E_j≤C M² E_j, so migration cost summable ≤C Λ_time ν² e^−2L E_j/L². Use ||Y′||²≤2 times the sum; no sign assertion about cross terms. Thus all the m′ edges, |m″| interior, and missing corner incurred by this narrow smoothing are absolutely paid on all actual stages (fixed Λ_time, or true summed coefficient). This is an independent confirmation of the parent's filtered IBP estimate.

Consequently normalized intermediate-lag G_m differs from the true filtered endpoint displacement squared/M by a summable amount, and cannot be made small by a formal IBP rearrangement alone. The genuine causal endpoint lower from the earlier record proof persists after old/low/migration removal. One would need a further actual dynamical upper on that endpoint displacement or on a quantitatively wider two-time penalty; the narrow IBP is an exact reduction, not a regularity proof.

## 4. Synthetic ramp and returning angular curve compatible with filtered bounds

To test the algebra without claiming an NS solution, take formal geometric records M_j=2^jM0, durations Δ_j=d M_j^(-3/2), λ_j=M_j^(3/2), νd≤1/10; let θ=(t−a)/Δ_j. This lies in the same formal transition receiver range as CORE_COHERENCE_SUBSEQUENCE_FINITE_CLOCK_COUNTERMODEL.md: λ_j≫Λ_j~(M/U)^.4 for U bounded, λ_j≤C M², age≤νd<L_j so χ_f=1. Use real two-dimensional receiving Hilbert vectors
Y_j(t)=√M_j[θ e1 + ε_j sin(2π n_j θ)e2],   ε_j=1/(2π n_j),
where n_j can grow arbitrarily with j. The pure ramp case deletes the second term. The relative oscillation returns exactly to zero at both endpoints, has order-one total scaled angular variation, and its diameter in normalized displacement is O(ε_j)→0. Total normalized endpoint displacement squared is exactly 1, all signed cross-time contributions included. The norm satisfies ||Y_j||²≤M_j(1+ε_j²)≤2M_j, and normalized derivative ||Y_j′||/√M_j≤√2/Δ_j. Its exact full time Gram is endpoint displacement 1 after normalization, while the near-lag absolute strip cost is at most C δ/Δ_j, with δ=Λ_time/(M_j λ_j), so δ/Δ_j=Λ_time/(d M_j)→0. Hence signed intermediate Gram tends 1 on every subsequence, whether there are no returns (pure coherent ramp) or arbitrarily many returns in the orthogonal component. Positive and negative temporal interference of the latter cancels in the full endpoint; the entire ramp remains. A negative relative derivative square from rapid returns does not dominate the positive common source by itself.

For a formal scalar heat channel, set u_B=H_s^−1 Y_j/√λ_j. Then λ_j ||u_B||² ≤2M_j for large n_j and small fixed νd: use θ≤1, e^(2νd(1−θ))θ²≤1 (its derivative in θ is nonnegative for νd≤1) and ε_j² bounded. Its formal regenerated force is f=H_s^−1Y_j′/√λ_j and ∫||f||²/Z²=O(1/M_j) whenever the separate formal scalar moment timeline Z~M_j is used. Thus the original finite-clock model and its scales are compatible with uniformly positive intermediate endpoint action; the exact filtered IBP identities are satisfied by the proxy. This example does **not** solve any coupled NS velocity-force system, does not identify a common Leray-projected quadratic force for the chosen curve, and does not construct an infinite true singular history. It only rules out closing the open physical step from the filtered norm/variation/near-strip estimates alone. The prior true local coherence and high-projection loss witnesses remain the relevant actual NS adversaries.

GLOBAL REGULARITY — OPEN. No further dissipation debit.
