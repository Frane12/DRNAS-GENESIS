# Causal high-orthogonal closure attack: off-record return time, enlarged low gate, aged adjoint sector, and terminal-window condition
28 Dec 2026. **PROVED partial sectors** and a strict conditional necessary gate; not proof of global regularity. Same actual velocity-adjoint history of 7f2194a, 3e834f7 and 5c470b1. No physical viscosity or J_E/A is spent twice; 3/4 D3 untouched.

## 1. A direct, larger low-projection gate using the actual H¹ overlap

For complete first passages I_j=[τ_j,b_j^t=τ_{j+1}], Z(τ_j)=M=2^jZ₀, Z(b_j^t)=2M, U_j=U(τ_j), Z≤2M throughout the interval. Use the actual new velocity e=P_B u(b_j^t)−exp(−νLΔ_j)P_Bu(τ_j) with fixed actual receiver band B={a_j<λ≤b_j^λ}, a_j=M/(4U_j), as in 7f2194a. Define H_s=exp(−νL(b_j^t−s)), Φ=L H_s e/M, I_j=||∇e||²/M ∈[κ²,(√2+1)²], κ=√(3/2)−1, h=<Φ,u>/U, q=Φ−hu. Retain the symmetrically projected nonlinear N=−Π div(u⊗u)=Π(u×ω). Full energy neutrality <N,u>=0 only.

Select any low threshold Λ(s)<a_j (squared frequency), v=P_{λ≤Λ(s)}u. The actual extra low projection of q removes βv with β=−h whenever v≠0, since <Φ,v>=0, and gives Q_uv=q+h v=Φ−h(u−v). The signed correction is −h F_L, F_L=<N,v>, so <N,q>=<N,Q_uv>−h F_L. Never assume F_L=0. When v=0 the same formula holds with F_L=0 irrespective of any quotient. Use the direct pointwise estimate, not the derivative of a moving projector.

The previous absolute-correction Fourier bound ||P_L N||≤U Λ^(5/4)/(π√10) is exact with full donors. Instead of the global L² overlap, start with the actual adjoint H¹ overlap:
|<Φ,u>| = |<∇H_s e,∇u>|/M ≤ √(I_j Z/M) r_j(s),
r_j(s)=||∇H_s e||/||∇e|| ≤ exp(−ν a_j(b_j^t−s)).
Then Cauchy in the low receiver gives
|h F_L| ≤ [√I_j/(π√10)]√(Z/M) r_j(s) Λ(s)^(5/4) √U_L(s).
Here U cancels exactly, U_L≤U≤U₀; no positive lower energy. This is valid for actual fixed, adaptive or discontinuous low cutoffs disjoint from B, no count of switches. No moving-stock derivative was introduced.

Already, on arbitrary actual measurable sectors where
Λ(s)≤Λ_* [(M/Z₀)(Z/Z₀)]^(2/5), and Λ(s)≤a_j/2,
one has |h F_L|≤C Z by r≤1. On record contact or comparable Z≈M, this permits Λ~M^(4/5), and for Z≥const·M^(1/4) it admits Λ~√M (with data units).

## 2. Causal diffusive control throughout even deep off-record intervals

On every smooth stage, the standard full enstrophy inequality gives Z′≤K_ν Z³, K_ν=Cν^−3>0, by |<N,Lu>|≤C Z^(3/4) A^(3/4) and Young applied against the actual enstrophy viscosity. We use this established local differential inequality, not a second subtraction of physical viscosity. Integrate the reciprocal squared Z from any actual s to the *actual* future first passage b_j^t:
b_j^t−s ≥ [Z(s)^−2−(2M)^−2]/(2K_ν).
It remains true if Z falls, reactivates or has any number of intermediate excursions; Z≤2M. This connects off-record deficit to minimal remaining physical time, not an assumption of minimum episode length.

Because a_j≥M/(4U₀), define d=ν/(8U₀K_ν)>0. Then
r_j(s)≤exp(d/(4M)) exp(−d M/Z(s)²).
Consequently
|h F_L|/Z ≤ [(√2+1)√U₀/(π√10)] Λ(s)^(5/4) M^−1/2 Z^−1/2 exp(d/(4M)) exp(−d M/Z²)
≤ C(u₀,ν) Λ(s)^(5/4) M^−3/4.
For the last step use y=Z/√M and sup_{y>0} y^−1/2 exp(−d/y²)=(4ed)^−1/4, M≥Z₀; all constants explicit. In particular choose any actual threshold Λ(s)≤min(a_j/2, Λ_* (M/Z₀)^(3/5)) on the entire stage. This proves the unweighted absolute bound
Σ_j ∫_{I_j}|hF_L| ds ≤ C(u₀,ν,Λ_*) ∫₀ᵀ Z ds ≤ C U₀/(2ν).
It strictly extends the previous cutoff Λ~M^(2/5) at critical harmonic weight and exceeds the requested fixed Λ~√M on all sufficiently large complete record stages. The cap a_j/2 is eventually inactive as M→∞ since U_j≤U₀. Near the terminal crossing the estimate does not require decay of r: the denominator Z is already favorable. In a deep off-record excursion it is precisely the time required to rebuild the future record that damps the high adjoint.

For finite prefixes use all completed first-passage stages; an incomplete last stage has no future-doubling adjoint endpoint defined and is not promoted to a complete one. On a hypothetical singular infinite-stage branch the disjoint complete I_j cover [0,T*) after the initial level. No assumption of regularity through T* is made.

Preserve ALSO the actual heat-loss gate of 5c470b1: Σ w_j² Λ_j^(5/2) δ_j/M_j<∞, δ_j measured from e, w_j=1/(1+j log 2). For example Λ_j≤Λ_* X_j^(2/5) δ_j^(−2/5), X_j=M_j/Z₀, admits larger cutoffs when actual δ_j is small. This is an alternative owner, not additive. One may partition stages/times according to which gate is used (or use the larger cutoff on the corresponding admitted selector) without spending the same correction twice. The direct bound above needs no assumption δ_j→0 and has not discarded it in the sharper sum. Stronger independent adaptive choice can retain r_j(s), U_L(s) in section 1 before estimating.

## 3. Old versus genuinely fresh high adjoint contributions

On each same completed stage define L_j=1+0.5 log X_j. In Fourier split the *actual* Φ=Φ_old+Φ_fresh, with old mask 1_{νλ(b_j^t−s)≥L_j}. A smooth transition mask χ_old supported where νλ(b_j^t−s)≥L_j and equal 1 beyond 2L_j is also allowed, with χ_fresh=1−χ_old. No donor convolution or pressure projection is truncated; only actual receiving action is split.

Let Q=Proj_{v^perp} Proj_{u^perp} (rank-one L² orthogonal projections composed, norms ≤1; when v=0 use identity). QΦ=Q_uv in section 1 when low disjoint; QΦ_old and QΦ_fresh sum to QΦ exactly. For old modes directly integrate the backward heat kernel:
∫_{I_j} Z²||QΦ_old||² ds
≤4 ∫_{I_j} ||L H_s e χ_old||² ds
≤(2 M I_j/ν) min(δ_j, exp(−2L_j)).
Indeed for each λ>0 the truncated heat integral over νλ(b_j^t−s)≥L_j is bounded by λ|e_hat|² exp(−2L_j)/(2ν); the full heat integral is λ|e_hat|²(1−exp(−2νλΔ_j))/(2ν). Either global bound holds; no independent double use. Thus Σ w_j²∫Z²||QΦ_old||² ≤ C Z₀ Σ w_j² <∞. Combining once with the already finite donor clock Σ∫||N||²/Z², Cauchy–Schwarz proves
Σ w_j∫ |<N,QΦ_old>| ds <∞.
We have removed a **real aged high time-frequency receiving sector**, not just a cutoff in amplitude. It even admits unweighted summation of its absolute action if L_j=1+(1/2+ε)log X_j with ε>0. Choose one scheme only.

Exact cumulative decomposition:
Σ w_j I_j = Σ w_j∫<N,QΦ_fresh> + Σ w_j∫<N,QΦ_old> − Σ w_j∫h F_L.
The last two are now absolutely bounded. A hypothetical infinite true record branch thus requires divergence to +∞ of the **remaining fresh high, doubly projected, signed action**. With sharp mask the remaining Φ modes satisfy νλ(b_j^t−s)<L_j, or <2L_j for smooth mask. This is a genuine causal localization in time and frequency. No proof of control of that fresh action is claimed.

## 4. Full signed moving-mask and projection evolution

To track a transition and extreme fresh split, take χ_T+χ_X=χ_fresh, e.g. a smooth actual threshold in λ; retain χ_old+χ_T+χ_X=1. Define Φ_i=χ_i(L,s)Φ, q_i=QΦ_i. On smooth nondegenerate projector intervals (u, v nonzero; formula with Q_v=Id on v≡0 sectors),
(Φ_i)_s=ν L Φ_i+(∂sχ_i)Φ,
(q_i)_s=Qν L Φ_i+Q(∂sχ_i)Φ+Q_s Φ_i.
For P_f^⊥=Id−f⊗f/||f||² as an L² rank-one projection,
(P_f^⊥)_s=−(f_s⊗f+f⊗f_s)/||f||²+(2<f_s,f>/||f||⁴) f⊗f.
Q_s=(P_v^⊥)_s P_u^⊥+P_v^⊥(P_u^⊥)_s, u_s=N−νLu. For smooth low Fourier multiplier P_L(s), v_s=P_L N−νLv+(P_L)_s u. Full Leray N includes nonlinear pressure. Sharp masks are only differentiated in a justified distributional/moving-boundary form, with all jumps retained; the absolute estimates above avoid this derivative and hold across switches and zero v by pointwise contraction. No boundedness of these quotient derivatives through v→0 is assumed.

Exact signed Gram evolution of the real geometric stocks:
d[Z²<q_i,q_k>]/ds
=2ZZ′<q_i,q_k>+Z²[<(q_i)_s,q_k>+<q_i,(q_k)_s>].
Retain all i,k cross terms; sum of χ_i derivatives is zero, so migration is internal in the total q and does not create physical dissipation. For disjoint orthogonal receiving bands before the low projection, <P_u^⊥Φ_i,P_u^⊥Φ_k>=−<Φ_i,u><Φ_k,u>/U for i≠k. Consequently projected-component budgets cannot in general be bounded by the total squared norm separately: cross terms may cancel. A universal instantaneous geometric brake is not established by this equality.

## 5. Stronger composite condition: a rigorous terminal-window sufficient sector

Let A_clock,j=∫||N||²/Z², D_j=∫ A/Z², E_j=∫ Z, P_j=M δ_j Θ_j from 3e834f7. Actual Sobolev/rotational force estimate ||N||²≤C Z^(3/2)A^(1/2) gives on any measurable J⊂I_j:
∫_J ||N||²/Z² ≤ C [∫_J A/Z²]^(1/2)[∫_J Z]^(1/2).
Thus |∫_J<N,q>|²≤B_j C√(D_j E(J)) with B_j=I_j P_j/(2ν)≤C P_j/ν. In particular if a true signed fraction |∫_J<N,q>|≥c_0>0 is attained within a terminal subinterval J of length ≤C_0/M², then E(J)≤2C_0/M and
M/P_j² ≤ C(u₀,ν,c₀,C₀) D_j.
Therefore the Codex stronger series is rigorously finite over such stages, even if the complete stage is long. CORE's separate whole-stage result ∑1/(E_jP_j²)<∞ follows by taking J=I_j and I_j≥κ² on all stages. Both use the same donor-clock argument; do not add them as independent dissipation budgets.

The finite D clock follows from the actual reciprocal-enstrophy inequality: (1/Z)'≥ν A/Z²−Cν^−3 Z by Young applied to |P|≤C Z^(3/4) A^(3/4). Along a hypothetical finite T* singular branch the small-product basin exclusion ensures Z≥b_*/U₀, so the endpoint 1/Z stays bounded. Thus ν∫A/Z²≤C+ Cν^−3∫Z uniformly. No future norm or lower U is assumed.

**Unresolved:** Proving that on arbitrary fixed-data singular candidates a suitable terminal window carries this nonvanishing signed fraction, or another independent bound over longer-lived fresh receiving bands. The mere fact that old modes have been paid at a logarithmic heat distance does NOT force the short window O(M^−2): actual fresh band frequencies can be below M². No universal ∑ M/P_j² asserted. The harmonic fresh signed remainder remains open. GLOBAL REGULARITY — OPEN.
