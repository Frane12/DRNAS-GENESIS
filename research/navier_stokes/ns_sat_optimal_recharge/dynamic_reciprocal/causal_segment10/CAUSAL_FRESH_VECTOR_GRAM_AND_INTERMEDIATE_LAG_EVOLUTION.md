# Causal fresh orthogonal interference: vector closure of old/low contributions and exact intermediate-lag Gram evolution
28 Dec 2026. **PROVED partial vector and near-lag closure; OPEN intermediate fresh coherence.** From main 10b25d43. Actual fixed-data R³ NS prefixes, ν>0. No new master viscosity, no repeat J_E/A, 3/4 D3 untouched. All signed terms below refer to one and the same original history. The earlier critical middle *net rate* deficit is still unproved: no use of it as a premise.

## 1. Exact ordered projection and actual fresh vectors (not a fictitious squared signed scalar)

On a complete true first doubling I_j=[a,b], let M=M_j=2^jZ₀, Z≤2M, actual receiving band B, H_s=e^(−νL(b−s)), E=∇e=∫_I ∇H_s P_B N(s)ds, and I_j=||E||²/M∈[κ²,(√2+1)²]. Here N=−Π div(u⊗u)=Π(u×ω) is the true projected nonlinearity. Keep all source modes. The original adjoint is Φ(s)=L H_s e/M, q=P_(u^perp)Φ, and <N,u>=0. Select a sharp low projector v=P_{λ≤Λ(s)}u supported disjointly from B, with one of the already paid low gates (fixed M^(3/5) or actual (M/U_j)^(3/5) before the small-product basin). Let Q_s=P_(v^perp)P_(u^perp), i.e. rank-one real L² orbit projections; v=0 uses identity. Q_s is a contraction but not generally self-adjoint. The correct source-side operator is Q_s*=P_(u^perp)P_(v^perp). These maps preserve the solenoidal subspace.

Split actual adjoint spectral weight χ_o(s,λ)+χ_f(s,λ)=1, where 0≤χ_o≤1 is zero for νλ(b−s)<L_j, L_j=1+0.5 log(M/Z₀), and equal to one beyond 2L_j (or use sharp transition at L_j). Define actual source-side vectors in the real gradient L² space:
f(s)=∇H_s P_B χ_f(s,L) Q_s* N(s),
o(s)=∇H_s P_B χ_o(s,L) Q_s* N(s),
c(s)=∇H_s P_B (N(s)−Q_s* N(s)).
Let F=∫f, O=∫o, C=∫c on the entire stage. These are not new independent physical trajectories. They obey the vector identity **E=F+O+C** and the exact signed fresh scalar
I_j^fresh=∫<N,Q_s χ_f Φ> ds=<E,F>/M
=(||F||²+<O,F>+<C,F>)/M.
The previously paid old and low scalar contractions in the original ledger are <E,O>/M and <E,C>/M. It would be invalid simply to identify I_j^fresh with ||F||²/M, or assume these other pairs are separately controlled merely because <E,O> and <E,C> are. We now actually prove stronger vector control.

## 2. Old and low vectors, and their fresh cross terms, are paid

Write A_clock,j=∫_I ||N||²/Z², Eclock,j=∫_I Z, both summable by prior energy and donor estimates. Contraction of Q_s* and Z≤2M give ∫||Q_s*N||²≤4M² A_clock,j.

For every physical frequency, Cauchy–Schwarz in s, integrated on B, uses
∫_I λ e^(−2νλ(b−s)) |χ_o|² ds ≤ e^(−2L_j)/(2ν).
Thus
||O||²/M ≤ (2M/ν)e^(−2L_j) A_clock,j ≤ C(u₀,ν) A_clock,j.
In particular Σ||O||²/M<∞ without a harmonic factor. This is a true stronger vector estimate, not the previously booked scalar old term added a second time.

For low correction, with F_L=<N,v>, h=<Φ,u>/U, full energy neutrality gives
N−Q_s*N=(F_L/U_L)P_(u^perp)v when v≠0.
Because v is a genuine orthogonal low Fourier projection, <v,u>=U_L and P_Bv=0. Thus exactly
c(s)=−(F_L/U)∇H_s P_Bu(s).
The product is zero when v=0. Its normalized magnitude obeys
||c(s)||/√M ≤ [Λ(s)^(5/4)/(π√10)]√U_L √(Z/M) exp(−ν a_j(b−s)), a_j=M/(4U_j).
This is precisely the already proved causal return-time bound on |h F_L| without the harmless √I_j. The fixed M^(3/5) gate, or stronger (M/U_j)^(3/5) before basin entry, yields ||c(s)||/√M≤C Z. Consequently Σ||C||/√M≤CΣEclock,j<∞. No positive lower bound U or U_L, no differentiation or count of switches. This vector bound replaces the old low correction estimate in this decomposition.

Since ||E||/√M≤√2+1, the vector identity and the two bounds imply a uniform upper on ||F||/√M and, on any hypothetical infinite record history, liminf ||F||/√M≥κ>0 (both ||O||/√M and ||C||/√M tend to zero). With w_j=(1+j log 2)^−1, Cauchy across j uses Σw_j²<∞ to give Σw_j||O||/√M<∞. Therefore
Σ w_j [|<F,O>|+|<F,C>|+|<O,C>|]/M <∞.
The middle target is now exactly the signed fresh Gram total ||F||²/M, modulo an absolutely finite correction on the critical history; a hypothetical singular branch necessarily has Σw_j||F||²/M=∞. No assumption of fresh phase independence. Other aggregate old/low pairs with E are also covered by the same vector estimates, not additional allowances.

## 3. Exact frequency-resolved fresh temporal Gram, and a genuinely paid short-lag sector

For k∈B, λ=|k|², let n_s(k)=widehat(Q_s*N(s))(k), η_s(k)=exp(−νλ(b−s))χ_f(s,λ). The exact signed Gram density is
G_k(s,r)=λ η_s(k)η_r(k) Re[n_s(k)·conj(n_r(k))].
With unitary Fourier transform,
||F||²/M=(1/M)∫_B∫_I∫_I G_k(s,r) ds dr dk.
Positive (constructive) and negative (destructive) parts are both retained. Each stage is finite; global separate integrability is *not* asserted. Summing over any disjoint temporal partition gives the real Gram matrix of integrated f on those windows (positive semidefinite as a matrix, off-diagonal entries not necessarily positive). No statistical phase assumption.

Choose fixed dimensional constant Λ_time>0 with units [M]·[λ]·[time]; equivalently a fixed time scale t_* times Z₀ times a fixed squared-frequency scale λ_*. Use the actual spectral-time diagonal strip |s−r|≤Λ_time/(Mλ). The real inequality 2ab≤a²+b² gives for each k
∫∫_{|s−r|≤Λ_time/(Mλ)} |G_k(s,r)| ds dr
≤ (2Λ_time/M)∫ |η_s(k)n_s(k)|² ds.
The possible interval truncation at a,b only decreases the window length. Integrating k and dividing by M gives
(1/M)∫_B∫∫_near |G_k| ≤ (2Λ_time/M²)∫||Q_s*N||² ds
≤8Λ_time A_clock,j.
All near-lag absolute Gram entries are therefore summable, without the harmonic weight or any bound on the number of temporal subwindows. The cutoff is in squared physical frequency, not |k|; explicit data scales fix dimensions and are not assumed universal dimensionless constants.

The two fresh factors vanish when their own heat distance exceeds 2L_j for a smooth mask (L_j for sharp); hence every remaining pair lies at lags Λ_time/(Mλ)<|s−r|<2L_j/(νλ), with both times actually fresh. This intermediate strip is the exact remaining signed density. No part of it is asserted nonpositive.

## 4. Full signed evolution in both times; common transport cancels

Use smooth masks/projectors on differentiable nondegenerate intervals for explicit derivative formulas. At sharp threshold switches retain distributional migration/rank projection jumps, or work via bounded smooth masks. The vector/absolute estimates above are pointwise and hold for sharp adaptive cutoffs without differentiating them. No bound of projector derivatives at v→0 is assumed.

Full projected tangent of N follows directly by differentiating N=−Π(u·∇u), u_t=N−νLu and using L=−Δ:
N_t+ν L N = −Π[(N·∇)u+(u·∇)N]+2νΠ Σ_l (∂_l u·∇)∂_l u.
Indeed L(u·∇u)=(Lu·∇)u+(u·∇)Lu−2Σ_l(∂_l u·∇)∂_l u, so the two unmixed viscosity terms cancel exactly. Leray includes the true pressure; it is not replaced by an independent stress. Define W_s=∇H_s P_B χ_f Q_s* Π on vector inputs, so f=W_s N. Product differentiation gives
f_s=−W_s[(u·∇)N+(N·∇)u]+2νW_s Σ_l(∂_l u·∇)∂_l u
 + ∇H_s P_B[(∂sχ_f)Q_s*+χ_f ∂s Q_s*+νχ_f[L,Q_s*]]N .
Here χ_f represents the time-dependent spectral multiplier; both νL from H_s and νL in the tangent have been combined. Full formulas for ∂s Q from actual u_s, v_s (including ∂s P_L) are in 51f4e3f. For rank projections P_parallel,u f = u<u,f>/U,
[L,P_parallel,u]f=(Lu)<u,f>/U−u<Lu,f>/U;
[L,P_(u^perp)]=−[L,P_parallel,u], and product commutator for Q* includes both u and v. There is no implicit bounded commutator estimate.

Writing f_s+u(s)·∇f = R_s, the exact R_s consists of
[u·∇,W_s]N − W_s[(N·∇)u]+2ν W_s Σ_l(∂_l u·∇)∂_l u
 + the signed moving-mask, projection-derivative and viscous rank-commutator terms just displayed.
These terms include deformation, true nonlinear transport, pressure projectors, viscosity, orientation and masks. Summing old+fresh derivatives cancels ∂sχ terms; separate temporal partition windows have their actual moving endpoint contributions. Do not book them as a new physical damping law.

For the integrated real Gram G(s,r)=<f(s),f(r)> both partials are exact:
∂sG=<−u(s)·∇f(s)+R_s,f(r)>,
∂rG=<f(s),−u(r)·∇f(r)+R_r>.
Since div u(s)=div u(r)=0, integration by parts gives the important joint transport cancellation
(∂s+∂r)G = < f(s), (u(s)−u(r))·∇ f(r)> + <R_s,f(r)>+<f(s),R_r>.
The common transport has canceled, leaving the true two-time velocity difference, not two separately absolute-valued transport terms. In frequency-resolved moving strips, the corresponding convolution/mask boundary terms must also remain; this integrated identity does not assert transport cancellation pointwise in frequency. With a joint signed lag mask m(s,r,k), differentiating the integral includes (∂s+∂r)m G_k plus the actual projection of the two tangent terms. For moving time windows or sharp strips one must retain both boundary contributions. No time memory is reset.

For partial cumulative F(t)=∫_a^t f(s)ds, exact storage derivatives (where differentiable):
d||F(t)||²/dt=2<F(t),f(t)>, d²||F(t)||²/dt²=2||f(t)||²+2<F(t),f_s(t)>.
The second term contains the full above joint response; neither derivative is automatically nonpositive. This is the actual signed response to persistent constructive coherence, not an asserted geometric brake.

One existing consequence of finite energy is uniform H^−1 time continuity: ||N||_{dot H^-1}≤||u⊗u||₂=||u||₄²≤C U^(1/4) Z^(3/4), ||νLu||_{dot H^-1}=ν√Z. Thus ∫||u_t||_{dot H^-1}^{4/3}≤C(u₀,ν,T) by ∫Z and finite T. Consequently ||u(s)−u(r)||_{dot H^-1}≤C|s−r|^(1/4). It is **not** enough to bound the actual intermediate two-time transport against high-gradient f(s),f(r); a separate signed estimate with the real frequency weights and all R terms is required. Do not assume a hidden derivative gain or spend D3 to obtain one.

## 5. Precise remaining obligation

The old/low vectors and their aggregate fresh cross terms are paid; so is the absolute near-lag Gram density. The surviving original causal source is the fully signed intermediate-lag fresh Gram, with exact evolution above. A uniform upper of its harmonic sum (or sufficient true deficit from the necessary per-stage renewal), independently from unknown future norms, would contradict the original lower bound I_j≥κ² on all completed doublings. The older instantaneous middle NET rate F=R−2νj=(log UQ)' has a distinct already-paid low and high decomposition and a different logarithmic record variable; its full signed deficit remains open. No equivalence or telescopic comparison to this two-time Gram has been proved; one cannot combine their normalizations as if independent resources.

**GLOBAL REGULARITY — OPEN**, despite explicit additional genuine paid sectors. All adversarial coherent witnesses are preserved; no presumed destructive phase or forced reversal.
