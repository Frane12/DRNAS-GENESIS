# Causal adjoint low projection: signed flux retained and a genuinely paid growing sector
28 Dec 2026. **PROVED** for the actual velocity-adjoint injector of 3e834f77. Independent audit of the possible low-projector step in the recent unfinished Codex stronger-necessity claim. This does not claim that Codex omitted the flux; its complete derivation was unavailable after the usage-limit stop. No extra physical viscosity, J_E/A, or 3/4 D3 debit.

## 1. Exact signed low-projection correction, no disappearing flux

For the fixed-datum NS history let N=−Π div(u⊗u)=Π(u×ω), U=||u||², Z=||∇u||²; <N,u>=0. Let Φ_j=L exp(−νL(τ_{j+1}−s))e_j/M_j be the actual band-supported velocity-adjoint kernel, q=Φ_j−<Φ_j,u>u/U. On I_j, <N,q>=<N,Φ_j>; ||q||≤||Φ_j||.

At an arbitrary time choose a low orthogonal Fourier-L² projection P_L to λ=|k|²≤Λ(s). v=P_Lu, U_L=||v||², Z_L=||∇v||². Let F_L=<N,v>=<P_L N,v>. The real low/high transfer is F_H=−F_L, not individually zero. For any orthogonal projection of g=Φ_j or q onto v^perp, write β=<g,v>/U_L when U_L>0; when v=0 set βv=0. Then
<N,g>=<N,g−βv>+β F_L.
The product β F_L is well-defined and has no singular divisor in its estimate below. Do not equate it to zero. If Φ_j is supported above Λ, then <Φ_j,v>=0, so its direct low projection is the identity; any nontrivial gain then comes from projection of q or another actual kernel, not deleting a nonzero component of Φ_j by fiat.

For fixed P_L on a subinterval, U_L′=2 F_L−2νZ_L. Thus
∫ βF_L ds = [β U_L]/2 − (1/2)∫ β′ U_L ds + ν∫ β Z_L ds
whenever the division defining β is legitimate. In piecewise-fixed threshold schemes the sum of endpoint terms retains at every switch t_i the jump (β_{i−1} U_{L,i−1}−β_i U_{L,i})(t_i)/2. For a smooth differentiable self-adjoint mask projection or suitable regularized mask balance one must include its actual boundary derivative. Below we avoid differentiating the projectors entirely, by bounding the true signed correction at each time. This treats arbitrary switches and overlap on the same history without a hidden moving-stock cost.

## 2. Absolute cumulative cost of the correction, including U→0

Fourier unitary convention C_F=(2π)^(-3/2), full Leray projection contraction:
|Nhat(k)|≤C_F U |k|, hence
||P_{λ≤Λ}N||₂² ≤ C_F² U² 4π∫₀^{√Λ}r⁴dr = U² Λ^(5/2)/(10π²).
By Cauchy–Schwarz in the true low subspace,
|β F_L|≤||g||₂ ||P_L N||₂≤ U Λ^(5/4)||Φ_j||₂/(π√10).
This same bound applies if β is the global coefficient h=<Φ_j,u>/U and the actual correction is h F_L (since ||v||≤√U). In particular no positive lower bound U_L or U is needed; no estimate on β itself.

On I_j, by the exact backward heat identity and the actual new amplitude I_j:=||∇e_j||²/M_j≤(√2+1)²,
∫_{I_j}||Φ_j||₂² ds = I_j δ_j/(2ν M_j),
δ_j=[||∇e_j||²−||∇exp(−νLΔ_j)e_j||²]/||∇e_j||² ∈ (0,1).
Use disjoint full first-passage stages, each including every internal off-record time, with w_j=1/(1+j log 2). Suppose the chosen adaptive low threshold satisfies Λ(s)≤Λ_j on I_j. With no monotonicity of Λ or closure count assumed, one Cauchy–Schwarz over the actual physical intervals gives
Σ_j w_j∫_{I_j}|β F_L| ds
≤ (1/(π√10))(∫₀ᵀ U² ds)^(1/2)
  [Σ_j w_j² Λ_j^(5/2) I_j δ_j/(2ν M_j)]^(1/2)
≤ (U₀√T(√2+1)/(π√(20ν))) [Σ_j w_j² Λ_j^(5/2) δ_j/M_j]^(1/2).
Thus the **actual previously retained correction** is uniformly absolutely integrable on the critical history if Λ_j=Λ_* (M_j/Z₀)^(2/5), with the fixed dimensional scale Λ_*>0. Indeed Λ_j^(5/2)/M_j=Λ_*^(5/2)/Z₀, δ_j≤1, and Σ_j w_j²<∞. More generally Λ_j≤Λ_*X_j^(2/5)(1+j)^β with β<2/5 is admitted, or use the true factor δ_j in the sharper sum. This is a genuine growing low receiver gate from only energy and the exact adjoint heat norm; no positive energy floor. It is an alternative accounting within the injector, not another debit from the master net-source high square.

After this correction is paid, any reduction (or contradiction) of the actual remaining projected kernel action can be studied without asserting that low flux vanishes. For the allowed Λ_j, eventually the support of Φ_j is above Λ_j because its band starts at M_j/(4U_j)≥M_j/(4U₀); this makes projection of Φ_j alone trivial. The nontrivial projection of q is g−βv=Φ_j−h u_H in this case, and its norm is ||q||²−h²U_L. This accounts only the removed low part, not an unexplained uniform gain of the high part.

An infinite singular first-passage branch still requires Σ_j w_j ∫<N,g−βv> ds=+∞, since Σ_j w_j I_j diverges and the correction has finite absolute cost. Thus it is valid to remove this particular low correction from the new **causal injector** contradiction. The remaining high orthogonal cumulative action stays OPEN.

## 3. Exact adversarial sign witness: low transfer is not zero

Periodic reference u=(cos y,0,cos x+ε sin(x+y)), ε=±1 on the normalized 2π-periodic box. Divergence free, three conjugate mode pairs. The cutoff λ=3/2 separates |k|²=1 low and |k|²=2 high modes. Full advective term projected onto divergence-free receivers:
N_z=cos y sin x−ε cos y cos(x+y), N_x=N_y=0.
Normalized real inner products give F_L=−ε/4, F_H=ε/4, total exactly 0. No pressure missing: the nonzero nonlinear component is z-directed and the profiles are independent of z, so it is divergence-free. Both signs verified by exact Gaussian-integer Fourier convolution: use coefficients 2u_hat (integers over i); each of the ±(1,0,0) low receiver contractions is −ε/8, each ±(1,1,0) high receiver is ε/8, and each ±(0,1,0) low is 0. This is a periodic initial witness, not a finite-energy R³ theorem.

Strict sign transfers to R³ finite energy by smooth compact Fourier packets. Let K be the six signed wavevectors above, a_p their periodic coefficients, and φ a real even positive-near-zero smooth radial bump supported in the unit ball. Define
u_hat^η(k)=η^(−3/2) Σ_{p∈K} Π(k) a_p φ((k−p)/η).
It is Schwartz, real (conjugate symmetric), divergence-free, finite energy. For sufficiently small η each low/high packet lies strictly on its original side of the cutoff 3/2. All non-closed discrete triples have separated support, while each closed triple contributes η^(3/2) times its original real coefficient times the common strictly positive factor C_F∫φ(x)φ(y)φ(−x−y)dxdy, with relative o(1) from the smooth Leray multipliers at nonzero centers and the converging derivatives. This scaling follows directly by substitution in the double Fourier convolution integral (three factors η^−3/2, two integration volumes η^3). Dominated convergence on compact supports justifies the limit. Consequently F_L^η/η^(3/2) tends to −ε/4 times that factor and F_H^η has the opposite sign by exact full energy neutrality. Both strict signs are realized on smooth local NS histories by continuity. This refutes blanket omission or sign assumptions for the low flux, not the unfinished Codex stronger theorem or global regularity. It is not a construction of infinite renewals on one datum.

## 4. Audit of the reported stronger composite condition

The reported ∑ M_j/P_j²<∞ with P_j=M_j δ_j Θ_j would indeed exclude P_j≤C√M_j on any infinite subsequence and is strictly stronger than the previously established ∑1/P_j<∞. It does NOT follow algebraically from A_j P_j≥2νκ² and ∑A_j<∞: the synthetic scalar choices M_j=2^jZ₀, δ_j Θ_j=M_j^(−3/4) after fixing units, P_j=M_j^(1/4), A_j=2νκ²/P_j satisfy that older gate but give divergent ∑M_j/P_j². These are not NS histories. A new dynamic estimate is needed. The low projection cost above supplies one rigorously paid piece of such a new estimate, but does not certify the stronger sum. All signs and moving boundaries must be reviewed from Codex's actual file when available.

**GLOBAL REGULARITY — OPEN.**
