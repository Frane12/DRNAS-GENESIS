# Independent full phase action and exact high-tail migration price

26 Dec 2026. **DOKAZANO** on each actual smooth R³ NS prefix, unforced ν>0. **OPEN** uniform cumulative record margin. Audit f8b00c3d and independent extension of CORE high-tail migration. Full J_E/A and ¾D3 protected. No fresh dissipative charge.

Use unitary Fourier transform, c_F=(2π)^−3/2, L_op=−Δ, λ=|k|², F=û, Nhat=−i c_F Π_k∫(F(p)·(k−p))F(k−p)dp. U=||u||²,Z=||∇u||²,A=||−Δu||², B=||∇Δu||², c=Z/U,m=A/Z, Δ=m−c,V=B/A−m, j=J_E/A=V+Δ²/m,g=GA/A,p=P/Z, μ=Z′/Z, M=running max Z, μ_M=M′/M. Nonzero smooth finite energy: U,Z,A>0; zero solution separate. Two different K definitions: K=UA/Z² (instantaneous spectral shape), K_rec=UA/M² (record shape), equal only at Z=M.

## 1. Phase algebra audit

At a=|F|>0, e=F/a, b_k=Re(e* Nhat):
```
a_t=b_k−νλa,
e_t=(Nhat−e b_k)/a,
|Nhat|²=b_k²+a²|e_t|².
```
Complex inner product here means the real Hilbert inner product for projection onto the real tangent of the unit complex sphere. e stays solenoidal at fixed k. On a=0, assign b_k=0, retain full |Nhat|² as zero-amplitude residual; do not divide or discard generated modes. Let A_rad=∫_{a>0} b_k², A_ang=∫_{a>0} a²|e_t|², A_zero=∫_{a=0}|Nhat|². Their sum is exactly ||N||², not three separate budgets. Using the established ||N||≤K6 Z^(3/4) A^(1/4),
```
∫ M^−2 (A_rad+A_ang+A_zero) dt
≤ K6² ∫ (Z/M)√(Z A/M²) dt
≤ K6² (∫Z ·∫A/M²)^.5.
```
Thus the weighted action bound is shared; no unweighted phase count. Under fixed-ν R³ scaling u_λ=λu(λx,λ²t), ||N_λ||²=λ³||N||², M_λ=λM, dt_λ=λ^−2dt, so the weighted action scales λ^−1. This is not a fixed-data blowup construction.

For complete triad k=p+q, C_kpq=−i(q·F_p)(conj F_k·Π_kF_q), each fixed mode receives viscous factor −ν|k|². Product rule gives C′+d_ν C=S, d_ν=ν(|k|²+|p|²+|q|²), with S exactly the three terms replacing F_p, conjugate F_k, F_q respectively by Nhat_p, conjugate Nhat_k, Nhat_q. No derivative on fixed Π_k. Thus ∫ f C = −[f C/d_ν]+∫(f′C+fS)/d_ν for fixed nonzero triad rate. No sign asserted for S, no omission of moving weights or boundary terms. Smooth/cutoff justification needed before global unbounded frequency integration.

Centered transfer S_cen=<N,(L_op−m)²u>/A=g−2p by <N,u>=0. Exact identity:
```
(1/2)(log K_rec)′=g−ν(b+c)−μ_M
                    =S_cen−ν(V−Δ)+μ−μ_M,
b=B/A.
```
On true records μ=μ_M a.e. Under hypothetical bounded log_+K_rec, finite ∫Ωj and positive energy floor (so ∫Ωc finite), m≤j+2c gives finite ∫Ω(V+Δ). Only the signed combination ∫Ω[S_cen+(μ−μ_M)] is then bounded by this identity and clamp telescope (μ−μ_M=(log(Z/M))′); S_cen alone may have nontrivial off-record terms on the moving/disconnected Ω. This is a necessary saturation condition, not exclusion.

## 2. High-tail migration from actual endpoint record scales

Fix any a<b on one history with K(b)≤K_*≥1 and c_b/c_a≥32K_*. Let threshold R=c_b/2>0 (units λ), H={λ≥R}, ρ(k,t)=|F(k,t)|²/U(t) normalized probability measure, F_R(t)=∫_Hρ. P(λ≥R) at b is at least (1−1/2)²(E_bλ)²/E_bλ²=1/(4K_*) by Paley–Zygmund (or Cauchy applied to ∫_H λρ). At a, Markov gives F_R(a)≤c_a/R≤1/(16K_*). Hence F_R(b)−F_R(a)≥3/(16K_*).

Keep R fixed throughout [a,b]. Exact differentiation from projected full NS and U′=−2νZ:
```
F_R′=2 T_R−2ν C_R,
T_R=Re∫_H conj(F)·Nhat / U=<N,u_H>/U,
C_R=∫_H (λ−c)ρ.
```
C_R≥0 for EVERY t, including c(t)>R. If 0<F_R<1, write C_R=F_R(1−F_R)(mean_H λ−mean_{H^c} λ)≥0 because the cutoff orders the values. At F_R=0 or 1 covariance is zero. This uses no monotonicity of c anywhere between a and b. Therefore
```
∫_a^b T_R dt = (F_R(b)−F_R(a))/2+ν∫_a^b C_R dt
             ≥3/(32K_*).
```
This is positive net *nonlinear energy transfer* through the fixed threshold, not a phase angle, not a dissipative payment for j. No double-counting between H and complement: <N,u>=0 sums both signed transfers to zero.

At actual record endpoints, c=M/U and K=K_rec. Since U decreases, any pair of consecutive stopping times at M growth factor 32K_* satisfies the c-ratio. In a hypothetical unbounded M history with bounded K_rec, choose t_i for M crossing M0(32K_*)^i. Half-open intervals disjoint; include plateaus and excursions. Every full interval has at least the above net normalized transfer across its own frozen R_i. Infinite levels imply infinite sum of these signed actual transfers on distinct time intervals. This is not an integral at one fixed R across the whole history; no extrapolation of a partial interval. Total nonlinear source may be unbounded even though existing weighted clock finite.

## 3. Stronger actual radial action lower bound (independent extension)

Energy orthogonality ∫ a b_k=0 (zero amplitude residual contributes zero to energy). Consequently
```
T_R=∫ a b_k(1_H−F_R)/U,
|T_R|≤√(A_rad/U)·√(F_R(1−F_R)).
```
Cauchy uses ∫ a²(1_H−F_R)²=UF_R(1−F_R). Hence if 0<F_R<1, θ_R=asin√F_R obeys
```
θ_R′ = F_R′/(2√(F_R(1−F_R))) ≤ √(A_rad/U).
```
To include empty modes and endpoints F_R=0 or 1, use the Lipschitz clipped θ_ε(F)=asin√(min(1−ε,max(ε,F))) with derivative zero outside (ε,1−ε); integrate across all visits and pass ε↓0 on endpoint values. Smooth prefix gives finite action; otherwise inequality still holds with infinite right side. Therefore, on the full migration interval,
```
∫_a^b √(A_rad/U) dt
 ≥ asin(1/(2√K_*))−asin(1/(4√K_*))
 ≥ 1/(4√K_*).
```
Last inequality is derivative of arcsin at least one, argument in [0,1] since K_*≥1. This is stronger than replacing A_rad by ||N||²: it requires radial amplitude redistribution alone, without counting phase rotations or generation from empty modes as action until they have nonzero amplitude. All full disjoint record layers thus mandate divergent unweighted normalized radial nonlinear path length if M unbounded with bounded K_rec. The known weighted action yields only, by Cauchy on that same interval,
```
∫_a^b A_rad/M² dt ≥ [16K_* ∫_a^b M²/U dt]^−1.
```
The denominators are not uniformly controlled by the original energy and gradient clocks. Even under positive energy floor and record layers M geometrically increasing, this lower bound may be exponentially small, and a divergent sum cannot be inferred. No independent angular-action necessity follows: radial nonlinear projection alone enters the flux. This is an actual new necessary migration cost, but not the missing harmonic margin.

## 4. Full signed triad interpretation, without assuming closure

For a fixed H, the real flux is the integral of complete Fourier triad products with receiving k in H. In its energy contraction Π_k acts as identity against solenoidal conj(F_k); it must remain within N at other interacting legs. For sufficiently smooth data, algebraic complete triad relabeling (equivalently <(u·∇)u,u>=0) cancels the sum over all three legs entirely contained in H, and all low inputs+outputs do not contribute to H. Thus only mixed triads survive globally; every contributing mixed triad with high leg |k|≥√R has at least one other leg ≥√R/2 by the triangle inequality. This is also the exact physical split with u_L=(I−P_H)u:
```
<N,u_H>=−<(u·∇)u_L,u_H>,
```
since <(u·∇)u_H,u_H>=0, not because the whole high-frequency field dissipates. The pair of high legs can be near or above threshold; the low leg may be arbitrarily small. Full quartic recurrence and its signs determine the actual persistence, not the threshold geometry alone. The derived migration cost plus existing finite weighted action has no demonstrated implication for the signed deficit L−∫_R n to accumulate a divergent harmonic margin. The open cumulative dynamical closure stays open. No new use of J_E/A or ¾D3.
