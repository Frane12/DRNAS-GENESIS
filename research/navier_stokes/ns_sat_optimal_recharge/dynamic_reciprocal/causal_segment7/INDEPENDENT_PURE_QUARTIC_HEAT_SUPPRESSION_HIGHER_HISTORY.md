# Independent temporal separation: homogeneous quartic survival is o(J), actual Duhamel higher history is required

26 Dec 2026. **DOKAZANO** conditional suppression of pure homogeneous quartic contribution from actual earlier anchors, even with no positive energy floor. **OPEN** full later nonlinear upper. No global regularity claim. Uses exact full quartet kernel bc7984d21c256777f8a347a16e504ba4cb62dfac, signed receiving requirement 7d41623d2d799e5fef5fe710f2b66f72d6d7e788, deep-low/high frequency ownership a1111a2b5f3ae90770267e66d775dbbdc426b875 and d8466329f1b974d06ad2055354333540f33b365a (or refined high cutoff 41b45aaaa8ff1d58f93d925fc4ef7bf1b72216a2). Full J_E/A and ¾D3 protected. This is not a convergent Picard series or new viscosity debit.

## 1. Older actual anchor, same time history

At actual full record b_i let M_i=Z(b_i), U_i=U(b_i)>0, X_i=M_i/M0, Y_i=U0/U_i, L_i=1+logX_i+logY_i, receiving B_i={c_i/2≤λ≤4K*c_i}, c_i=M_i/U_i. Assume hypothetical globally bounded K_rec≤K* on smooth history, as in saturated ledger. R_i=c_i/2. Keep previous actual receiving last window [d_i,b_i], h_i=b_i−d_i=(νR_i)^−1 log√(32K*U0/U_i). Choose a still earlier *actual* anchor
```
H_i=b_i−a_i=C_*/(ν R_i) L_i
```
where fixed C_*≥4 (or larger depending on fixed reference/data constants) is chosen sufficiently large to dominate earlier h_i+τ_i in the required inherited-heat triad suppression. This is possible because explicit log h_i and τ_i factors are bounded by fixed constants times L_i. Thus a_i≤previous anchor, h_i unchanged, and the previous bound on inherited triad transfer only improves: actual heat anchor field L²≤√U0 and heat time since anchor larger. H_i→0 even if U_i→0, from 2C_*U_i L_i/(νM_i), so a_i>0 eventually as hypothetical finite terminal time approached. All actual stored history preserved: earlier anchor not resetting or assigning a different PDE. Exact normalized signed new quartic receiving G_i remains ≥3/(128K*) on each late complete record. Enlarged time window changes G_i precisely by corresponding actual inherited-history decomposition and additional earlier source, never dropping them. Previous disjoint frequency estimates use only H_i≤const U_i L_i/M_i and remain valid with fixed C_* enlarged.

## 2. Exact pure quartic split

At past r∈[a_i,b_i], define actual linear heat survival v1(r)=e^(−νL_op(r−a_i))u(a_i), actual nonlinear remainder
```
e(r)=u(r)−v1(r)=∫_{a_i}^r e^(−νL_op(r−t)) N(u(t)) dt.
```
Take full zero-sum external quartic kernel (all three actual projected N substitutions), with fixed frequency ownership associated to record i (e.g. HHHH after previous removals), and exact time weight K_i from previous note. Define pure homogeneous quartic G_i^(4) by replacing every external F(r) by Fourier v1(r). N in that pure kernel is then the quadratic N(v1,v1), as determined by four homogeneous input factors; it is **not** heat of true N or a separate physical trajectory. Full actual G_i = G_i^(4)+G_i^(later) exactly, with the same final U_i, identical masks and time weights.

For each projected substitution complete quartet r1+r2+r3+r4=0, heat factor from four pure external legs is exp(−ν Σ_j λ_j (r−a_i)). For p or q substitution the receiver k=−r4 is one external leaf, so Σλ_j≥λ_k. For conjugate receiver k substitution, external pairs r1+r2=k and r3+r4=−k each have sum squares≥λ_k/2, by parallelogram/Cauchy; again Σλ_j≥λ_k. Parent outer triad σ=λ_k+λ_p+λ_q≥λ_k, terminal receiver heat rate 2λ_k. Therefore throughout a_i≤r≤s≤b_i and receiving k in B_i,
```
exp[−ν Σλ_j(r−a_i)−νσ(s−r)−2νλ_k(b_i−s)]
 ≤ exp[−ν R_i (b_i−a_i)] = exp(−C_* L_i).
```
No discarded exponential signs; inequality extracts one common positive small factor from magnitude upper of pure contribution. Actual nonlinear source signs in later part untouched.

## 3. Absolute four-leaf bound at fixed anchor

Projected quartic kernel polynomial factors have at most two total spatial derivatives distributed among four leaves. Explicit formulas from bc7984d: p insertion has |r2||r3|; q insertion has |r2+r3||r3| split into |r2||r3|+|r3|²; k-conjugate has |r2||r4|. All projectors norm≤1 and receiving/external/intermediate masks magnitude ≤1. For fixed Fourier F_a=û(a_i), weighted quartic zero-sum integral bounded by choosing two L² factors and two L¹ factors (Young convolution and Cauchy). If derivatives on two separate leaves, bound by Z_a||F_a||₁²; if both derivatives on one leaf, choose that weighted L² and any other unweighted L², giving √(A_a U_a)||F_a||₁². Fourier L1 split gives ||F_a||₁²≤C Z_a^1/2 A_a^1/2. Pressure projectors cause no extra derivative and no L∞ Leray used.

Global shape bound on true anchor and prefix implies Z_a≤M_i,A_a≤K*M_i²/U_i, U_a≤U0. Thus the raw absolute four-leaf convolution integral ≤C M_i^(5/2)/U_i (absorbing fixed √U0 factors; U_i≤U0). This is finite on each smooth earlier anchor, no assumption of uniform higher moments at terminal time. Common c_F² and the finite permutations absorbed into fixed C.

The double time region volume ≤H_i²/2, normalization =1/U_i. Extracted heat factor then
```
|G_i^(4)| ≤ C exp(−C_*L_i) M_i^(5/2) H_i²/U_i²
            ≤ C′ exp(−C_*L_i) M_i^(1/2) L_i² →0.
```
Indeed exp(−C_*L_i) proportional to (X_iY_i)^−C_*, X_i→∞, Y_i≥1. No positive energy limit needed. This is a genuine homogeneous quartic suppression within actual Duhamel time kernel, stronger than relabeling unknown source. Summed absolute pure terms o(J) over J actual full record levels by Cesàro.

## 4. Exact higher-history remainder and interpretation

Let ℚ_H(f1,f2,f3,f4) denote one full selected four-linear kernel (with its proper time weights, external signed modes and intermediate receiver projectors), sum over three substitutions. Multilinearity, including conjugate-linear slots interpreted real multilinearly, gives exact telescoping replacement of the four factors:
```
ℚ_H(u,u,u,u)−ℚ_H(v1,v1,v1,v1)
 = ℚ_H(e,u,u,u)+ℚ_H(v1,e,u,u)
   +ℚ_H(v1,v1,e,u)+ℚ_H(v1,v1,v1,e).
```
This is one partition, no overcounting of multiple e leaves. Each contains at least one actual Duhamel e, hence at least one further true projected nonlinear time insertion beyond the homogeneous quartic inherited from a_i. It is not a globally convergent series, e may be large, and no truncation error or differentiability at unknown singular endpoint is presumed. There is no artificial replacement of actual Q by pure Q of another solution.

After disjoint prior low/high frequency removals whose normalized absolute sums are o(J), and the pure homogeneous quartic o(J) proved here, the real later-history remainder of the remaining deep-high quartet channel must carry
```
G_i^(later, remaining) ≥3/(128K*)−o(1), so Σ_i G_i^(later, remaining) ≥3J/(128K*)−o(J).
```
All contributions use actual receiver normalization U_i and complete windows of one fluid; not independent consumption of common intermediate N legs. This is an actual necessary temporal *higher nonlinear history* requirement and removes pure quartic heat-survival support. It does NOT supply a sublinear upper for actual later-history sum. No claim of compulsory preokret or global regularity. Existing full J_E/A and reserve ¾D3 untouched.
