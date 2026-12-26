# Addendum: any fixed finite homogeneous mild expansion is suppressed in the late receiving window

26 Dec 2026. **DOKAZANO** conditional finite-order temporal separation of actual signed quartic receiving history, extending pure quartic result 14dbf59c3d40ba8e856683eb9c7abc78ebc04f05. **OPEN** actual remainder upper. No global regularity claim. This is a fixed finite expansion only, not a proof of Picard convergence. Full J_E/A and ¾D3 protected.

Use actual record b_i, final U_i, M_i, R_i=c_i/2, L_i=1+logX_i+logY_i, receiving B_i and last heat window from 7d41623; bounded K_rec throughout hypothetical saturated smooth histories. For each fixed integer D≥1 choose earlier anchor a_i with H_i=b_i−a_i=C_D L_i/(νR_i), C_D sufficiently large depending on D and fixed data but not i. As before H_i→0 even if U_i→0, a_i>0 late, inherited triad heat contribution remains negligible, and actual new receiving G_i≥3/(128K*). Earlier disjoint frequency removals still o(J) because H_i retains same record scale with fixed C_D.

## 1. Define finite homogeneous mild terms from actual earlier field

At anchor u_a=u(a_i), let
```
v_1(t)=e^(−νL_op(t−a_i))u_a,
v_n(t)=Σ_{j=1}^{n−1} ∫_{a_i}^t e^(−νL_op(t−r)) B(v_j(r),v_{n−j}(r)) dr, 2≤n≤D.
V_D=Σ_{j≤D}v_j.
```
B(x,y)=−𝓟(x·∇y), all divergence free, exact pressure projection. Each v_n finite sum of homogeneous rooted binary trees with n anchor leaves. No infinite series asserted. Actual u(t) remains the original full NS solution, not replaced by V_D.

Let actual new quartic receiving observable restricted to any fixed external/intermediate masks of record i be G_i(u). Quartic multilinearity yields finite expansion G_i(V_D) into degree combinations n_1,...,n_4≤D, total n≤4D. We prove each such fixed finite tree combination o(1) across record levels.

## 2. Heat lower along active tree momentum cut

Every edge of a mild binary tree carries wavevector equal to sum of momenta of its children (full Fourier convolution). For one fixed integration of tree times, at any t between a_i and r (time of four outer roots in Q), cut the branches by that time. The active edge momenta in the root which supplies receiver k sum to ±k (for p or q insertion), or those in two roots supplying k in conjugate-receiver insertion sum to k. At most n active edges across all four trees. Cauchy therefore gives sum of squared active edge wave numbers ≥λ_k/n at each t. Heat product over all tree edges before r has total exponent ≥ν λ_k(r−a_i)/n. Outer triad heat from r to s ≥νλ_k(s−r), terminal receiver heat from s to b_i ≥νλ_k(b_i−s). Since λ_k≥R_i, extract
```
exp[−ν R_i H_i/(2n)]
```
from half of the total heat exponent; retain the other half on every edge for derivative estimates. This is an exact pointwise factor bound for each fixed integration of momenta and times; no estimate on actual dynamics or phase signs needed. Pressure projectors have norm≤1 and do not alter wavevector conservation. External/inserted masks ≤1 do not harm this upper bound.

## 3. Bound finite tree norms with residual half-heat

At each projected B node whose output is k, divergence-free first input gives |second wavevector·F_first|=|k·F_first|. Thus derivative symbol bounded |k|. Retained half-heat on parent edge of length τ gives |k|e^(−ν|k|²τ/2)≤C(ντ)^−1/2. Fourier convolution Young:
L¹*L¹→L¹, L¹*L²→L². On [a_i,b_i], induction using ∫₀^{H_i}(ντ)^−1/2dτ=2√(H_i/ν) gives nonnegative absolute tree majorants with norms
```
A_n,1 ≤ C_n ||F_a||₁^n (H_i/ν)^((n−1)/2),
A_n,2 ≤ C_n ||F_a||₂ ||F_a||₁^(n−1) (H_i/ν)^((n−1)/2).
```
One branch supplies L² leaf for L² estimate; other branches L¹. Constants depend only on fixed tree order, not i. Sharp output masks are norm contractions in Fourier L¹/L². No L∞ projector bound, no high derivative norm beyond ||F_a||₁ finite.

At outer quartic Q, the two derivative symbols are bounded by magnitude of receiver k (outer convection q·F_p=k·F_p, insertion remains solenoidal) and magnitude of inserted output p/q/k (inner B symbol). Reserve half of terminal receiver heat to absorb |k| by C(ν(b_i−s))^−1/2, and half outer triad heat to absorb inserted derivative by C(ν(s−r))^−1/2, because σ≥inserted λ. This works even when both derivative symbols have same k (conjugate receiver), using separate time intervals. Thus outer time factors integrable:
```
∫_{a_i}^{b_i} ∫_{max(d_i,r)}^{b_i}
 [ν(s−r)]^−1/2 [ν(b_i−s)]^−1/2 ds dr ≤π H_i/ν.
```
At exact endpoints use improper integral; no nonintegrable τ^−1 estimate. Use two L² and two L¹ root factors in the four-fold zero-sum external convolution. Their product bounded by C_n U(a_i)||F_a||₁^(n−2) (H_i/ν)^((n−4)/2). Multiplying time factors, normalizing by U_i:
```
|G_i^(n_1,n_2,n_3,n_4)|
≤ C_n (U(a_i)/U_i) [||F_a||₁ sqrt(H_i/ν)]^(n−2)
   exp(−νR_i H_i/(2n)).
```
This includes all finite tree permutations with constants, and can restrict external/intermediate masks without altering bound. All heat factors used exactly once, one half for global suppression and one half for smoothing.

## 4. Suppression at every fixed finite degree

Fourier split ||F_a||₁≤C Z_a^1/4 A_a^1/4, window Z_a≤M_i,A_a≤K*M_i²/U_i. With H_i~U_i L_i/M_i and fixed ν,C_D,
```
||F_a||₁ sqrt(H_i/ν) ≤ C_D (M_i U_i)^1/4 L_i^1/2.
U(a_i)/U_i≤Y_i.
νR_iH_i=C_D L_i.
```
Consequently each fixed n term ≤C_D,n Y_i X_i^((n−2)/4) L_i^((n−2)/2) exp(−C_D L_i/(2n)). Choose C_D sufficiently large to dominate earlier inherited-triad suppression and all polynomial powers for finite 4≤n≤4D. Then each term tends zero uniformly even U_i↓0 (Y_i≥1 and X_i→∞; exponential is negative power of X_iY_i). Finite sum G_i(V_D)=o(1), absolute cumulative sum o(J). This extends pure quartic D=1 to any fixed D, at the price of earlier actual anchor constant depending on D.

## 5. Exact actual remainder, not convergent expansion

Define e_D=u−V_D. True mild NS minus finite recurrence gives
```
e_D(t)=∫_a^t e^(−νL_op(t−r)) [
  Σ_{1≤j,k≤D, j+k>D} B(v_j,v_k)
  + B(e_D,V_D)+B(V_D,e_D)+B(e_D,e_D)]dr.
```
Exact algebra (for D=1 first term B(v1,v1)); e_D(a)=0. Thus the remainder contains actual higher-than-truncated homogeneous interactions and its full nonlinear coupling, with pressure and history retained. No claim that e_D is small, analytic in D, or that V_D converges as D→∞. Actual quartic difference G_i(u)−G_i(V_D) telescopes four multilinear factors with at least one e_D. After previous disjoint low/high removals, remaining actual HHHH signed contribution still ≥3/(128K*)−o(1) per late record, so this exact remainder must carry the linear cumulative regeneration beyond any prescribed finite D. This statement is quantified for each fixed D with its own earlier actual anchor H_i; **not** uniform simultaneous suppression of arbitrarily many orders at one fixed anchor. The open problem is actual upper of that nonlinear remainder, not renamed proof. No infinite expansion assumption, no global regularity claim or double debit.
