# Global signed Hessian dynamics: ownership exhaustion, true margin evolution and uniform spectral regularization
26 Dec 2026. Preserve all earlier allocations, retained positive fractions and half matching Q, full 3/4 D3. This note corrects a logical scope issue in prior grouped selectors, proves a distinct sufficient aggregate sector and a uniformly summable regularization error. No universal cumulative closure claim.

## 1. Complete old ownership: the half-positive aggregate cannot reuse the same pointwise share
Let T be fixed 6x6 half-net Hessian in z_i=(B_i,m_i), R=Σ_i z_i z_iᵀ. Actual P=tr(T_+R), N=tr(T_-R), Hnet=P−N, G=Q/2+Hnet. Previous pointwise orientation selector 768a517... is N≤P/2+τ_j g² on the full fresh coefficient, g²=|G_U|²+|G_V|². If this selector is exhausted everywhere on that coefficient, the still-untouched owner θ_j>0 has N>P/2+τ_j g² almost everywhere (assuming the original threshold is adopted in full). Therefore for any positive-measure residual shell/time group with this identical τ_j and owner,
Σ∫θ_j [P/2−N+τ_j g²] k_j <0.
It cannot satisfy the SAME grouped half-P criterion after the full pointwise selector has been used. Earlier groupwise criterion edd3f06e... is algebraically valid if applied *instead of/before* exhausting the pointwise selector on a fresh owner, or on independently unselected weights. It is not a new allocation on the already exhausted complement. No removing earlier reserve or retroactive mask ordering here. If some previous fraction was deliberately left fresh despite satisfying the criterion, treat that exact weight separately; do not assume.

This failure is not negative physical Hnet: even when P/2−N<0, P−N can be positive. The target remainder after preserving half Q on new allocations is the latter signed term. Earlier retained P/2 remains untouched and absent from θ_j.

## 2. A distinct actual aggregate sufficient sector on the genuinely fresh remainder
On the untouched complement after the orientation selector, use a fixed new retention fraction 0≤β<1/2 (e.g. β=1/4). Let J be any exclusive group of remaining shells at one time, P_J,N_J whole actual θ-weighted integrals, B_J=Σ∫θ k_j τ_j g². If
N_J≤(1−β)P_J+B_J,
then
Σ∫θ k_j G≥Σ∫θ k_j Q/2+β P_J−B_J.
This is not the previously exhausted criterion: it can use more of the *unallocated* positive response while preserving half fresh Q and β of the newly assigned response. All earlier retained P fractions remain absent. The pointwise criterion can fail on all members, and even the new relaxed criterion can fail on individual members while passing as a group. For example algebraic (not inferred NS) two cells P=10 each, B=1 each, N=6.1 and10.5: both old conditions fail, the second is truly adverse, yet ΣN=16.6≤17=(3/4)ΣP+ΣB, so group net≥3 (actual3.4), retains βP=5 with paid term B=2. This only demonstrates logical nonempty condition, not actual fluid occurrence.

For each fixed t, sum only once over disjoint selected groups/ownership, so Σ B_J≤Cδ(Z+a) from τ_j=(Rν/r_j)^δ(1+a/Z), and time integral finite on every prefix. Use no other dissipation. If preserving only earlier fractions, β=0 is legitimate on new fresh owner. It does not release an earlier P reserve. This is a genuine rigorous sufficient source selection; no claim it covers all time or shells. A global bound still requires control of Σ(N−P) on the unselected groups; replacing it by a named unresolved scalar margin would not be a solution.

## 3. Material-diffusive law of the actual integrated half-positive margin
The requested margin M_H=P/2−N is tr(Φ(T)R) with
Φ(λ)=(3λ−|λ|)/4, i.e. λ/2 for λ≥0 and λ for λ<0.
The exact signed net is Hnet=tr(TR). Note M_H=(3/4)Hnet−(1/4)tr(|T|R), and M_H is NOT Hnet+ divided by 2 minus its adverse scalar part. The spectral convention z=(B,m) is fixed; changing by a nonorthogonal congruence would change Φ.

For any smooth positive spectral width e, set Φ_e(T)=(3T−sqrt(T²+e² I))/4, using symmetric functional calculus. No eigenvector denominator. Define L=D₂−νΔ_X with common translation and full pressure as in 768a517... . On nonzero endpoint speeds:
LT=−D_U T[g_U]−D_V T[g_V]+D_nT[(d−qn)/ρ]−νΣ_j D²_(U,V)T[(a_j,b_j),(a_j,b_j)].
LR=Σ_i(s_i z_iᵀ+z_i s_iᵀ−2νΣ_j ∂_j z_i ∂_j z_iᵀ); s_i derives from −G_U²−K_p,U and −G_V²−K_p,V. Full deformation, rotation, pressure Hessian and diffusion are included.
For fixed e,
LΦ_e(T)=DΦ_e(T)[LT]−νΣ_j D²Φ_e(T)[∂_j T,∂_j T],
L tr(Φ_e(T) R)=tr((LΦ_e)R)+tr(Φ_e LR)−2νΣ_j tr((∂_j Φ_e)(∂_j R)).
The matrix derivative is defined by integral divided differences, valid at repeated eigenvalues. The weighted second derivative has no fixed sign (exact matrix counterexample 6239f81... applies; scalar concavity does not make matrix-weighted curvature signed). Hence one must retain both projected gradient evolution and matrix evolution; cannot infer braking from concavity.

Let W_j=χ_j(ρ)ρ^-3 θ_j actual ownership. For smooth approximating weights and h away zero,
d/dt Σ∫W_j tr(Φ_e(T)R)
=Σ∫W_j L tr(Φ_e(T)R)+Σ∫(D₂W_j+νΔ_X W_j) tr(Φ_e(T)R).
The second sum is the actual moving radial/owner transfer including time and common-X derivatives. D₂ρ=q, ∇_Xρ=0. Full original h at speed zero requires its regularized derivative audit, not an unjustified uniform limit on separate terms. This is a joint exact derivative law of margin at smooth parameters, not a sign assertion. For discontinuous masks use suitably defined weak distributions; do not claim independent smooth derivative of arbitrary owner. The next estimate controls the purely spectral approximation uniformly without such derivatives.

## 4. New uniform spectral-crossing approximation error on the actual owner
Index fixed dyadic annuli r_j=R0·2^-j, j≥0 (or any fixed shifted indexing with finite outer shells). Choose e_j=ε v0 2^-δj with fixed v0>0 in velocity units, ε>0 and δ>0. These widths are independent of time, adaptive Rν, fluid amplitude and mask. At every symmetric T, including repeated or zero eigenvalues,
||Φ_{e_j}(T)−Φ(T)||op≤e_j/4,
since 0≤sqrt(λ²+e²)−|λ|≤e. As R≥0, |tr((Φ_e−Φ)R)|≤(e/4)tr R. For each displacement ∫tr R≤4Z by B=a−b,m=(a+b)/2 and invariance of translation. Since each annular kernel has uniform finite mass and 0≤θ_j≤1,
Σ∫W_j |M_{H,e_j}−M_H| ≤ C Σ e_j Z ≤ Cδ ε v0 Z.
Integrating on any smooth prefix yields ≤ Cδ ε v0 E0/ν from exact finite energy clock. This is uniform in shell count, smallest radius, reactivation count, speed magnitude and time prefix. It does not require bounded D3 or P,N individually near a potential singularity. For each finite smooth prefix the difference converges in L1 time uniformly in the shell cutoff; derivative difference tends to zero against compactly supported time tests, bounded by the same RHS times ||test′||∞. Thus the *spectral regularization error itself* can be eliminated globally without eigenvalue-gap loss or time-moving spectral ε. It does not bound individual matrix curvature terms or the actual margin; no new coercive credit. Use fixed widths also for splitting P,N independently (error e_j/2 each). This is distinct from smoothing h at zero endpoint speeds and from approximating masks; neither error is silently claimed controlled by this estimate.

## 5. Actual sampled mechanism: signed components of same original path
From completed lifecycle audit 51860740850, using the same 160/14/GL3 reconstruction and illustrative outer remainder throughout original native N192 history (not the R³ complete owner):
|t|b (actual pair)|b′|Q/2|Γ|−L|Hnet|
|---|---|---|---|---|---|---|
|.600|1.3071463|1.1139050|16.3239696|18.2575833|-10.6845867|23.8969662|
|.650|1.3617577|1.0693296|17.9780101|19.3383143|-11.0236464|26.2926779|
|.66825|1.3811050|1.0505742|18.6309296|19.7249387|-11.1368286|27.2190397|
Changes .600→.66825: half-Q 2.30695998, Γ 1.46735539, loss -0.45224191, net 3.32207345. The actual *net Hessian strengthening* in this sampled illustrative mask comes from both increase of the matching square and increase of curvature term despite a growing inverse-square loss. Global H also increases 3.00478→3.09951, and critical S′ rises86.9890→104.4520; negative critical pressure strengthens −1.89546→−16.46944 but radial feed grows88.9880→121.0661. Do not equate the local axial pair and full shell or infer causality from three samples; moving illustrative flags may contribute, so full material law and frozen-owner comparisons are needed. No evidence that this compensation lasts indefinitely, or that numerical periodic mask is the continuum owner. Spectral margin on these later shells still requires actual T projector quadrature.

## 6. Status
All previous shares and 3/4 D3 intact. The exhausted-half criterion is now explicitly excluded as a second debit; distinct fresh groupwise sufficient selection and uniform spectral width error proved. Universal remaining signed cumulative bound still open.