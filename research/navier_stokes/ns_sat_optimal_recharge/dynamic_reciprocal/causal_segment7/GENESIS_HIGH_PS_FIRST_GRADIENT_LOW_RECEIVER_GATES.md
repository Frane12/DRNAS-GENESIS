# Actual high pressure first-gradient interaction: low velocity, gradient and pressure-gradient legs

**DOKAZANO restricted source gates** in full same-history ν>0 R³, hypothetical finite T* (fixed-data enstrophy floor as prior). Companion 8f37e4... exact first-gradient high donor formula, 62e918... low donor/Reynolds and pressure-square ownership, 34d7997... original PS. No future norm or U floor, no J_E/A,¾D3. These are additional explicit source sectors, not a proof net reaction dominates high complement, and alternative to merging whole high donor into V_H.

Recall actual high transport donor \(v=u_H\) solenoidal (after low donor paid), \(S_v=\operatorname{sym}\nabla v, A=\nabla u,A_v=\nabla v\), \(g_h=\nabla p_h, H_h=\nabla²p_h\), pressure output K as prior. Exact high commutator
\[
C_h(v)= -\int p_h T_v Lp_l+\int g_h·S_v g_h
+\int g_h·[(A_v A+A A_v)u+\operatorname{tr}(A_v A)u].
\]
First mixed low p_l term already paid 8f37e4... . The following split uses actual full high donor formula; **not** simultaneously pay low Reynolds legs §3 of 62e918... or merge full V_H without recomputing residual. Same C_h normalization in PS \(\xi/(4ν³c² Z)\) per s, equivalently physical dt \(\xi U/(2ν²Z²)\); for Young inside pressure inner bracket C_h/(2ν), same original negative D_h/2.

## 1. Pure pressure strain with at least one lower pressure-gradient Fourier leg

Split actual full \(g_h=g_L+g_R\) by smooth low scalar Fourier P_B, \(g_L=P_B g_h,\ g_R=(1-P_B)g_h\). Smooth overlap allowed, exact
\[
\int g_h·S_v g_h = \int g_R·S_v g_R
+\int g_L·S_v g_L+2\int g_L·S_v g_R
\]
since S_v symmetric. No derivative B′ here because splitting instantaneous source only, not pressure storage; actual K′ from pressure output remains separate PS. Full pressure Fourier \(|\hat p(k)|≤C U\) and |χ_h|≤1 give \(\|g_L\|∞≤C B^4 U\), radial integral of |k|; \(\|g_{L,R}\|₂≤C\|g_h\|₂≤C Z^{3/4} A^{1/4}\) (full pressure gradient CZ applied u·∇u, Sobolev). \(\|S_v\|₂≤C\sqrt Z\). Thus summed low pressure-gradient legs absolute ≤C B^4 U Z^{5/4} A^{1/4}. Normalize actual PS commutator coefficient:
\[
\int_{\rm mask} |\text{low }g\text{ legs}|/(4ν³ c² Z)ds
\le C_\nu\int B^4 U²(A/Z²)^{1/4}Z^{-1/4}dt .
\]
On actual pointwise \(B^4 U²≤C_B Z\) (fixed units), finite by Hölder \(\int(A/Z²)^{1/4} Z^{3/4}\). No sign assumption; pure high g_R S_v g_R remains. This is a true lower pressure-gradient frequency gate inside actual high output p_h; if B below K may be empty, no guaranteed coverage. It doesn't consume D_h square. Optional alternative actual pure strain μ_p selector (8f37e4...) may use retained square, but recompute after splitting and don't treat same low legs twice.

## 2. First-gradient derivative matter: low velocity receiver even with high gradients

Define trilinear tensor-vector
\[
\mathcal B(A_v,A,u)=(A_v A+A A_v)u+\operatorname{tr}(A_v A)u .
\]
Actual derivative source \(C_{\rm der}=\int g_h·\mathcal B(A_v,A,u)\) is linear in each of three slots; all full tensor signs retained in definition. Split actual velocity slot \(u=u_L+u_R\) by smooth low P_D, ∥u_L∥∞≤C D^{3/2}√U. Neither A_v nor A assumed low. Sobolev \(\|g_h\|_6≤C\|H_h\|₂,\ \|A\|_{12/5},\|A_v\|_{12/5}≤C Z^{3/8} A^{1/8}\) (interpolation L²,L6, projector uniformly bounded; actual high v gradient L²/Sobolev). Then
\[
|C_{{\rm der},uL}|\le C D^{3/2}U^{1/2}Z^{3/4} A^{1/4}\|H_h\|₂ .
\]
A true fraction δ_u>0 of same pressure Hess reaction:
\[
|C_{{\rm der},uL}|/(2ν)\le \delta_u\|H_h\|₂²/2
+C_{\nu,\delta_u}D^3 U Z^{3/2}A^{1/2}.
\]
Inside PS true common inner prefactor \(\xi/(2ν²c² Z)\) per s (physical U/(ν Z²)dt), positive low cost normalized ≤C ∫ \(D^3 U²(A/Z²)^{1/2}Z^{1/2}dt\). Actual \(D^3 U²≤C_D\) makes finite via two original L¹ clocks. Low velocity slot paid even if derivative donor/other gradient arbitrarily high. D can grow with energy decay, no U floor. No claim this is universally sufficient coverage. Remaining only u_R slot (for this derivative source) before next exact split.

## 3. On remaining high velocity, one low gradient slot

For \(C_{{\rm der},uR}\), split both gradient slots independently with fixed smooth source radius D_G:
\(A_v=A_{v,L}+A_{v,R}\), \(A=A_L+A_R\). Exact trilinear decomposition
\[
\mathcal B(A_v,A,u_R)=
\mathcal B(A_{v,R},A_R,u_R)+\mathcal B(A_{v,L},A,u_R)
+\mathcal B(A_{v,R},A_L,u_R).
\]
No duplicated low-low; if donor v already high, \(A_{v,L}\) may be zero or smooth transition, retain actual. Low gradient ∞≤C D_G^{5/2}√U (Fourier Cauchy, v low/high multiplier≤1), other gradient L²≤C√Z; high velocity \(u_R\) L³≤C U^{1/4}Z^{1/4} from fixed smooth multiplier bounded L³. Pair g_h L6 and Hölder (∞,2,3)→6/5:
\[
|C_{{\rm der},A_{\rm low}}|\le C D_G^{5/2}U^{3/4}Z^{3/4}\|H_h\|₂.
\]
Use another explicitly disjoint fraction δ_A of pressure square (sum δ_u+δ_A <1 unless no remaining square desired):
\[
|C_{{\rm der},A_{\rm low}}|/(2ν)\le \delta_A\|H_h\|₂²/2
+C_{\nu,\delta_A}D_G^5 U^{3/2}Z^{3/2}.
\]
Normalize physical dt gives C ∫ \(D_G^5 U^{5/2}Z^{-1/2}dt\). Actual \(D_G^5 U^{5/2}≤C_G Z^{1/2}\) suffices on finite T*. No future A. Remaining derivative source exact triple high \(\int g_h·\mathcal B(A_{v,R},A_R,u_R)\), not claimed finite.

## 4. One reaction ownership and genuine remaining high interaction

Start PS pre-square pressure bracket \(-D_h/2+\langle H_h,QG_{\rm eff}\rangle+C_h(v)/(2ν)\) with actual high donor C formula after low donor paid. Remove mixed low p_l and lower pressure-gradient legs by above finite linear source costs; remove low velocity and low gradient derivative legs by the two assigned fractions. Exact \(D_h\ge\|H_h\|²\), total available negative coefficient one. Now retain
\[
-\frac{1-\delta_u-\delta_A}{2}\|H_h\|²-\frac12(D_h-\|H_h\|²)
+\langle H_h,QG_{\rm eff}\rangle
+\frac1{2ν}\left[\int g_R S_v g_R+\int g_h·\mathcal B(A_{v,R},A_R,u_R)\right]
\]
and actual all other geometric, activation, normalization, pressure stock terms. The remaining square completion if used has positive geometry coefficient \(1/[2(1-\delta_u-\delta_A)]\), not old1/2 plus extra free credit. If additionally use prior G_eff low-gradient δ gate, include it in total fraction, recompute whole high expression; don't spend D_h twice. No claim arbitrary cutoff choices necessarily improve net source because high coefficient can grow and actual high modes may dominate. All signed high interactions retained, can cancel jointly; no individual monotonicity.

No pointwise inference from low ρ to low velocity/strain. The paid sectors are actual Fourier receiver/donor conditions or legitimate cut choices with known original clocks, not replacing full pressure by local surrogate. They hold for arbitrary repeated regeneration and integrated signed histories with harmonic w≤1, but only selected source pieces. The true surviving high triple derivative interaction, high pressure strain, high centered geometry and activation in original PS remain unresolved. **GLOBAL REGULARITY — OPEN**, no new J_E/A,¾D3.
