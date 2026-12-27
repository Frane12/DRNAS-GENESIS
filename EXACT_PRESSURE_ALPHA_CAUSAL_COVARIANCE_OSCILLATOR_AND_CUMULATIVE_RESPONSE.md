# Actual pressure causal feedback in original signed alpha bridge: exact material Hessian, covariance oscillator and cumulative response

**DOKAZANO:** exact pressure-density material law cancels explicit stretching against Hessian-basis evolution; full Poisson commutator retains pressure, deformation, rotation and viscosity. Centered pressure covariance has an exact coupling back to dimensionless gradient/covariance storage X and retained F1. Joint paired pressure response cancels its own cross transfer; an exact cumulative necessary response inequality holds through arbitrary active episodes. **OTVORENO:** proof of uniform signed compensation or necessary divergent response under all possible fixed-fluid histories. No local monotonicity/preokret or new J_E/A, ¾D3.

## Full material pressure Hessian and sign audit

Use same actual smooth unforced NS solution on R³ (adequate Sobolev/decay on compact prefixes, no future norm bound) or periodic torus. A_mat=∇u with entries A_ij=∂_j u_i, S symmetric, Ω skew, H_p=∇²p, q=Sω=A_mat ω since Ωω=0. L=−Δ, D_t=∂t+u·∇, \(\mathcal L=D_t-\nu\Delta\). Exact
\[
 D_t A_{\rm mat}=-A_{\rm mat}²-H_p+\nu\Delta A_{\rm mat},\quad
 \mathcal L\omega=q,\quad Lp=\mathrm{tr}(A_{\rm mat}²).
\]
For scalar p, differentiate material gradient twice:
\[
 D_t(\partial_{ij}p)=\partial_{ij}D_tp
 -(\partial_i u_l)\partial_{lj}p
 -(\partial_j u_l)\partial_{li}p
 -(\partial_{ij}u_l)\partial_l p .
\]
Thus
\[
 \mathcal L H_p=\nabla²\mathcal L p-A_{\rm mat}^\top H_p-H_p A_{\rm mat}
                -\sum_l(\partial_l p)\nabla² u_l.
\]
Exact index symmetry of H_p gives
\[
 2q·H_p\omega-\omega·(A_{\rm mat}^\top H_p+H_pA_{\rm mat})\omega=0 .
\]
No special geometry or assumption of sign; it is the full material stretching/basis cancellation. Define local original normalized pressure source
\[
 z_p=-\omega·H_p\omega/Z,\quad P_0=\int z_p .
\]
This is exactly the pressure part of original \(\mathcal T\) in alpha bridge since div(∇p⊗ω)=H_pω (divω=0). Full product diffusion gives
\[
 \mathcal L z_p=\mathcal P-2k z_p,\quad k=Y/Z=Z′/(2Z),
\]
\[
 \mathcal P=-\omega·\nabla²\mathcal L p\,\omega/Z
 +Z^{-1}\sum_l(\partial_l p)\,\omega·\nabla²u_l\,\omega
 +\frac{2\nu}{Z}\sum_l(\partial_l\omega)·H_p(\partial_l\omega)
 +\frac{4\nu}{Z}\sum_l(\partial_l\omega)·(\partial_l H_p)\omega .
\]
In computing \(\mathcal L(\omega·H_p\omega)\) the two identical mixed diffusion contractions with ∂H_p each have coefficient −2ν, yielding −4ν, and the remaining ∂ω H_p ∂ω has −2ν; both reverse sign in z_p. The last −2k z_p comes from derivative 1/Z, not damping assumption. No terms discarded.

Poisson commutator \([D_t,L]=2\,\mathrm{div}(S\nabla)\) follows entrywise: \([D_t,-\Delta]f=(\Delta u)\cdot\nabla f+2\partial_i u_j\partial_{ij}f\). Then
\[
 \begin{split}
 L(D_tp)&=D_t\mathrm{tr}(A_{\rm mat}²)-[D_t,L]p\\
 &=-2\mathrm{tr}(A_{\rm mat}³)-2\mathrm{tr}(A_{\rm mat}H_p)
 +2\nu\mathrm{tr}(A_{\rm mat}\Delta A_{\rm mat})-2\,\mathrm{div}(S\nabla p).
 \end{split}
\]
Since \(\mathcal Lp=D_tp+\nu Lp\) and \(L^2p=-2\mathrm{tr}(A_{\rm mat}\Delta A_{\rm mat})-2\sum_l\mathrm{tr}[(\partial_l A_{\rm mat})²]\), common viscous trace cancels exactly:
\[
 L\mathcal Lp=-2\mathrm{tr}(A_{\rm mat}³)-2\mathrm{tr}(A_{\rm mat}H_p)
              -2\,\mathrm{div}(S\nabla p)-2\nu\sum_l\mathrm{tr}[(\partial_l A_{\rm mat})²].
\]
Equivalently \(-2\mathrm{tr}(S³)-\tfrac32\omega·S\omega-4 S:H_p-(\Delta u)\cdot\nabla p-2\nu\sum_l\mathrm{tr}[(\partial_l A_{\rm mat})²]\), since div S=Δu/2, trace A³=trace S³+3trace(SΩ²), Ω²=(ωωᵀ−|ω|²I)/4. All nonlocal pressure contributions retained. Pressure gauge constant irrelevant after Hessian. Viscous trace is not a nonnegative square of A_mat in general; no sign inference.

## Mean and centered pressure source

Recall density ρ=|ω|²/Z, j=ω·q/Z,d=|∇ω|²/Z,h=j−kρ,g=h−νd, \(\mathcal Lρ=2g\). Fixed ε>0, r=ρ+ε,v=logr,b=log(1+ρ/ε),B=∫ρb,W=b−B; C=∫bg,I=∫r|∇v|²,D_b=∫bd,K=C+νI/2+2νD_b. This is the actual joint storage in prior dd4d80... and b029bac..., not a pressure-specific model. No F1 I or D_b discarded.

Define
\[
 d_p=z_p-P_0ρ,\quad \int d_p=0,\quad P_W=\int b d_p=\int W z_p.
\]
Integrating pressure-density evolution gives \(P_0'=\int\mathcal P-2kP_0\). Then
\[
 \mathcal L d_p=\mathcal P-\rho\int\mathcal P-2k d_p-2 P_0g .
\]
As \(\mathcal L b=2g/r+\nu|\nabla v|²\), full product integration:
\[
 P_W'=\int W\mathcal P-2kP_W-2P_0 C
       +2\int g d_p/r+\nu\int d_p|\nabla v|²-2\nu\int\nabla v·\nabla d_p.
\]
Equivalent uncentered form uses \(-B'P_0\) and z_p instead of d_p in mixed terms; these are the same signed law by exact B′ from earlier bridge. Not independent budgets.

Mean and centered pressure play different physical roles. Original I_thr,s pressure contribution is ξ P_0/(2ν²c²), while X_s pressure from K′ is P_W/(2ν²c²B). The full matched source uses \(P_0+P_W/B=(\int b z_p)/B\), same history. Thus possible positive mean pressure with zero instantaneous P_W does not establish a simultaneous X response; nor does it establish absence of delayed response. One must examine exact centered evolution above.

## Paired pressure response on original energy clock

s=log(U0/U), s′=2νc,c=Z/U,χ=k/(νc), ξ actual activation from original threshold (zero off active). X=K/(ν c B), and previous B′=2K+L_B gives \((\log B)_s=X+L_*\) with L_*=L_B/(2νcB). Also \((\log c)_s=1+\chi\). Define dimensionless pressure channels
\[
 \hat p=P_0/(2\nu² c²),\quad y=P_W/(2\nu²c²B),\quad
 E_*=(I/2+2D_b)/(cB),\quad
 J_0=\frac{\int\mathcal P}{4\nu³ c³}.
\]
Define \(\mathcal J_W\) exactly as
\[
 \mathcal J_W=
 \frac{\int W\mathcal P+2\int g d_p/r+\nu\int d_p|\nabla v|²-2\nu\int\nabla v·\nabla d_p}
 {4\nu³ c³ B}.
\]
Then exact normalized laws:
\[
 \hat p_s=J_0-(2+3\chi)\hat p,
\qquad y_s=\mathcal J_W-(2+3\chi+X+L_*)y-\hat p X+\hat p E_* .
\]
The cross \(-\hat p X+\hat p E_*\) comes from full \(-2P_0 C\) normalization in pressure covariance and C/(ν c B)=X−E_*. F1 contribution E_* is essential; if its measured net nearly cancels, keep it.

Exact dimensionless original gradient storage law is
\[
 X_s=y+R_X-(1+\chi)X-X²-L_*X
\]
where \(R_X=K'_{\mathrm{not\ pressure}}/(2\nu²c²B)\), keeping every other signed term of K′ from c503d.../dd4d80... (including actual mixed viscosity, stretching/deformation, F1 and centering). Not an assumed bounded error term. In particular no claim that a positive pressure mean alone produces y positive: if y≡0 on an interval and \(\hat p>0,X<E_*\), the exact signed jerk/mixed \(\mathcal J_W=-\hat p(E_*-X)\) is required there. Such compensation is not ruled out.

To expose real paired feedback without artificial divisor estimates, define
\[
 V=B X=K/(\nu c),\quad Y_p=B y=P_W/(2\nu²c²).
\]
Then exact first-order response:
\[
 V_s=Y_p+B R_X-(1+\chi)V,\qquad
 (Y_p)_s=-\hat p V-(2+3\chi)Y_p+B\mathcal J_W+\hat p B E_* .
\]
All B-motion terms, including original X², cancel when forming V. Thus the original \(-\xi X²\) is **not another independently spendable positive term** of this paired storage. Weighted V²=B²X² may not control ξX² as B→0.

Let \(\hat p_+=\max(\hat p,0),\hat p_-=\max(-\hat p,0)\), and \(\mathcal E=(Y_p²+\hat p_+V²)/2\). Positive part of AC pressure coefficient is AC, derivative 1_{p̂>0} p̂_s a.e., no reset at contacts. Exact paired energy:
\[
\begin{split}
 \mathcal E_s+(2+3\chi)Y_p²+(2+\tfrac52\chi)\hat p_+ V²
 ={}&Y_pB\mathcal J_W+\hat p_+ V B R_X+\hat p B E_*Y_p\\
 &+\hat p_- VY_p+\tfrac12 1_{\hat p>0}J_0 V² .
\end{split}
\]
The transfer \(Y_p(-\hat p V)+\hat p_+ VY_p\) cancels exactly where p̂≥0, leaving signed p̂_- VY_p on adverse negative mean. True coefficient p̂_s included in left damping and last term. On active χ>ℓ_thr≥1 these damping coefficients positive, no lower bound for p̂ or B; off active retain actual sign. If applying ξ to this law, derivative of ξE gives +ξ_s E (not discarded). No density or threshold monotonicity, no obligatory sign sequence. This paired storage is diagnostic, not yet uniform coerced alpha.

For smooth enough compact prefixes the equivalent second-order causal equation
\[
 V_{ss}+(3+4\chi)V_s+
 [\chi_s+(2+3\chi)(1+\chi)+\hat p]V
 =(B R_X)_s+(2+3\chi)B R_X+B\mathcal J_W+\hat p B E_*
\]
shows actual pressure and geometry in one response; do not assume its coefficient positive, and use first-order system when derivative bounds unavailable.

## Exact necessary cumulative response through arbitrary active episodes

From y_s equation, let d_y=2+3χ+(log B)_s. On any compact history interval [s0,s1] with actual locally AC ξ (including all transitions):
\[
 \int_{s0}^{s1}\xi\hat p X\,ds=
 \int_{s0}^{s1}\xi(\hat p E_*+\mathcal J_W-d_y y)\,ds
 +\int_{s0}^{s1}\xi_s y\,ds-[\xi y]_{s0}^{s1}.
\]
This is an exact signed necessary relation; all pressure feeding, lag, normalization, F1 and endpoint terms included. Therefore by Cauchy,
\[
 \left(\int\xi X²\,ds\right)\left(\int\xi\hat p²\,ds\right)
 \ge
 \left|\int\xi(\hat p E_*+\mathcal J_W-d_y y)\,ds
   +\int\xi_s y\,ds-[\xi y]\right|².
\]
No denominator if pressure square integral zero; the inequality then states the exact signed bracket vanishes. If mean pressure×F1 demand persists with no corresponding signed jerk/transport/activation compensation, the right side measures a necessary response from original negative square X². This provides a concrete diagnostic on the same history, not a proof of infinite-time price. The pressure-square integral and signed non-cancellation are not known uniformly from original finite energy, and no positive bound on ξ, B or the bracket is assumed. A local p̂>0, y=0 event does not settle delayed causality.

The precise remaining analytic task is to bound the actual joint jerk/pressure-covariance forcing and remaining original R_b+activation/endpoint sources on arbitrary fixed-fluid histories, including B→0. Existing finite compact-prefix variation and numerical temporal correlations do not prove this. No extra J_E/A, ¾D3, no assumption of mandatory preokret, no global regularity claim.
