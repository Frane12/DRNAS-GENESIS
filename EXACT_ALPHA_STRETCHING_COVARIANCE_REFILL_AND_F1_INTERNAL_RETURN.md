# Actual stretching covariance-driven refill: exact joint covariance and gradient return in original alpha storage

**DOKAZANO:** exact signed stretching covariance law on same full NS history; direct centered-pressure source and mean-covariance reaction cancel in positive gradient/F1 return when recombining actual X. This identifies actual covariance-driven refill without giving it a new energy account or double-counting a favorable square. **OTVORENO:** cumulative control of the actual signed nonpressure covariance/gradient forcing and original augmented residual. No new J_E/A, ¾D3.

## Full material stretching and covariance source

Use original raw moments U,Z,A,P,Y and normalizations c=Z/U,k=Y/Z,p=P/Z,m=A/Z, q=Sω=A_matω, A_matij=∂_j u_i. Fixed ε>0, ρ=|ω|²/Z, j=ω·q/Z,d=|∇ω|²/Z,h=j−kρ,g=h−νd, r=ρ+ε,v=logr,b=log(1+ρ/ε),B=∫ρb,W=b−B. Original C=∫bg,I=∫r|∇v|²,D_b=∫bd,K=C+νI/2+2νD_b. Full material NS \(\mathcal L=D_t-\nu\Delta\), \(\mathcal L\omega=q,\mathcal Lq=-\mathrm{div}F\), \(F=\nabla p_{\rm pressure}\otimes\omega+2\nu\sum_l\partial_lu\otimes\partial_l\omega\). Then
\[
 \mathcal L j=T_j-2k j,\qquad
 T_j=Z^{-1}(|q|²-\omega·\mathrm{div}F-2\nu\sum_l\partial_l\omega·\partial_l q),
 \quad p'=\int T_j-2kp.
\]
Exact index contraction comes from full material product \(\mathcal L(\omega·q)=|q|²-\omega·\mathrm{div}F-2\nu\nabla\omega:\nabla q\); derivative 1/Z gives −2kj. Pressure piece of T_j exactly z_p=−ω·H_pω/Z from prior pressure law, with no projection removed.

Define actual stretching deviation \(d_j=j-pρ\), gradient deviation \(d_d=d-mρ\). Both integrate zero. Since p−νm=k,
\[
 g=d_j-\nu d_d,\quad
 C_p=\int b d_j=\int W(j-pρ),\quad C_d=\int b d_d=D_b-mB,\quad
 C=C_p-\nu C_d.
\]
Then exact material law
\[
 \mathcal L d_j=T_j-\rho\int T_j-2k d_j-2p g
\]
from \(\mathcal Lρ=2g\). With \(\mathcal L b=2g/r+\nu|\nabla v|²\), full spatial product integration gives:
\[
 C_p'=\int W T_j-2k C_p-2p C+2\int g d_j/r
      +\nu\int d_j|\nabla v|²-2\nu\int\nabla v·\nabla d_j .
\]
In particular \(2\int g d_j/r=2\int d_j²/r-2ν\int d_j d_d/r\): a true positive covariance production and signed gradient exchange, not assumed damping. Centering drift \(-2k C_p-2p C=-2(k+p)C_p+2νp C_d\) can raise negative covariance, not universal sign of actual energy. Other pressure, transport, deformation and viscosity terms remain fully signed in T_j and cross terms.

Corresponding actual gradient covariance law (prior C_d identity):
\[
 \mathcal L d_d=T_d-\rho\int T_d-2k d_d-2m g,\quad
 C_d'=\int W T_d-2k C_d-2m C+
 2\int g d_d/r+\nu\int d_d|\nabla v|²-2\nu\int\nabla v·\nabla d_d,
\]
\[
 T_d=2Z^{-1}[\nabla\omega:\nabla q-\nabla\omega:(\nabla\omega A_{\rm mat})-\nu|\nabla²\omega|²],
 \quad m'=\int T_d-2km .
\]
These two mean-reactions form a single rank-one centered transfer; in C=C_p−νC_d they combine to −4kC, not two independent damping terms. The alternative combination m C_p−p C_d cancels common mean coupling only before m′,p′ weights; no omitted derivatives or separate claimed control.

## Exact dimensionless covariance refill and positive geometry F1

Same s=log(U0/U), s′=2νc, χ=k/(νc), ξ actual threshold, \((\log c)_s=1+\chi\), \((\log B)_s=X+L_*\) from prior bridge. Let
\[
 x_p=C_p/(\nu c B),\quad D_*=(D_b+I/2)/(cB),\quad D=m/c+D_*\ge0,
 \quad E_*=(I/2+2D_b)/(cB),\quad \pi=p/(\nu c)=\chi+m/c .
\]
Exact K decomposition from earlier:
\[
 K=C_p+\nu m B+\nu D_b+\nu I/2,\qquad X=K/(\nu c B)=x_p+D.
\]
Do not set F1 D_b or I to zero even if measured net nearly canceled.

Write y=P_W/(2ν²c²B), P_W=∫W z_p, same actual pressure covariance. Define J_p to be the exact non-direct-pressure covariance source
\[
 J_p=\frac{\int W(T_j-z_p)+2\int g d_j/r+\nu\int d_j|\nabla v|²
            -2\nu\int\nabla v·\nabla d_j}{2\nu² c² B}.
\]
No assumed boundedness. Then normalized C_p law:
\[
 (x_p)_s=y+J_p-[1+2\chi+(\log B)_s]x_p-\pi(X-E_*).
\]
Here −2kC_p contributes −χx_p; (νcB)^−1 differentiation contributes −[1+χ+(logB)_s]x_p; −2p C contributes −π(X−E_*). All divisor and mean terms retained. This is the actual nonpressure covariance refill source, not a pressure-only model.

The prior true X law is
\[
 X_s=y+R_X-[1+\chi+(\log B)_s]X,
\]
where R_X exact nonpressure K′ source divided by 2ν²c²B. Subtract:
\[
 D_s=R_X-J_p+\chi x_p-[1+\chi+(\log B)_s]D+\pi(X-E_*).
\]
Thus direct centered-pressure y cancels **exactly** in D_s. Pressure still affects q,g through real full evolution; no statement of absence of pressure physics. Nor does D_s have favorable sign merely because D≥0.

For explicit physical F1 return, write D=(mB+D_b+I/2)/(cB). Actual
\[
 \begin{split}
 D_b'&=\int bT_d-2kD_b+2\int dg/r+\nu\int d|\nabla v|²-2\nu\int\nabla v·\nabla d,\\
 I'&=-2\nu\int r|\nabla²v|²-2\int r\nabla v·S\nabla v
       +4\int\nabla v·\nabla g-2\int g|\nabla v|² .
 \end{split}
\]
Therefore
\[
\begin{split}
 (mB+D_b+I/2)'={}&\int(b+B)T_d-2k(mB+D_b)+m B'
  +2\int dg/r+\nu\int d|\nabla v|²-2\nu\int\nabla v·\nabla d\\
 &-\nu\int r|\nabla²v|²-\int r\nabla v·S\nabla v
    +2\int\nabla v·\nabla g-\int g|\nabla v|² .
\end{split}
\]
Divide by 2νc²B and include derivative −[1+χ+(logB)_s]D for D_s. B′ is actual
\(2C+2∫gρ/r-\nu I-\nu\epsilon I_0\). This exact explicit route agrees with X_s−x_p,s and includes every actual F1 deformation, diffusion and centering term. Although \((b+B)T_d\) has favorable higher Hess part, **it is not independent credit**: this is K−C_p algebra and earlier μ/B alpha matching already consumed B portion in original T source. Do not separately retain the old b+B square.

## Joint covariance↔gradient transfer in existing X² store

Actual quadratic store Q_st=ξ X²/2 (from same augmented pressure-X H in bd608...):
\[
 (Q_{\rm st})_s=\xi X(x_{p,s}+D_s)+\xi_s X²/2 .
\]
Before any absolute estimate, split two signed parts:
\[
\begin{split}
 \xi X x_{p,s}={}&\xi X y+\xi X J_p-
 \xi[1+2χ+(\log B)_s]X x_p-\xi\pi X(X-E_*),\\
 \xi X D_s={}&\xi X(R_X-J_p)+\xiχ Xx_p
 -\xi[1+χ+(\log B)_s]X D+\xi\pi X(X-E_*).
\end{split}
\]
The mean covariance terms −ξπX(X−E_*) and +ξπX(X−E_*) cancel **exactly**. Thus a seemingly new negative −ξπX² cannot be counted separately together with full F1 D_s return. The extra χ Xx_p from D return cancels the χ difference in covariance damping. Combined common normalization exactly \(-\xi[1+χ+(log B)_s]X²\), same as original full X law. This is why a local relaxation of x_p alone is not net physical dissipation or genuine new recharge control. For illustration when a_p=1+2χ+(logB)_s≥0,
\(-a_p X x_p=-a_p(X-D/2)^2+a_p D²/4\); it can be positive for 0<X<D even with x_p<0, but its apparent gain must be combined with actual D drift, not claimed as extra source.

After summing, pressure exchange in Q_st again ξX y=ξXz−ξX p_hat, and the ξ X z_+ part cancels against pressure store derivative exactly as in bd608.... All previous augmented endpoint and signed activation law retained. No new storage or energy budget introduced. This decomposition identifies how actual nonpressure covariance refill can shrink X² while X<0, then refill it after crossing X=0, without any necessary pressure sign change or large jerk. The true CORE finite same-history test 9e381325069778685dbda2229281c27664b27f07 exhibits such covariance-driven refill with small signed jerk. It is not a proof of infinite repeated regeneration.

The same identities integrate over arbitrary disjoint actual recharge/depletion intervals or measurable rising sets of ξH, ξX²/2 and ξz_+ (previous ownership law). For any actual interval [a,b],
\[
 \Delta(\xi X²/2)=\int_a^b \xi X x_{p,s}+\xi X D_s+\xi_s X²/2 .
\]
Internal algebraic stock exchange also satisfies integration by parts \(\int \xi X x_{p,s}=[\xi x_p²/2+\xi D x_p]-\int\xi_s(x_p²/2+D x_p)-\int \xi x_p D_s\); adding actual D part telescopes full ξX²/2. All threshold motion and endpoint appearances exact, no finite number or sign of episodes assumed. This separates genuine exterior signed source \(\xi X J_p+\xi X(R_X-J_p)\) from internal normalization and center exchange; it is not itself a bound.

## Why existing F1/energy budgets do not close this remaining forcing

Actual positive covariance production term \(2∫d_j²/r\le2V_S/Z\), V_S=||q−pω||₂², since d_j=ω·(q−pω)/Z and ρ/r≤1. After normalization in J_p it is ≤2ζ/B with ζ=U² V_S/(2ν²Z³), not an integrable known bound at arbitrary preterminal time; neither B floor nor uniform ∫ζ/B follows from existing energy. The mixed gradient/Fisher contraction −2ν∫∇v·∇d_j combines with actual I derivative in full K, already used in μ/B matching. It is not a separate paid budget. D_b uses full gradient with log weight; prior orientation entropy bounds transverse F1 with different amplitude weights and do not give uniform D_b or D_s. No double counting.

Thus current minimal true signed cumulative task remains control of the actual augmented RHS and adverse coefficients in 4d05cda.../0f620eda..., now with exact covariance/gradient forcing ξX J_p+ξ X(R_X−J_p) together, original nonpressure R_T,np, pressure jerk J_z, B motion and ξ_sF. The lower endpoint is already closed by shifted nonnegative storage; no new endpoint assumption. Existing finite compact-prefix history/energy does not yet bound this actual signed net through arbitrary fixed-fluid regenerations. No claim that closing new covariance gate alone proves original alpha. No new J_E/A, ¾D3 or global regularity claim.
