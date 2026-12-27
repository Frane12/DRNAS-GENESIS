# Intrinsic geometric weighted coercivity: exact minimum, physical weights, record ownership

Scope: smooth full NS (ν≥0) on compact prefixes, same fixed initial state. Uses raw common Euler–NS geometric law 0fd9865..., entropy-matched original alpha ledger f14483d..., no new physical dissipation. All alternative ledgers share the same terms—do not sum them as independently available budgets. Global regularity remains open.

## 1. Optimal joint signed quadratic, including degeneracies

For real A,B,p,x let
\[
Q=A(p+x)^2+Bx².
\]
If A+B>0, exact completion gives
\[
Q=(A+B)\left(x+\frac{A}{A+B}p\right)^2+\frac{AB}{A+B}p²,
\quad \inf_{x\in\mathbb R}Q=\frac{AB}{A+B}p² .
\]
This remains exact for signed A,B; if A+B>0 and AB<0 the coefficient is **negative**, not coercive. If A,B≥0 and at least one is zero, the optimal coefficient is zero. If both positive, AB/(A+B) lies between min(A,B)/2 and min(A,B); this follows by dividing by the larger. No conclusion that one weight decreasing forces the other increasing follows from the quadratic identity. To bound by a fixed positive multiple of p² via this identity requires a lower bound on both positive weights (or actual independent constraints on x). If A+B=0,
\(Q=A p²+2Ap x\) is affine and has no finite lower bound unless Ap=0, in which case Q=0. If A+B<0, concave Q is unbounded below in x even if p=0. All cases concern unrestricted x, not an actual trajectory constraint. For an added signed linear term C(p+x),
\[
A(p+x)^2+Bx²+C(p+x)
=(A+B)\left(x+\frac{Ap+C/2}{A+B}\right)^2+
\frac{AB}{A+B}p²+\frac{BC}{A+B}p-\frac{C²}{4(A+B)}
\]
when A+B>0. Degenerate A+B=0 now requires coefficient 2Ap+C=0 for finite constant lower; A+B<0 still unbounded. If a separate linear term D x is present replace Ap+C/2 by Ap+(C+D)/2 and retain actual constant C p+A p². No division at a vanishing denominator; keep original polynomial.

In raw physical units (0fd9865...), define x=K/B_e, p=P/Z, k=p−νm, d_e=ν(D_b+I_F/2)/B_e, z_e=P_0+P_W/B_e, \(r=p+x\). Exact
\[
r'=z_e+G_{\rm geom}+V_\nu-r²-x²,\quad
x'=z_e-P_0+R_K/B_e-2(k+x-2d_e)x .
\]
Here \(G_{\rm geom}=[Z^{-1}\int(b-C_0)|q-p\omega|²+2\int d_j²/(\rho+\epsilon)]/B_e\) and full Vν explicit in earlier archive. For actual AC weights w1,w2 on same history,
\[
\begin{aligned}
(w_1r+w_2x)'&+w_1 r²+(w_1+2w_2)x²\\
&=(w_1+w_2)z_e-w_2P_0+w_1(G_{\rm geom}+V_\nu)
+w_2R_K/B_e-2w_2(k-2d_e)x+w_1' r+w_2' x .
\end{aligned}
\]
Thus A=w1,B=w1+2w2 are actual coefficients in this choice. Their variation returns both weight derivatives, and w2 changes the signed pressure source including P0. If choose a weight only *pointwise* for estimating an existing polynomial there is no derivative, but modifying a stored quantity requires exact product derivatives. No independent positive dissipation may be inferred by changing weights. Euler ν=0 has exact unit raw geometric coefficients, Q=r²+x²≥p²/2. This is a true lower response, not a bound of actual right-hand geometry, which may exceed it.

## 2. Original I ledger with normalized mean stretching and true entropy feedback

For ν>0, raw U,Z,c=Z/U, clock ds/dt=2νc, χ=k/(νc), true \(K_c=m/c=UA/Z²\ge1\) (use K_c to avoid collision of raw covariance K), π=p/(νc)=χ+K_c. ξ=(χ−b_thr)_+/χ active χ>b_thr≥1, zero elsewhere. Use fixed ε>0, \(\rho=|\omega|²/Z,\ b=\log(1+\rho/\epsilon), B=\int\rho b,C_0=\int[\rho-\epsilon b]\in[0,1],B_e=B-C_0,\lambda=B/B_e\in[1,2]\). \(D_e=(D_b+I_F/2)/(cB_e)\), \(Y=x/(\nu c)\), \(h=j-k\rho\). Let \(z\) below denote dimensionless entropy-matched \(z_e^{raw}/(2ν²c²)\) (not original B-normalized pressure); \(\widehat p=P_0/(2ν²c²)\). \(a_e=1+\chi+Y-2D_e,\ b_z=2+3χ-2D_e,\ H=(z)_++Y²/2\).

Since \((\log c)_s=1+\chi\), raw r law divides exactly to
\[
(\pi+Y)_s+(1+\chi)(\pi+Y)+\tfrac12[(\pi+Y)^2+Y²]=z+\mathcal Q_{\rm phys}.
\]
Full physical normalization terms in \(\mathcal Q_{\rm phys}\) must not be estimated apart from the geometric square. Extract exact algebra
\[
\mathcal Q_{\rm phys}
=2 K_cY+(1-\lambda)\pi K_c+(2χ-\pi)D_e+2D_eY+\mathcal Q_{\rm sp}.
\]
This is derived from \(R_K=P_W\text{-free}\) earlier:
\(R_K/(2ν²c²B_e)=K_cY-\lambda\pi K_c+(2χ-\pi)D_e+\mathcal Q_{K,sp}\),
while normalized mean p remainder contributes \(\pi K_c\), and additional normalization of raw x cross contributes \((K_c+2D_e)Y\). The complete spatial term uses shared viscosity contractions *before* estimating:
\[
\begin{aligned}
2ν²c²B_e\,\mathcal Q_{\rm sp}={}&Z^{-1}\int(b-C_0)|q-p\omega|²
 +2\int h²/(\rho+\epsilon)
 -2ν/Z\int(b-C_0)\omega·\operatorname{div}F_J\\
&+2ν(B+C_0)/Z\int\nabla\omega:\nabla q
 -2ν/Z\int(b+B)\nabla\omega:(\nabla\omega\mathsf A)\\
&-\nu\int(\rho+\epsilon)\nabla\log(\rho+\epsilon)·S\nabla\log(\rho+\epsilon)
+\nu²\int\mathcal V_{b+B}.
\end{aligned}
\]
Here \(F_J=\sum_l\partial_lu\otimes\partial_l\omega\), \(\mathcal V_{b+B}\) is original full signed Fisher-Hessian term; not a new supply. The corresponding \(\mathcal Q_{K,sp}\) raw numerator is same except W=b−B in first and third terms, gradient mixed coefficient 4νB/Z instead of 2ν(B+C0)/Z; all other terms same. We retain h² unexpanded, so physical directional/viscous coupling is not split. Pressure mean cancellation has occurred exactly once.

Use prior entropy H law (f14483d):
\[
H_s+b_z z_++a_eY²=1_{z>0}J_e+Y(\lambda R_X-\widehat p)-Yz_-.
\]
Here original \(X=K/(\nu cB)\), R_X is normalized nonpressure raw K' source, and
\[
\lambda R_X=(K_c-\chi)Y-\lambda\pi K_c+(2χ-\pi)D_e+\mathcal Q_{K,sp}.
\]
The term −χY is normalized −2kK. The signed pressure jerk \(J_e=J_0+\lambda J_W-\lambda\widehat p I_F/(2cB)\) retains actual F1 return.

Original \(I_s=\xi(\chi_s+\chi)\), not a new functional target. For constant κ>0 define nonnegative endpoint
\[
S_{\rm joint}=\xi[K_c+Y+\kappa H+1/(2\kappa)]\ge0
\]
since K_c≥1 and \(Y+\kappa Y²/2+1/(2κ)=(\kappa/2)(Y+1/\kappa)^2\); ξ≥0. Adding \(I_s\) and activated derivative of \(Y+K_c\) gives \(\xi[(\pi+Y)_s+\chi]\). Combine full H law, move all indicated algebra BEFORE bounding. Then exact
\[
\begin{aligned}
(I+S_{\rm joint})_s
 &+\xi\Big[(\kappa b_z-1)z_++(1+\kappa Y)z_-+\mathcal P_0+\kappa\mathcal P_1\Big]\\
 &=\xi[\mathcal Q_{\rm sp}+\kappa1_{z>0}J_e
                  +\kappa Y(\mathcal Q_{K,sp}-\widehat p)]
    +\xi_s[K_c+Y+\kappa H+1/(2\kappa)],\tag{J}
\end{aligned}
\]
where the complete algebra polynomial is
\[
\begin{aligned}
\mathcal P_0={}&\tfrac12(\pi+Y)^2+\tfrac12Y²+(1+\chi)(\pi+Y)-\chi\\
&-2(K_c+D_e)Y+(\lambda-1)\pi K_c-(\chi-K_c)D_e,\\
\mathcal P_1={}&(a_e-K_c+\chi)Y²+
      [\lambda\pi K_c-(\chi-K_c)D_e]Y.
\end{aligned}
\]
No unmatched algebra has been concealed in a paid response. In particular \(\kappa \mathcal P_1\) may be negative; never assert old \(a_eY²\) survives after moving the known \((K_c-\chi)Y\) component of \(\lambda R_X\) unless this true coefficient is checked. F1, full pressure source and every mixed term stay. This is another **alternative** exact representation of I, not an extra debit to add to earlier I+S. For variable κ(s)>0, also add \(\xi\kappa_s(H-1/(2\kappa²))\) on right; endpoint ≥0 wherever κ>0, no derivative neglect. ξ_s includes actual threshold derivative; off activation ξ=0 almost everywhere with no physical reset.

## 3. Genuine conditional coercivity after all explicit algebra

The exact minimum of \(\mathcal P_0\) over unrestricted Y (χ,K_c,D_e,λ fixed) is
\[
\inf_Y\mathcal P_0=
\tfrac12χ²+3χK_c+\tfrac14K_c²+\tfrac32 K_c-\chi-\tfrac14
 +(1+\chi)D_e-D_e²+(\lambda-1)\pi K_c .
\]
Indeed coefficient of Y² is one, coefficient of Y is 1+2χ−K_c−2D_e, and subtract its square/4 from the constant. On χ>1,K_c≥1,λ≥1 and 0≤D_e≤1+χ, this is at least \(\tfrac12χ²+\tfrac14K_c²\), with additional positive cross terms. No sign of Y needed for this part. But \(\mathcal P_1\) remains signed. An explicit sufficient **combined** selector for κ=1/5 is
\[
\begin{gathered}
\chi>1,\quad 0\le D_e\le\min(1+\chi,\tfrac32(\chi-1)),\quad Y\ge0,\\
a_e\ge K_c-\chi,\qquad
\lambda\pi K_c\ge(\chi-K_c)D_e .
\end{gathered}
\]
Then \(\mathcal P_1\ge0\), both pressure coefficients nonnegative, and whole algebra reaction at least \(\tfrac12χ²+\tfrac14K_c²\). Last condition automatic if χ≤K_c. If activation decreases, actual ξ_s derivative term nonpositive by endpoint nonnegativity. On complement use full signed J without borrowing this selector. This is a genuine lower **reaction coefficient after all explicit scalar cancellations**, not an upper bound on the actual spatial source, whose sign and magnitude are still unknown. No assumption one weak coefficient forces activation of another; e.g., \(\mathcal P_1\) can be adverse if K_c large or D_e large, and neither pressure sign universally resolves that. CORE witnesses with negative pressure and growing normalized covariance remain compatible.

## 4. Actual record path, complete history and first open source

For fixed threshold b_thr=1, on true growing product records M_B=max UZ, \(L_B=\log(M_B/(UZ)_0)\) and \(dL_B=(χ-1)ds\) on record-growth set, zero off. On simultaneous favorable subset above,
\[
\xi(\mathcal P_0+\kappa\mathcal P_1)\,ds
\ge \tfrac12\xi χ²ds=\tfrac12χ\,dL_B\ge\tfrac12dL_B .
\]
This is a conditional actual positive lower record-scale response, not proof favorable subset carries divergent record measure. On off-record or adverse complement retain every signed term of J. If using AC record-dependent weight w(L_B) multiply the **whole** J including its endpoint; product returns \(w'(L_B)L_{B,s}(I+S_{\rm joint})\), no free bound. Indicator of record-growth set need not AC; selecting only record contributions is legitimate after full history integration of J but cannot telescope its derivative through omitted gaps. Countably many contiguous regular intervals have additive endpoints; disjoint episodes need own initial/final values; last incomplete kept. No reset or assumed eventual calming time.

Original exact \(I\ge L_B-G_1(\chi(0))\) from positive product variation identity and nonnegative G_1; S_joint≥0. If (hypothetically) true favorable selector covers all growing product records and the full signed right of J minus nonselected signed reactions admits \(C+(3/2-\delta)L_B\), δ>0, then integrating J would imply bounded L_B. Without all-record coverage, replace 1/2 L_B by the actual favorable integral \( \frac12\int_{\rm rec\cap fav}\chi\,dL_B\); any proven strict divergent deficit relative to this full ledger suffices. These are conditional statements, not claimed estimates. The actual unbounded spatial mixed source \(\mathcal Q_{\rm sp}+\kappa Y(\mathcal Q_{K,sp}-\widehat p)\), pressure jerk, F1 and activation have not been jointly upper-bounded uniformly to T*. Finite s if U*>0 or s→∞ if U→0 does not establish such an estimate. No new higher norm assumption, no post-T* evolution. Bounded L_B would imply bounded UZ and the standard NS L∞_t L³_x continuation criterion; no such bound proved here.

**GLOBAL REGULARITY — OPEN.** Exact shared geometric coercivity and actual signed selectors; full source comparison remains the problem.
