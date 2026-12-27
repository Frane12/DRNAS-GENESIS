# Signed temporal pressure compensation: remove full jerk, keep actual centered source, high pressure stress bridge

**DOKAZANO exact identities and restricted paid pieces, ν>0 smooth full R³ same-history prefixes.** Companion to original-I weighted geometric J ledger b1432cfc..., adaptive κ audit 9dd6aff..., actual pressure jerk 9e675a67..., root Reynolds pressure E_j law 038774a... / independent cd441da..., CORE actual fresh high pressure/jerk 7d1896a... . No global claim, no J_E/A,¾D3 reallocation. We first sum every actual pressure component and perform exact signed temporal cancellation with its own endpoint, then analyze remaining linear/centered pressure and true pressure-stress storage. Do not retain earlier positive pressure damping after eliminating jerk: that would double count.

## 1. Exact full pressure jerk integration, including harmonic/activation/adaptive derivatives

Use original clock ds/dt=2νc,c=Z/U,χ=k/(νc), true \(K_c=A U/Z²\ge1,\pi=\chi+K_c,\xi=(χ-1)_+/χ\) (moving b_thr≥1 also allowed for identities, criterion threshold1), entropy Y=x/(νc), D_e,λ, a_e=1+χ+Y−2D_e, b_z=2+3χ−2D_e, true full dimensionless entropy pressure z=\(\hat p+y_e\) with \(\hat p=P_0/(2ν²c²)\), \(y_e=P_W/(2ν²c²B_e)\), \(P_0=-\int ωH_pω/Z,\ P_W=-\int(b-B)ωH_pω/Z\). Full true material jerk \(z_s=J_e-(b_z+Y)z\) from full pressure Hessian and density, no decomposition of pressure sign before sum. Actual z is AC on compact smooth prefix. Let κ(s)>0 locally AC, H=z_++Y²/2, \(F_\kappa=K_c+Y+\kappa H+1/(2\kappa), S_\kappa=\xi F_\kappa\ge0\). Original signed J:
\[
\begin{aligned}
(I+S_\kappa)_s
+\xi[(\kappa b_z-1)z_++(1+\kappa Y)z_-+\mathcal P_0+\kappa\mathcal P_1]
={}&\xi[\mathcal Q_{\rm sp}+\kappa1_{z>0}J_e+\kappa Y(\mathcal Q_{K,sp}-\hat p)]\\
&+\xi_sF_\kappa+\xi\kappa_s(H-1/(2\kappa²)).
\end{aligned}
\]
All \(\mathcal P,\mathcal Q\) physical signs exactly as b1432cfc... . Scalar \(\mathcal P_0\) not pressure mean P0. Fix actual harmonic record weight \(w=1/(1+L_B)\) or any positive nonincreasing AC w(L_B). For full actual pressure,
\[
\begin{aligned}
\int_{s_a}^{s_b} w\kappa\xi 1_{z>0}J_e\,ds
={}&[w\kappa\xi z_+]_{s_a}^{s_b}
-\int_{s_a}^{s_b}(w\kappa\xi)_s z_+ ds
+\int_{s_a}^{s_b} w\kappa\xi(b_z+Y)z_+ds .
\end{aligned}
\tag{IBP}
\]
This follows from actual z_s law and AC positive-part chain (derivative 0 a.e. on z=0), with all incomplete/accumulating sign cycles included. No division at z=0. The coefficient derivative has **all** w_s κ ξ + w κ_s ξ + w κ ξ_s. Sum full J before using it: endpoint wκξ z_+ exactly cancels pressure part of Fκ; ξ_s and κ_s pressure returns cancel same coefficients, and w_s term cancels corresponding pressure storage when integrating full weighted derivative. Pressure damping \((κ b_z-1)z_+\) becomes −(1+κY)z_+ and with z_- gives signed −(1+κY)z. Finally **combine mean −κY\hat p already on RHS with (1+κY)z before bounding**:
\[
(1+\kappa Y)z-\kappa Y\hat p=\hat p+(1+\kappa Y)y_e .
\]
Thus exact jerk-free **same original I** with nonnegative pressure-free endpoint
\[
F_0=K_c+Y+\kappa Y²/2+1/(2\kappa)=K_c+\frac\kappa2(Y+1/\kappa)^2,\quad S_0=\xi F_0:
\]
\[
\boxed{
(I+S_0)_s+\xi(\mathcal P_0+\kappa\mathcal P_1)
=\xi[\mathcal Q_{\rm sp}+\kappa Y\mathcal Q_{K,sp}+\hat p+(1+\kappa Y)y_e]
+\xi_s F_0+\xi\kappa_s(Y²/2-1/(2\kappa²)).
}
\tag{NF}
\]
This is full pressure temporal compensation, but by itself **equivalent** to original augmented law. It removes jerk only at cost of its actual endpoint and damping, retaining unbounded **centered** pressure coefficient. No universal disappearance of generated pressure. CORE 7d1896a... witness with positive fresh high regenerated jerk but negative full z is handled correctly: clipped true J may not charge that individual piece; NF retains true signed sum, no separate positive claims about components. Off-record and activation gaps retained. If pressure decomposed low/high, motion terms from actual J derivatives sum exactly before IBP; applying IBP to full z avoids treating moving cutoffs as new pressure.

## 2. Actual pressure energy transfer for high output, not unowned repeated low gates

Use \(\mathsf A=\nabla u,\Omega=(\mathsf A-\mathsf A^T)/2,\ R=u⊗u,\ H_p=\nabla²p_{\rm phys}\).
Exact algebra \(4\Omega\Omega^T=|ω|² I-ω⊗ω=\mathsf A\mathsf A^T+\mathsf A^T\mathsf A-\mathsf A²-(\mathsf A^T)²\). Hence
\[
-ω⊗ω=\mathsf A\mathsf A^T+\mathcal G,\quad
\mathcal G=\mathsf A^T\mathsf A-\mathsf A²-(\mathsf A^T)²-|ω|² I.
\tag{G}
\]
This is exact real tensor, no strain/rotation sign assumed. Let actual smooth low output P_l=χ_0(k/K), high P_h=1−P_l, \(H_j=P_jH_p,\ p_j=P_jp\). Use one common cutoff \(K^5=C_K Z²/M,\ M=\max Z\) from paid jerk proof; may shrink off records, full movement. Pressure stress operator \(\mathfrak M=\partial_a\partial_b L^{-1}\partial_i\partial_j\) on R, symbol \(k_a k_b k_i k_j/|k|²\), \(\mathfrak M_h=P_h\mathfrak M\), actual \(T=u·∇\). Root exact high pressure-gradient storage:
\[
E_h=\tfrac12\langle R,\mathfrak M_h R\rangle
=\tfrac12\int \chi_h |k|²|\hat p|²\ge0,\quad
D_h=\int\chi_h |k|⁴|\hat p|²,\quad \chi_h=1-\chi_0.
\]
Use **one weight** χ_h, not squared projection. Full signed derivative from root:
\[
E_h'=C_h-\nu D_h-2\nu J_{AA,h}+P_h^{ex}+M_h^{mov},
\]
\[
C_h=\tfrac12\langle R,[T,\mathfrak M_h]R\rangle,\quad
J_{AA,h}=\int H_h:\mathsf A\mathsf A^T,\quad
P_h^{ex}=-2\int (u·∇)\nabla p_h·\nabla p_l,\quad
M_h^{mov}=\tfrac12\langle R,\dot{\mathfrak M}_hR\rangle .
\]
The low counterpart exchange opposite, motion opposite; no assumption either high term zero. \(D_h\ge\|H_h\|₂²\), exact nonnegative edge \(D_h-\|H_h\|₂²=\int\chi_h(1-\chi_h)|k|⁴|\hat p|²\). Do not use D_h and norm² as separate independent diss credits.

Split NF full pressure linearly into \(\hat p_l+(1+\kappa Y)y_{e,l}\) and same high. Here \(\theta=(b-B)/B_e\), exact high contraction
\[
\hat p_h+(1+\kappa Y)y_{e,h}
=\frac{\langle H_h,\mathsf A\mathsf A^T+\mathcal G_{\rm eff}\rangle}{2ν² c² Z},
\quad
\mathcal G_{\rm eff}=\mathcal G-(1+\kappa Y)\theta\,ω⊗ω .
\]
This collects actual mean and centered pressure **before** any absolute bound. From E_h′ solve exact J_AA,h and convert physical derivative \(E_h'=2νc(E_h)_s\). Define nonnegative \(e_h=E_h/(2ν² c Z)=U E_h/(2ν² Z²)\). Since \((\log c Z)_s=1+2χ\),
\[
-\frac{\xi E_h'}{4ν³ c² Z}=-(\xi e_h)_s+e_h[\xi_s-\xi(1+2χ)] .
\]
This stock coefficient is **ξ**, not \(\xi(1+\kappa Y)\) (that would ignore exact mean pressure cancellation in NF). On active χ>1, physical normalization term ξ(1+2χ)e_h nonnegative on left, actual activation ξ_s e_h retained.

Let Q_Hess denote orthogonal Fourier rank-one tensor projection \(\widehat{QF}(k)=(k⊗k/|k|²)[(k⊗k/|k|²):\hat F(k)]\) off k=0. Actual H_h in its range, so complete **one** jointly weighted pressure square:
\[
-\tfrac12D_h+\langle H_h,\mathcal G_{\rm eff}\rangle
=-\tfrac12\|H_h-Q_{\rm Hess}\mathcal G_{\rm eff}\|₂²
+\tfrac12\|Q_{\rm Hess}\mathcal G_{\rm eff}\|₂²
-\tfrac12(D_h-\|H_h\|₂²).
\]
No asserting \(\mathcal G_{\rm eff}\) small; it contains actual unbounded Y. This uses exact physical E_h viscosity from same identity, **not** an independent extra dissipation to add to earlier pressure or F1 reserves.

The new exact same original I law with nonnegative endpoint \(S_p=S_0+\xi e_h\):
\[
\begin{aligned}
(I+S_p)_s
&+\xi(\mathcal P_0+\kappa\mathcal P_1)
+\xi(1+2χ)e_h\\
&+\frac{\xi}{4ν²c² Z}
[\|H_h-Q_{\rm Hess}\mathcal G_{\rm eff}\|₂²+D_h-\|H_h\|₂²]\\
={}&\xi[\mathcal Q_{\rm sp}+\kappa Y\mathcal Q_{K,sp}
+\hat p_l+(1+\kappa Y)y_{e,l}]\\
&+\frac{\xi}{4ν³c² Z}(C_h+P_h^{ex}+M_h^{mov})
+\frac{\xi}{4ν²c² Z}\|Q_{\rm Hess}\mathcal G_{\rm eff}\|₂²\\
&+\xi_s(F_0+e_h)+\xi\kappa_s(Y²/2-1/(2\kappa²)).
\end{aligned}
\tag{PS}
\]
All terms from prior J geometric scalar remain, no arbitrarily assumed nonnegative reaction. This integrates full true temporal jerk without requiring separate high J_e upper, but leaves actual pressure geometric quartic \(\|Q\mathcal G_{\rm eff}\|²\) and commutator C_h. It is not a bound of them.

## 3. Genuine paid high pressure exchange and moving output, no future A

Original actual clocks \(\int Zdt<∞,\ \int A/Z²dt<∞,\ \int |Z'|/Z²dt<∞\) on hypothetical finite T* history (small-product exclusion gives fixed data Z floor), earlier proofs. Use \(\|\nabla p_h\|₂≤\|\nabla p\|₂≤C\|u\|_6\|\nabla u\|_3≤C Z^{3/4}A^{1/4}\). Pressure exchange integrate skew transport:
\[
|P_h^{ex}|\le2\sqrt U\|H_l\|_\infty\|\nabla p_h\|₂
\le C \sqrt U(K^5 U)Z^{3/4}A^{1/4}
\le C U^{3/2} Z^{7/4}A^{1/4}
\]
since K^5≤C Z. Normalize actual coefficient in PS by ds=2νc dt: absolute \(\int |P_h^{ex}|/(4ν³c² Z)\,ds=\int U|P_h^{ex}|/(2ν² Z²)dt\). Upper \(C U^{5/2}(A/Z²)^{1/4} Z^{1/4}\), integrable by two original clocks and finite T*. No need \(\int E_h\) separately. Same exchange low would be opposite but not paid again.

For motion actual \(\dot\chi_h= (K'/K)(k/K·∇χ_0)\), bounded by constant times |log K|' on supported shell. Physical \(|\hat p|\le C U\) from full Reynolds stress, hence \(|M_h^{mov}|\le C|(\log K)'|K^5 U²\). Normalize by U/Z² physical dt gives \(C U³/M |(\log K)'|\), paid exact \((\log K)'=(2/5)Z'/Z-(1/5)M'/M\), previous jerk cutoff motion proof. Thus **actual high E_h exchange and movement terms finite**, leaving genuine nonlinear commutator and pressure-effective geometry. These bounds hold with w≤1, ξ≤1 and bounded κ where relevant. No assumption sign of C_h. Full pressure exchange cancellation already used in root full E_p; here only high transfer with actual exchange bounded, not simultaneously adding full E_p derivative.

## 4. Actual low pressure and inherited L² sectors for centered multiplier

Low output |p̂_l|+|y_{e,l}|≤C H_l∞/(ν² c²)≤C U³/M (use \(\int\rho|b-B|/B_e≤2B/B_e≤4\), same actual cutoff). Thus both L¹_s and L²_s uniformly finite via U_s=−U, M≥Z0. In NF/PS, the bounded linear low terms paid, and actual \(\kappa Y y_{e,l}\) can use any **actually retained positive quadratic fraction** ηξY² in full \(\mathcal P_0+\kappa\mathcal P_1\) if selector justifies it:
\[
\int w\xi|\kappa Y y_{e,l}|
\le\eta\int w\xi Y²+C_\eta\int w\xi\kappa² |y_{e,l}|² .
\]
For bounded κ latter finite. On adverse complement without such available square retain signed term; no universal D_g credit. Spatial low-density center also ≤C U² via full Hardy pressure L¹, L²_s finite, if chosen as separate linear ownership rather than included in full high pressure square PS. Likewise inherited self L²_s: if ω0∈L⁸, H_oo L⁴ uniform; actual density \(\rho(b-B)/Be\) L^{4/3} ≤C(1+m^θ) with θ≤1/2 (choose fixed log power δ≤1/24, exponent 3/8+(3/2)δ≤7/16). Thus dimensionless inherited center ≤C U²/Z²(1+m^θ), square ds≤C U³ Z^-3(1+m^{2θ})dt, integrable by A clock and floor since 2θ≤1. This covers actual multiplier Y only with retained square, not free complete pressure absorption.

Choose one disjoint source accounting. PS completes **all** high-output centered pressure into QG_eff, so do not simultaneously use spatial/inherited high-center linear bounds as extra payments. Alternative: remove an actual centered subset linearly (low spatial density or known pressure component), then recompute effective tensor and exact remainder before square; if subtracting inherited pieces from full H_h, their opposite compensation returns and must be retained. No double-counting within high pressure. Existing low-output material jerk paid alternatively in original J, not added after full jerk IBP NF (which already canceled its pressure endpoint). 

## 5. Adaptive κ with harmonic weight and actual remaining coefficient

A useful allowed weight choice \(\kappa=\kappa_0(1+L_B)^{-1/2}\) (κ0>0 fixed) has κ_s≤0; in NF/PS derivative return \(\xi\kappa_s Y²/2\le0\), shift \(-\xi\kappa_s/(2κ²)\) weighted by w=(1+L_B)^-1 integrable:
\[
\int w|\kappa_s|/(2κ²)ds\le (4\kappa_0)^{-1}\int (1+L_B)^{-3/2}dL_B<∞.
\]
This is exact endpoint accounting, not choosing κ to hide adverse P1; those scalar terms remain and may fail (CORE).

Inherited cross centered pressure bound of 1ff9f51..., f66db..., 5caf34d... holds same for \((b-B)/Be\): q²/Be coefficient. On actual bounded r=A/(r_ref Z³) sector q²/Be≤C L_Z, \(|y_{e,or}|²ds≤C U³ L_Z² (A/Z²)^{3/2}Z^{-1/2}dt+\text{lower}\le C U³L_Z²(A/Z²)dt+\text{lower}\). Weight wκ²=κ0²/(1+L_B)² and actual \(L_Z≤C+L_B+s,\ U=U0 e^{-s}\) give bounded \(U³L_Z²/(1+L_B)²\), so weighted square finite on this sector without U floor. Thus Y multiplier can pay inherited cross there via actual retained η ξY², if using separate linear accounting. For unbounded r, higher power \((A/Z²)^{3/2}Z^{-1/2}\) remains; no universal L² inferred from linear weighted cross. This is a true additional conditional sector, not proof full high-pressure weighted source finite. No claim κ adaptive guarantees favorable scalar reaction, as previous CORE countertests warn.

## 6. Actual signed weighted verdict remains open

For threshold1 original \(I\ge L_B-C\), S_p≥0, so full weighted derivative \(\int w(I+S_p)_s\ge\log(1+L_B)-C'\) using w_s≤0, all endpoints/off-record gaps. PS now pays explicit high pressure exchange/movement, some low source and actual activation-decreasing sectors; remaining exact joint source involves nonlinear high commutator C_h, true projected \(\mathcal G_{\rm eff}\) quartic (including unbounded high-density normalized Y² coefficient), \(\mathcal Q_{\rm sp},Y\mathcal Q_{K,sp}\), activation e_h and F0, scalar adverse \(\mathcal P_0+\kappa\mathcal P_1\). Pressure square does not itself control positive \(\|Q\mathcal G_{\rm eff}\|²\). For U→0 no future U floor; weighted pressure exchange/movement proofs still hold. No assumed universal sign of regenerated self or jerk; actual CORE four-mode stress prevents component domination, but full signed cancellation remains possible. **GLOBAL REGULARITY — OPEN**, exact temporal compensation and genuine additional paid terms, no replacement of unclosed source by assumed equivalent lemma.
