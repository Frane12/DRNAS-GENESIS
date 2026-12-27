# Common Euler / Navier–Stokes signed geometric recoil without viscosity normalization

Exact smooth-prefix identities, valid for ν≥0 including Euler ν=0, in physical time; no division by ν, no assumption of inviscid-limit convergence at hypothetical singularity. All pressure/deformation and viscosity terms are actual signed full-field contractions. No new J_E/A or ¾D3 ownership. This is a geometric feedback law, not proof it controls cumulative regeneration.

## 1. Shared material dynamics

Notation: U=||u||²,Z=||ω||²,A=||∇ω||²,m=A/Z,c=Z/U, q=Sω, P=∫ω·q, p=P/Z (mean stretching; denote fluid pressure by p_phys), k=p−νm. Incompressible gradient tensor \(\mathsf A=\nabla u,\ S=(\mathsf A+\mathsf A^T)/2,\ Ω=(\mathsf A-\mathsf A^T)/2,\ H_p=\nabla²p_{\rm phys}\). Let \(\mathscr L=\partial_t+u·∇−νΔ\), \(\rho=|\omega|²/Z,\ r=\rho+\epsilon,\ b=\log(1+\rho/\epsilon), B=\int\rho b,\ W=b-B,\ v=\log r,\ d=|\nabla\omega|²/Z,\ j=\omega·q/Z\). Then
\[
\mathscr L\omega=q,\quad \mathscr LS=-S²-Ω²-H_p,\quad
\mathscr L q=-H_p\omega-2ν\sum_l(\partial_l S)\partial_l\omega=-\operatorname{div}F,
\quad F=F_p+2νF_J.
\]
Use the exact original q equation as in prior archives: Ωω=0, S²ω cancels S q; derivatives and Ω contraction in the equivalent divergence form are included, \(F_{ij}=(\partial_i p_{\rm phys})\omega_j+2ν\sum_l(\partial_l u_i)(\partial_l\omega_j)\). In particular \((\partial_t+u·∇)q=-H_p\omega\) exactly for Euler, not viscosity-generated. The deformation nonlinear term cancels, pressure still nonlocal. The original signed density source is \(\mathscr L\rho=2g,\ h=j-k\rho,\ g=h-\nu d\). Define \(d_j=j-p\rho,\ v_S=q-p\omega,\ V_S=\|v_S\|²,\ D_b=\int b d,\ I_F=\int|\nabla\rho|²/r,\ D=D_b+I_F/2,\ C_p=\int b d_j\).

As previously derived, \(K=C_p+\nu(mB+D)\). This is same actual K as Fisher–covariance joint archive, not a new independent stock. At Euler it equals C_p. Set \(C_0=\int[\rho-\epsilon b]\in[0,1]\), \(B_e=B-C_0=\int[(\rho+\epsilon)b-\rho]\), exact \(B/2\le B_e\le B\) on R³ as earlier, no uniform positive lower assumed. Then
\[
(B_e)'=2K-4\nu D,\qquad
Z'=2kZ.
\]

## 2. Full K′ split and common geometric regeneration

Recall exact earlier K′, where \(\mathcal V_{b+B}\) is the already-audited Fisher-Hessian joint contraction (do not duplicate or reassign):
\[
\begin{aligned}
K'={}&Z^{-1}\int W(|q|²-\omega·\operatorname{div}F)
 +4νB/Z\int\nabla\omega:\nabla q
 -2ν/Z\int(b+B)\nabla\omega:(\nabla\omega\mathsf A)\\
 &-4k\int b h-\nu\int r\nabla v·S\nabla v
 +2\int h²/r+\nu²\int\mathcal V_{b+B}.
\end{aligned}
\]
Write \(z_p=-\omega·H_p\omega/Z,\ P_0=\int z_p,\ P_W=\int W z_p\). Exact \(\int W|q|²/Z=2p C_p+\int W|v_S|²/Z\), \(\int b h=K-\nu D\), \(h=d_j+\nu m\rho\). Hence
\[
K'=P_W-2kK+R_K,\qquad R_K=R_g+\nu R_1+\nu²R_2,
\]
with explicit common nonlinear geometry
\[
R_g=Z^{-1}\int W|v_S|²+2\int d_j²/r
\]
and full viscosity-dependent remainder
\[
\begin{aligned}
R_1={}&2m K-2p mB+(4k-2p)D+4m\int \rho d_j/r\\
 &-2/Z\int W\omega·\operatorname{div}F_J
 +4B/Z\int\nabla\omega:\nabla q
 -2/Z\int(b+B)\nabla\omega:(\nabla\omega\mathsf A)
 -\int r\nabla v·S\nabla v,\\
R_2={}&2m²\int\rho²/r+\int\mathcal V_{b+B}.
\end{aligned}
\]
The ν dependence of k,K inside these coefficients is actual, explicit, smooth at ν=0 for fixed field; no inference about a common global solution for different ν. At ν=0, \(K=C_p, k=p\), equation reduces exactly to \(C_p'=P_W-2pC_p+R_g\). The signed weight W may be negative; the positive directional variance term \(2\int d_j²/r\) is neither assumed controlled nor counted twice.

## 3. Shared physical-time pressure oscillator

Use raw rates (no viscosity or c normalization):
\[
x=K/B_e,\quad d_e=\nu D/B_e,\quad e_e=\nu(2D_b+I_F/2)/B_e,\quad
z_e=P_0+P_W/B_e,\quad a=2k+2x-4d_e.
\]
Then \((\log B_e)'=2x-4d_e\), and \(a=(\log(ZB_e))'\). Full earlier pressure identities in physical time are
\[
P_0'=J_0-2kP_0,\quad
P_W'=J_W-2kP_W-2P_0 C,
\quad C=K-\nu(2D_b+I_F/2),
\]
where \(J_0=\int\mathcal P\) and
\[
J_W=\int W\mathcal P+2\int g\,d_p/r+\nu\int d_p|\nabla v|²-2\nu\int\nabla v·\nabla d_p,\qquad d_p=z_p-P_0\rho.
\]
\(\mathcal P\) is the actual material pressure Hessian source (dd3b442...). In explicit original field variables with \(L=-Δ\),
\[
\begin{aligned}
L\mathscr Lp_{\rm phys}&=-2\operatorname{tr}\mathsf A³-2\operatorname{tr}(\mathsf A H_p)
-2\operatorname{div}(S\nabla p_{\rm phys})-2\nu\sum_l\operatorname{tr}((\partial_l\mathsf A)^2),\\
\mathcal P&=-\omega·\nabla²\mathscr Lp_{\rm phys}\,\omega/Z
+\sum_l(\partial_l p_{\rm phys})\omega·\nabla²u_l\,\omega/Z\\
&\quad+2\nu/Z\sum_l\partial_l\omega·H_p\partial_l\omega
+4\nu/Z\sum_l\partial_l\omega·(\partial_lH_p)\omega .
\end{aligned}
\]
At Euler ν=0 only actual pressure/material terms survive; same exact cancellation of deformation-driven orientation terms in \(\mathcal P\). In solving pressure via inverse L, use sufficient smooth admissible field and pressure gradient gauge, no low-frequency gap assumed on R³.

Divide full K' by B_e with its actual derivative, then combine P_0 and P_W/B_e before estimates:
\[
\begin{aligned}
x'&=z_e-P_0+R_K/B_e-a x,\\
z_e'&=J_e-a z_e,\qquad
J_e=J_0+J_W/B_e+2P_0(e_e-2d_e)
=J_0+J_W/B_e-\nu P_0 I_F/B_e .
\end{aligned} \tag{1}
\]
Thus the common \(-2x²\) in x' and \(-2xz_e\) in z_e' are present already at ν=0. They arise from coupled evolution of actual normalized density covariance, not viscous production. These signed response terms are not physical energy dissipation. The actual pressure driving source has not vanished.

The shared actual history integrating factor is \(M_g=ZB_e>0\), since a=log M_g derivative:
\[
(ZK)'= Z(P_W+R_K),\qquad (ZB_e z_e)'=ZB_e J_e .
\]
These are full signed telescopes across all history with initial and final terms. They do not imply bounded integrating factors or cumulative source.

Nonnegative geometric endpoint \(H_g=(z_e)_++x²\) satisfies, by AC chain rule:
\[
H_g'+(2k-4d_e)(z_e)_+ +2(2k+2x-4d_e)x²
=1_{z_e>0}J_e+2x(R_K/B_e-P_0)-2x(z_e)_- . \tag{2}
\]
The common \(-2x(z_e)_+\) from pressure cancels \(+2xz_e\) from quadratic rate. At Euler growing Z (p≥0) and x≥0 this gives sign-favorable left responses \(2p z_{e,+}+(4p+4x)x²\), negative pressure term on right nonpositive. At ν>0 same conditional sector k≥2d_e,x≥0 preserves these signs. No guaranteed membership for arbitrary pressure/covariance. For other signs retain full terms; in particular x<0 can enhance positive quadratic growth via pressure.

## 4. Mean stretching plus covariance: second exact geometric recoil

Direct original P' follows from \(\mathscr L\omega=q,\ \mathscr Lq=-\operatorname{div}F\):
\[
p'=P_0+V_S/Z-p²+V_{p,\nu},\quad
V_{p,\nu}=2\nu m p-2\nu/Z\int\omega·\operatorname{div}F_J-2\nu/Z\int\nabla\omega:\nabla q.
\]
Add to (1): the common pressure mean \(P_0\) cancels exactly, before absolute estimates:
\[
\begin{aligned}
(p+x)'={}&z_e+ \frac{Z^{-1}\int(b-C_0)|v_S|²+2\int d_j²/r}{B_e}
 -(p+x)^2-x²\\
&+(R_K-R_g)/B_e+V_{p,\nu}+(2\nu m+4d_e)x .
\end{aligned} \tag{3}
\]
The weighted variance combination follows from \(B_e+W=b-C_0\). At ν=0 all last-line viscous terms vanish and \(p+x=\tfrac12(\log(ZB_e))'\). Thus (3) is a true inviscid nonlinear signed curvature law of concentration rate including common negative squares; it does not prescribe universal self-braking. The coefficient \(b-C_0\) can be negative at low density; the other directional variance contribution is nonnegative, \(d_j²/r\le |v_S|²/Z\). The actual \(z_e\) and jerk \(J_e\) have no universal sign. The geometric squares in (2),(3) are alternative exact combinations of existing equations, not independently spendable positive budgets.

## 5. Necessary same-history recurrence price, not a sufficient bound

On any actual interval [a,b] with \(x>0,\ z_e\le0\), integrating (1) gives exactly
\[
\int_a^b(R_K/B_e-P_0)dt
=x(b)-x(a)+\int_a^b[(z_e)_-+2(k-2d_e)x+2x²]dt . \tag{4}
\]
At Euler k=p≥0 on growing enstrophy, or ν>0 and actual k≥2d_e, all integral terms on right nonnegative. Any actual positive regeneration x(b)>x(a) thus requires renewed signed net covariance/mean-pressure input **at least** positive rate increase plus the actual geometric \(2\int x²\) response and negative pressure term. This is a consequence of full same-history physical dynamics, independent of assumed mandatory reversal. Countably many disjoint actual rising intervals have additive (4), with incomplete final interval retained. At overlapping intervals use disjoint ownership; omitted gaps are not telescoped. If p or k−2d_e negative, keep its actual signed contribution. No universal finite cumulative bound inferred: Euler energy alone gives no \(\int Z\) bound, NS energy gives finite \(\int Z\) but not uniform weighted \(R_K/B_e-P_0\), \(J_e\), nor unweighted variance/pressure terms of (3). All preceding known counterexamples to a universal sign or reversal remain compatible.

For every admissible compact smooth prefix all expressions are well-defined and AC; \(\epsilon>0\), \(\int\rho=1\), \(B_e>0\) pointwise time, no positive uniform B_e or U lower needed. This is a proper physical-time ν=0 and ν>0 comparison at same instantaneous field; it does not conflate distinct trajectories as ν varies. At possible finite T* no future time is used; when any source diverges the identities alone do not rule this out. For NS the original I retains its ν-dependent activation/normalization and the entropy-normalized ledger f14483d... gives exact bridge on ν>0; Euler equation (3) is not itself that criterion and cannot be inserted as a second debit.

**GLOBAL REGULARITY — OPEN.** Exact shared geometric response identified; the uniform signed net source of repeated regeneration over a single arbitrary history remains unproved.
