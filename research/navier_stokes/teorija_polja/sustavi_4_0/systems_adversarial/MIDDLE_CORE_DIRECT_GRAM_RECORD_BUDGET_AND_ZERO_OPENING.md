# CORE: trenutni Gram — jača nužna stopa, rekordni signed budžet i stvarni početni obrati

31.12.2026. Nastavak [U1–U3 trenutnog Gram kriterija](MIDDLE_CORE_TERMINAL_UNIFORMITY_PDF_AND_DIRECT_GRAM_RATE.md), [materijalnog framea](MIDDLE_CORE_MATERIAL_GRAM_FRAME_PRESSURE_HESSIAN.md). Puni neforsirani 3DNS, ν>0. ¾D₃ netaknuto. GLOBAL REGULARITY općenito OPEN. Nema pretpostavke stalnog predznaka.

## 1. Jača nužnost iz iste obične energije

\(X=\|\nabla u\|_2^2,\ Y=\|\Delta u\|_2^2,\ c_0=1519ν²/150,\ D=Q(|u|²u),\ G_d=(c_0 X/\nu)\|D\|_2²,\ L_d(T)=\sup_{t≤T}G_d(t)\).
\(J_4=-\langle b,D\rangle,\ b=\nabla p=-Q c(u)\), \(L_4=\|u\|_4^4/4\). Viscous moment \(D_4=\int |u|²|\nabla u|²+2\sum_i(u·∂_iu)^2\); \(L_4'+\nu D_4=J_4\). D4 not protected D3. 
For any smooth prefix with finite candidate T0, ordinary energy ∫X finite, enstrophy \(X'+νY≤C_\nu X^3\). Put \(z=1/(1+X)\). Then
\[
-z'+νY/(1+X)^2≤C_\nu X,\quad
(z')_-≤C_\nu X,\quad
\int_a^bνY/(1+X)^2≤ C_\nu\int_a^b X+z(b)-z(a).
\tag{G1}
\]
As z bounded, both positive and negative variation finite to T0. In particular \(\int(z')_+≤1+C_\nu\int X\). This is a true finite budget of reciprocal-enstrophy boundary movements, includes all nonmonotone returns; no new dissipation.
Agmon/Hölder (R³, on T³ subtract constant mean) for any [a,b]:
\[
\int_a^b\|u\|_\infty\le C_\nu[(b-a)+m_{ab}]^{3/4}
[m_{ab}+(z(b)-z(a))_+]^{1/4}+(b-a)|\bar u|,
\quad m_{ab}=\int_a^b X.
\tag{G2}
\]
Thus ordinary energy + reciprocal boundary variation pays the sum over disjoint intervals (weighted arithmetic-geometric mean). If T*=finite singular, H1 continuation implies X→∞ (else finite subsequence bounded yields extension), so z(T*)=0. On terminal tail [a,T*), \(\int(z')_+≤C_\nu\int X\) and \(\nu\int Y/(1+X)^2≤C_\nu\int X\). Enstrophy blowup minimum \(X(t)\ge c_\nu(T^*-t)^{-1/2}\) from X'≤CX³ or local continuation, so remaining duration ≤Cν m_{a,*} near end. Hence:
\[
H_a=\int_a^{T^*}\|u\|_\infty\,dt \le C_\nu\int_a^{T^*}X\to0 .
\tag{G3}
\]
This is L¹_t L∞, not Serrin; necessary, not singularity exclusion.

Now exact terminal-free J4 bound from U1:
\[
|J_4|\le\sqrt{\nu/c_0}\|u\|_\infty\sqrt{G_d}.
\]
For every fixed a<T*, \(L_4(T)\le L_4(a)+\sqrt{\nu/c_0}H_a\sqrt{\sup_{a≤t≤T}G_d(t)}\).
Finite singular T* entails L4(T)≥cν(T*−T)^−1/2 (previous U2 mild local doubling estimate). For each a take T→T*: 
\[
\liminf_{T\uparrow T^*}(T^*-T)\sup_{a≤t≤T}G_d(t)\ge c_{\nu,u_0}/H_a^2.
\]
Let a↑T*, H_a→0, L_d≥ each local sup:
\[
\boxed{(T^*-T)L_d(T)\longrightarrow+\infty .}
\tag{G4}
\]
**Stronger than U2** and does not use a future terminal Gram. Thus for candidate finite T0, already liminf \((T_0-T)L_d(T)<∞\) (not only zero) supplies continuation. This is a sufficient conditional test, not yet universal. We have not proved the needed actual upper cap.

## 2. Egzaktni record budget s fizičkim signed tilt

Define actual \(\beta(t)=-\langle b,D\rangle/(\|u\|_\infty\sqrt X\,\|D\|_2)\in[-1,1]\), zero if denominator 0. No independent pressure/phase model. Then 
\(J_4=\sqrt{\nu/c_0}\beta \|u\|_\infty\sqrt{G_d}\) exactly. Hypothetical infinite L4 doubling records \(R_j=2^j R_0\) (R0 positive, here **L4** records, NOT previous Z records), first hitting times t_j, \(I_j=[t_j,t_{j+1}], G_j=\sup_{I_j}G_d\). All internal falls preserved:
\[
R_j+\nu\int_{I_j}D_4
=\sqrt{\nu/c_0}\int_{I_j}\beta\|u\|_\infty\sqrt{G_d}
\quad\Rightarrow\quad
\boxed{\sum_j\frac{R_j+\nu\int_{I_j}D_4}{\sqrt{G_j}}\le
\sqrt{\,\nu/c_0\,}\int_{t_0}^{T^*}\beta_+\|u\|_\infty<∞ .}
\tag{G5}
\]
G_j>0 on each completed positive record. The right side bounded by G2/G3, not new independent budget (same physical terminal path). **Consequences:** \(\sqrt{G_j}/R_j\to∞\), \(\sum_j (G_j/R_j²)^{-1/2}<∞\) (even with viscous price). If \(G_j\le C R_j² (1+j)^2\) on any index subset with \(\sum 1/(1+j)=∞\), impossible singular. This includes returns and all signed β; does not exclude exceptionally large peaks or rare special spectra by itself. Need show actual source/geometry forbids such normalized peak growth, not just posit small θ.

## 3. Puni izvod trenutnog D i rada; poništenje raw pressure-square

\(q=|u|²u,\ H_4=Dq=|u|² I+2u⊗u,\ \mathscr L=\partial_t+u·∇−νΔ,\ f=\Pi c(u)\). Exact
\[
\mathscr LD=[u·∇,Q]q-QH_4(u)b-\nu Q D²q(u)[\nabla u,\nabla u].
\tag{G6}
\]
\(D²q[\nabla u,\nabla u]=\sum_i(2|\partial_i u|²u+4(u·\partial_i u)\partial_i u)\). Thus \(\frac12(\|D\|²)'+ν\|\nabla D\|²=\langle D,\mathscr L D\rangle\); \(G_d'=(c_0/\nu)(X'\|D\|²+2X\langle D,D_t^{\rm Euler}\rangle)\). Do not omit commutator. 

For signed work derivative use ordinary material derivative \(D_t\), pressure gradient derivative \(D_t b=\nabla(D_t p)-(\nabla u)^T b\), \(\nabla u\) matrix ∂_j u_i. Because \(\div u=0\) and full NS \(D_tu=νΔu-b\):
\[
\begin{aligned}
J_4'&=\langle b,H_4 b\rangle-\nu\langle H_4 b,\Delta u\rangle
-\langle q,\nabla D_t p\rangle+\langle q,(\nabla u)^Tb\rangle\\
&=\boxed{2\|u·b\|_2²+\langle |u|² b, f\rangle
-\langle D,\nabla D_t p\rangle-\nu\langle H_4 b,\Delta u\rangle}.
\end{aligned}
\tag{G7}
\]
In second step \(q·(\nabla u)^Tb=|u|² b·c(u)\), \(c=f-b\). Cancels full \(\int |u|²|b|²\) from positive Hessian; only true longitudinal pressure square remains, together with projected nonlinear cross, material pressure regeneration and viscosity. This avoids counting pressure twice. \(\nabla D_t p=\mathscr Lb+\nu\Delta b+(\nabla u)^Tb\) keeps material velocity jerk and diffusion exact; p canonical Poisson from u, not extra free force. G7 **does not have one sign**. Direct/relative p4 pressure Hessian cannot be assigned a universal positive sign (prior R³ countertest).

## 4. Egzaktni positive opening after zero current Gram (periodic, full 3DNS)

T³, mean normalized, \(u_0=A(\sin y,\sin x,\tfrac1{\sqrt2}(\cos x+\cos y))\); h=A(sy,sx), θ=A β(cx+cy), β=1/√2. Divergence free. This is true 2D3C globally smooth; horizontal h(t)=e^-νt h0, vertical θ solves actual advection-diffusion, b(0)=−A²(sx cy,sy cx,0). c_h gradient, f vertical \(g=-2A²β sx sy\). All t0 modes same k²=1. Direct q divergence:
\[
\div q=\div[(|h|²+\theta²)h]=2 A³sx sy(1-2β²)(cx+cy)=0 .
\]
Thus D(0)=0, G_d(0)=0,J4(0)=0, though b≠0 and f≠0. At t0 \(\nuΔu=-\nu u\) contributes zero to J' because D0=0 and H_4 u=3q. \(J_4'=\langle b,H_4 f\rangle=2\int(h·b)\theta g\), direct trigonometric calculation:
\[
\boxed{J_4'(0)=A^6/4>0 .}
\tag{G8}
\]
Uses \(\langle s_x²s_y²(c_x+c_y)²\rangle=1/8\). For all t sufficiently small J4>0, D reopening, G_d=O(t²) and nonzero with positive leading order, but total L4 may fall due viscosity. This falsifies inference from instantaneous zero Gram to permanent zero pressure action, even in regular full periodic flow. No R³ singular claim. It is the relevant warning for jojo: one zero is not basin.

## 5. Egzaktni **opposite sign** from legal R³ pure swirl class

For any fixed nonzero Schwartz smooth horizontal axisymmetric azimuthal \(U_h(y)=f_0(r)e_\theta\), r=|y|, f0 smooth radial swirl behavior O(r) near 0. Let \(u_0^\varepsilon(y,x_3)=\gamma(s)(U_h(y),0),s=ε x_3\) with γ smooth compact, nonzero. Full 3D finite energy and divergence-free for every ε; falls in prior global slow class when ε small. Define \(w_0(r)=f_0²(r),\ a(s)=\gamma²(s),\ q_0(r)=\int_r^\infty w_0(\rho)/\rho\,d\rho,\ q_b=a(s)q_0(r)\). Horizontal convective \(c=(a∇_h q_0,0)=\nabla_\varepsilon q_b-\epsilon e_3\partial_s q_b\), exact. Pressure radial+vertical by rotational symmetry; Δu purely azimuthal, u·b=0. Since |u|² axisymmetric, div q=0; D(0)=0,G_d(0)=0,J4(0)=0 exact, no scalar approximation. G7 or direct q derivative gives
\[
J_4'(0)=\langle |u|² b,\Pi c\rangle,\quad
\Pi_\varepsilon c=-\epsilon e_3 q_{b,s}+\epsilon Q_\varepsilon(e_3 q_{b,s}),
\quad b=-\nabla_\varepsilon q_b+\epsilon Q_\varepsilon(e_3 q_{b,s}).
\]

True slow projection limit: \(T_h=\nabla_hΔ_h^{-1}\), \(H=(T_h q_{b,ss},0)\in L³(dy\,ds)\) (near/far kernel split as R2). div_ε(ε H)=div_ε(e3 q_{b,s}), so \(Q_\varepsilon(e3 q_{b,s})/\epsilon=Q_\varepsilon H\). Strong L³ convergence \(Q_\varepsilon\to \operatorname{diag}(Q_h,0)\) by L² dominated Fourier + interpolation with uniform higher Lp norm on Schwartz dense subset, then uniform L³ extension; since H horizontal gradient, limit H. Thus \(b_h\to-\nabla_h q_b,\ (\Pi c)_h/\epsilon²\to H,\ b_z/\epsilon,(\Pi c)_z/\epsilon\to-q_{b,s}\) in L³ scaled (for b_h leading all smooth). Products with |u|² in L³ give strong L¹. Physical Jacobian ε^-1, therefore
\[
\lim_{\epsilon\downarrow0}\frac{J_4'(0)}{\epsilon}
=\int a(a')² ds\ I_y,\qquad
I_y=\int_{\mathbb R²}w_0(q_0²+2\nabla_h q_0·T_h q_0)\,dy .
\tag{G9}
\]
Second term uses −∫a²a''=2∫a(a')². No assumed sign of pressure cross.

**Hardy sign proof.** Write q=q0 radial nonnegative, w0=−r q′, \(M(r)=\int_0^r s q(s)ds\), \(T_h q=e_r M/r\). Define \(B_0=\int_0^\infty r q³ dr,\ A_0=\int_0^\infty r M q'^2 dr,\ C_0=\int_0^\infty M q²/r dr\). Integration by parts:
\[
I_y/(2π)=2B_0/3-2A_0,\quad 
\int r M(q'+2q/(3r))²=A_0-2B_0/3+4C_0/9 .
\]
Hardy average \(\bar q=2M/r²\) has L³(rdr) norm ≤(3/2)∥q∥3 (change variable t=r²/2, Hardy inequality; integrate by parts and apply Holder). Thus \(C_0=\frac12\int r\bar q q²≤3 B_0/4\). It follows
\(A_0\ge B_0/3+\int r M(q'+2q/(3r))²\).
Square positive for nonzero smooth swirl (near r=0 q(0)>0 and q′=O(r), cannot be r^-2/3). Hence **I_y<0**. ∫a(a')²>0 for nonzero compact γ, so:
\[
\boxed{J_4'(0)<0\quad\text{za svako dovoljno malo }\epsilon>0.}
\tag{G10}
\]
This is a rigorously asymptotic onset sign for actual full R³ swirl solution from admissible initial data (also already regular class), not pointwise for all ε, all t or all arbitrary configurations. No independent artificial counterfield. Unlike G8, same D=0 but true braking starts.

For Gaussian U_h=(-y2,y1)e^-r², \(q_0=e^{-2r²}/4,\ w_0=r² e^{-2r²},\ T_hq_0=(1-e^{-2r²})e_r/(16r)\). Direct exact \(I_y=-π/384\). For γ=A e^-s² (noncompact Schwartz still valid initial projection proof), \(\int a(a')²=8 A^6\sqrtπ/6^{3/2}\), leading coefficient −π^{3/2}A⁶/(48·6^{3/2}). No simulated data in these identities.

## 6. Status and remaining target

**DOKAZANO:** G1–G5 stronger terminal-free rate and actual p4 record cost; G6–G7 direct physics with pressure-square cancellation; G8 exact positive opening from zero D in true periodic solution; G9–G10 opposite negative opening for full R³ slow pure swirl. Jojo is not determined by one Gram value; relative orientation, coupled pressure and genuine response dictate opening. 
**OPEN:** prove universal \(L_d(T)=O((T^*-T)^{-1})\) or another control of G5 from full 3DNS, i.e. rule out normalized direct work peaks sufficiently large to defeat the finite energy/reciprocal-boundary budget. Pointwise sign assignment and instantaneous zero-D invariance refuted. Do not equate p4 records with prior Z records; connect on same time path if comparing. ¾D₃ netaknuto.
