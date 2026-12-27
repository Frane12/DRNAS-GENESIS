# Fixed-fluid lower-density covariance, pressure and geometric response gate

**DOKAZANO, ν>0, same fixed admissible H¹ datum, R³, all sufficiently high-enstrophy states including arbitrary off-record reactivation**. Uses entropy floor and C0 record/all-late laws 9692055..., fd92e71..., f6d99e6... . New common lower-density mask is \(\rho\le aZ\) (fixed dimensional a>0), not Fourier cutoff, not independent trajectories. No new J_E/A or ¾D3. Full high-density and viscous mixed sources remain open. No universal square dominance.

## 1. Actual pressure Hessian L¹ bound via compensated div-curl

For full solenoidal u, \(\mathsf A=\nabla u\), \(Z=\|\omega\|_2²=\|\nabla u\|_2²\) and \(\|S\|_2²=Z/2\). Pressure Poisson source
\[
Lp_{\rm phys}=\operatorname{tr}\mathsf A²=\sum_{j=1}^3 \nabla u_j\cdot\partial_j u,\qquad L=-\Delta.
\]
For each j, \(\nabla u_j\in L²\) curl-free, \(\partial_j u\in L²\) divergence-free (distributionally since div u=0). The standard compensated div-curl Hardy inequality gives \(\|\nabla u_j\cdot\partial_j u\|_{H^1_{\rm Hardy}}\le C\|\nabla u_j\|_2\|\partial_j u\|_2\). To make the endpoint mechanism explicit: let E be divergence-free L² and B=∇φ L². For compact smooth unit-scale test ψ with support in ball and uniform first derivatives, integrate \( (E·B)*\psi_t(x)\) by parts using div E=0 and subtract φ mean over B(x,t). Bound by
\[
Ct^{-4}\int_{B(x,t)}|E|\,|\phi-\phi_{B(x,t)}|
\le C\left(\fint_B|E|^{3/2}\right)^{2/3}
       \left(\fint_B|\nabla\phi|^{3/2}\right)^{2/3}
\]
by Hölder (3/2,3) and Sobolev–Poincaré \(W^{1,3/2}\to L^3\) on ball (factor t cancels). Supremum over normalized compact tests and scales, then L¹ by Cauchy and Hardy–Littlewood maximal strong L^{4/3}, yields Hardy grand-maximal norm ≤C||E||₂||B||₂. The classical real Hardy maximal/atomic characterization then gives the inequality. This is not a claim Calderón–Zygmund operator bounded on ordinary L¹. Precisely, on H¹ atoms (mean-zero, supported ball B, L∞≤1/|B|), double Riesz transform bounded L² gives bounded L¹ in doubled ball; outside, kernel derivative O(|x|^-4) and mean-zero cancellation bound tail by C r_B |x−center|^-4 whose integral finite. Atomic decomposition gives \(R_iR_j:H^1_{\rm Hardy}\to L¹\). These uses are standard foundational harmonic analysis, with all vector hypotheses checked. Thus
\[
\boxed{\|H_p\|_1\le C_H Z,\quad H_p=\nabla²p_{\rm phys}.}\tag{1}
\]
This is full-space pressure (pressure defined up to gauge constant with physical Hess L^-1 source), no Fourier gap or local pressure approximation. Frobenius norm bounded by sum of entry L¹; constants dimensional. Works at each actual smooth prefix with only enstrophy at that instant. No claim sign or pointwise pressure bound.

## 2. Same actual pointwise source ownership and fixed-data entropy

Definitions \(\rho=|\omega|²/Z,\int\rho=1,\epsilon>0,\ b=\log(1+\rho/\epsilon), B=\int\rho b,C_0=\int[\rho-\epsilon b]\in[0,1],B_e=B-C_0\). Prior fixed-data passive amplitude comparison gives for any Z≥Zmin>0 a positive floor Be depending only initial datum,ν,ε,Zmin. At large Z, Be≥c log(1+Z/Z_ref) (dimensionless Z_ref fixed from data). \(B/B_e\le2\). Also
\[
m_L=\int_{\rho\le a Z}\rho\le 4Z_a/Z+2M_h\sqrt a,
\]
where Za,Mh fixed datum constants from passive-scalar/Kato proof. This holds for every time, independently of event count or pressure/strain sign. At large Z and \(0<a\le a_0\) fixed, there is uniform C_* independent of smaller a such that on actual mask L={ρ≤aZ},
\[
(|b-B|+|b-C_0|+2)/B_e\le C_* .
\tag{2}
\]
Proof: use b≤log(1+a0 Z/ε), B/Be≤2, C0≤1, entropy floor/comparison. On compact bounded Z≥Zmin, same floor gives finite bound. Complement H={ρ>aZ}. Use these **only to partition actual sources**; no derivative of a spatial or moving mask needed because no masked storage is being differentiated. The sources sum exactly to their full signed values at every time. If later differentiating a masked stock, actual moving boundaries would return; not done in this proof.

## 3. Actual normalized stretching and pressure lower-density sources both uniformly L¹

Write \(P=\int\omega·S\omega,\ p=P/Z,\ q=S\omega,\ j=\omega·q/Z\), \(\ell=\omega·S\omega/|\omega|²\) on nonzero ω, set products with ρ zero elsewhere. Actual raw covariance \(C_p=\int(b-B)j\). On L,
\[
|C_{p,L}|/B_e\le C_*\|S\|_2\|\rho1_L\|_2
\le C_*\sqrt{a/2}\, Z,
\]
since \(\int_L\rho²\le aZ\int_L\rho\le aZ\). This estimate uses no future higher norm or sign. In original energy clock \(ds/dt=2\nu c,\ c=Z/U,\ U=\|u\|²\), \(U_s=-U\), hence
\[
\int_{\{Z\ge Zmin\}} |C_{p,L}|/(\nu c B_e)\,ds
\le C_*\sqrt{a/2}\,U_0/\nu .
\tag{3}
\]
Indeed \(\int U ds=U0-U\), finite even if U→0 and s→∞. This is exactly the normalized covariance component of \(Y-2D_e=C_p/(\nu c B_e)+\lambda K_c-D_e\), not a different unweighted entropy diagnostic.

Actual entropy matched pressure \(z_{\rm raw}=P_0+P_W/B_e\) with \(z_p=-\omega·H_p\omega/Z,\ P_0=\int z_p,\ P_W=\int(b-B)z_p\) can be written exactly
\[
z_{\rm raw}=\int(b-C_0)z_p/B_e .
\]
Thus on L, using compensated full pressure (1),
\[
|z_{{\rm raw},L}|\le C_* aZ\|H_p\|_1\le C_* C_H aZ².
\]
Dimensionless \(z=z_{\rm raw}/(2\nu²c²)\) as in original-I entropy ledger yields the actual full-history normalized bound
\[
\int_{\{Z\ge Zmin\}} |z_L|\,ds\le \frac{C_* C_H a}{2\nu²}\int_0^s U² ds
\le \frac{C_*C_H a U0²}{4\nu²}.
\tag{4}
\]
No need time integration of A, no record mask, no added dissipation. This holds across arbitrary repeated adverse residence and finite hypothetical T*, since actual high-Z covers all sufficiently late singular history. Do not separately claim the low parts of pressure mean P0 and centered P_W paid by the same coefficient; (4) uses their true combined b−C0 weight. Also when \(z=z_L+z_H\) signs differ, \((z)_+\ne(z_L)_++(z_H)_+\); full signed pressure before clipping must be retained. For plain raw geometric equation below this is direct linear ownership. In clipped augmented H laws, use actual z_+ and exact signed decomposition where linear, no independent pressure credit. Pressure jerk J_e is not controlled by (4).

## 4. Lower-density geometric variance: small exact response allocation

Raw common Euler–NS geometric law 0fd9865...,
\[
r' = z_{\rm raw}+G_g-D_g+V_\nu,\quad r=p+x,\ x=K/B_e,\quad D_g=(p+x)^2+x²\ge p²/2
\]
where \(V_\nu\) is the entire explicit signed viscosity/mixed remainder from that archive and
\[
G_g=\frac{Z^{-1}\int(b-C_0)|v_S|²+2\int d_j²/(\rho+\epsilon)}{B_e},
\quad v_S=q-p\omega,\ d_j=\omega·v_S/Z.
\]
Exact \(d_j²/(\rho+\epsilon)\le |v_S|²/Z\). By (2) and \(|v_S|²/Z\le2\rho|S|²+2p²\rho\),
\[
|G_{g,L}|
\le C_*\int_L |v_S|²/Z
\le C_* a Z²+2C_* p² m_L .
\]
For any fixed desired allocation 0<η<1, choose a≤a0 sufficiently small and Zmin sufficiently large (data only) so \(2C_* m_L\le\eta/2\); C_* from a0 bound and any prior fixed lower Z threshold is independent of those changes. Then
\[
|G_{g,L}|\le C_*a Z²+\eta D_g .
\]
This is a genuine partial extraction from raw shared geometric reaction with retained \((1-\eta)D_g\), NOT another spendable square to add to earlier full ledger. Keep every Vν signed, since these can still defeat net lower response. In dimensionless variables \(\pi=p/(\nu c),Y=x/(\nu c)\), \((\log c)_s=1+\chi\), combine (4):
\[
\begin{aligned}
(\pi+Y)_s+(1+\chi)(\pi+Y)
 +(1-\eta)[(\pi+Y)^2+Y²]/2
\le z_H+G_{g,H}/(2\nu²c²)+V_\nu/(2\nu²c²)
 +C(a)U²/\nu².
\end{aligned}
\tag{5}
\]
Last term actual L¹_s, all high-Z history. This does not claim uniform estimate for high-source or whole Vν, nor a new I proof. In earlier normalized full J ledger, any use of this partial allocation must recompute complete scalar P0+κP1 with remaining geometric square, not retain full previous coercivity as independent debit. In Euler ν=0 the raw law still exact but energy clock normalization not defined, and finite ∫Z from NS cannot be borrowed. Thus no viscosity-uniform cumulative claim.

## 5. Actual entropy redevelopment necessity

Exact entropy rate:
\[
\log B_e(s)-\log B_e(s_a)=
\int_{s_a}^s[C_{p,L}/(\nu cB_e)+C_{p,H}/(\nu cB_e)+\lambda K_c-D_e]ds.
\]
By (3), first term uniformly absolutely bounded on full actual high-Z history, regardless of masks/phase. Hypothetical finite T* implies Z→∞ and Be→∞; choose actual late high-Z tail. Hence the combined remaining true signed source
\[
\int_{s_a}^s[C_{p,H}/(\nu cB_e)+\lambda K_c-D_e]ds\to+\infty .
\tag{6}
\]
This is a new fixed-data necessary high-density replenishment or selective viscous normalization, not an assumed growth pattern. On entropy-rise set g_e=Y−2De>0 necessarily Y>2De≥0; if also De≥λ Kc then C_p positive and selective normalization cannot alone regenerate. If U*>0, s∞ finite, \(\int(g_e)_+ds\to\infty\) implies \(\int(g_e)_+²ds\to\infty\) and \(\int_{\{g_e>0\}}Y² ds\to\infty\) by Cauchy on finite clock. If U→0, clock infinite and this quadratic divergence need not follow from L¹ divergence; no assumption. Genuine high-density weighted covariance, high pressure/jerk and selective normalization may still sustain (6). Nothing here bounds them by known budgets, and full I remains open. This explicitly rules out low-density covariance as sole source of divergent entropy regeneration even on arbitrary late off-record excursions.

## 6. Actual C0 derivative return and fixed quadratic fraction only where retained

From f6d99e6..., normalized
\[
(C_0)_s=\chi D_0+E_{\rm st}+E_\nu,\quad
D_0=\epsilon\int\rho/(\rho+\epsilon)\lesssim Z^{-1/2},\quad
E_{\rm st}=-\epsilon\int j/r_\rho/(\nu c)
\]
where \(r_\rho=\rho+\epsilon\) (not rate r), \(E_\nu=V_C/(2\nu c)\). Exact full L²_s stretching:
\[
|E_{\rm st}|\le\sqrt{\epsilon/2}\,U/(\nu\sqrt Z),\qquad
\int |E_{\rm st}|² ds\le(\epsilon/\nu)\int Udt\le \epsilon U0T^*/\nu.
\]
Pointwise \(|E_\nu|\le K_c\) since \(|V_C|\le2\nu A/Z\), and previous proof gives its full L¹_s on actual high-Z masks. For actual return \( \xi Y(C_0)_s/B\), stretching piece can use any **existing and explicitly retained** quadratic fraction ηξ Y² and finite data term via Young (B positive uniform floor at high Z). No unconditional Y² debit claimed. On high-Z active χ>1, normalization and viscosity pieces satisfy
\[
|\xi Y\chi D_0/B|\le \frac{D_0}{2B}\xi(Y²+\chi²),\quad
|\xi YE_\nu/B|\le\frac1{2B}\xi(Y²+K_c²).
\]
These coefficients vanish as Z→∞. They can be paid by actual retained quadratic fractions only where full scalar P0+κP1 and complete pressure cross terms justify such fractions; adverse selector may fail (CORE). The cancellations must be performed on the same ledger; do not use original square twice or infer arbitrary weight control merely from L¹ variation. Whole unbounded Y/B return off favorable masks remains an exact signed term, not solved.

**GLOBAL REGULARITY — OPEN**, but actual common lower-density nonlinear covariance/pressure/geometry source has been rigorously removed from parts of the fixed-data cumulative obstruction. The genuine remaining mechanism is high-density temporal redevelopment and selective viscous/mixed/pressure-jerk source, not a local universal negative square.
