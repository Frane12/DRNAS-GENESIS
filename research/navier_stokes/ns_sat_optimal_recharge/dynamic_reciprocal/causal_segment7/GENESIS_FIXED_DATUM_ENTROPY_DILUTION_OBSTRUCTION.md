# Fixed-datum entropy dilution obstruction from full NS material amplitude

**DOKAZANO, for ν>0 and any fixed nonzero admissible smooth H¹ initial datum on R³**, with no future high norm assumption. This genuinely excludes permanent negative entropy-rate residence as a route to finite maximal time; it does not exclude arbitrary repeated reactivations. Uses original energy to *bound a physical scalar*, not as a second debit; no J_E/A or ¾D3 is spent. Earlier negative-adverse sector archive 9dd6aff... left B_e→0 as a potential loophole; the present fixed-data bound rules it out when enstrophy is unbounded.

## 1. Kato amplitude along same fluid, no ω0 L¹ assumption needed

Use U=||u||²,Z=||ω||², original U′=−2νZ. With \(\mathscr L=\partial_t+u·∇−νΔ\), \(\mathscr L\omega=S\omega\), hence convex amplitude \(f=|\omega|\) is a distributional subsolution
\[
\mathscr L f\le |S\omega|,\quad
\int |S\omega|\le ||S||_2||\omega||_2=Z/\sqrt2 .
\]
The last equality uses solenoidal full R³ identity ||S||²_2=Z/2, by integration by parts. Proof without dividing by zeros: \(f_\delta=\sqrt{|\omega|²+\delta²}-\delta\), nonnegative convex, \(\mathscr L f_\delta\le |S\omega|\), \(0\le f_\delta\le \min(f,f²/(2\delta))\), then limit.

If ω0 L¹ (in particular CMI smooth rapid decay data), integrating the regularized amplitude by cutoff and divergence-free transport yields actual uniform
\[
||\omega(t)||_1\le M_1=||\omega_0||_1+U_0/(2\sqrt2\,\nu).
\]
No assumed future L¹. On compact smooth prefixes drift/heat boundary flux vanish by cutoff, regularized fδ integrable, then monotone convergence; total stretching source uses exactly original energy integral \(\int Z\le U_0/(2ν)\).

**General H¹ initial case.** Let f0=|ω0|≥0∈L², and choose any nonnegative \(a_0\le f_0\) with \(f_0-a_0∈L¹\). In particular a0=f0 is allowed. On the *same actual fluid* let a solve passive scalar \(\mathscr L a=0,\ a(0)=a_0\). On each smooth compact prefix, positivity and L² contraction give \(a\ge0,\ \|a(t)\|²_2\le Z_a:=\|a_0\|²_2\). For h=(f−a)_+, distributional Kato chain gives
\[
\mathscr L h\le |S\omega|,\qquad ||h(t)||_1\le M_h:=||f_0-a_0||_1+U_0/(2\sqrt2\nu),\qquad f\le a+h.
\]
Rigor at t-prefix: approximate passive a by aδ with initial \(a_{0,\delta}=\sqrt{a_0²+\delta²}-\delta\) so \(a_{0,\delta}\le f_{\delta}(0)\), and \(0\le f_\delta(0)-a_{0,\delta}\le f_0-a_0\) by Lipschitz monotone amplitude scalar map. hδ=(fδ−aδ)_+≤fδ∈L¹ on each prefix. Apply convex positive part inequality, integrate cutoffs tending ∞ (drift cutoff estimate \(\|u\|_\infty\|h_\delta\|_1/R\), diffusion O(R^-2); each finite prefix has finite Z sup and smooth norms, no uniform future H^s). Initial hδ L¹≤||f0−a0||1, source integrated via Z. Pass δ→0: fδ→f and aδ→a in L² at each time by dominated convergence and contraction; hδ→h in L², Fatou along a.e. subsequence yields asserted L¹ bound. This argument uses full transport exactly, not hypothetical independent particles. Time-dependent smooth u of the actual prefix gives usual scalar energy solution; persistence across all prefixes by uniqueness, no reset.

Define dimensionless normalized physical density \(\rho=f²/Z,\int\rho=1,\epsilon>0\) fixed density reference, \(b=\log(1+\rho/\epsilon),B=\int\rho b,C_0=\int[\rho-\epsilon b]\in[0,1],B_e=B-C_0=\int h_\epsilon(\rho)\), \(h_\epsilon(r)=(r+\epsilon)\log(1+r/\epsilon)-r\). Previous exact B/2≤B_e≤B. For the selected set H={f>2a} (actual pointwise decomposition, not an assumption of coherent parcels),
\[
q_H=\int_H\rho\ge m_Z:=1-4Z_a/Z,\qquad
\int_H\sqrt\rho=\frac1{\sqrt Z}\int_H f\le\frac{2M_h}{\sqrt Z}.
\]
Indeed complement f≤2a has normalized mass≤4Z_a/Z; on H, f≤a+h and a<f/2 implies f≤2h. These sets may move/migrate arbitrarily; the instantaneous bound holds for every time from the actual common history scalar a, no repeated initial data. In particular for any density threshold R>0,
\[
\int_{\rho\le R}\rho\le 4Z_a/Z+2M_h\sqrt{R/Z}.
\]
Thus unbounded enstrophy cannot dilute normalized density mass into low levels: for fixed R, this upper tends zero.

## 2. Sharp Jensen entropy lower bound and explicit continuation on permanent negative residence

For x>0 define
\[
g_\epsilon(x)=\frac{h_\epsilon(x^{-2})}{x^{-2}}
=(1+\epsilon x²)\log(1+1/(\epsilon x²))-1.
\]
Nonnegative, strictly decreasing and convex. Write t=εx²; derivative in t \(g_t=\log(1+1/t)-1/t<0\), \(g_{tt}=1/[t²(1+t)]\). Hence
\[
g_\epsilon''(x)=2\epsilon[\log(1+1/t)-1/t+2/(t(1+t))]>0,
\]
by \(\log(1+1/t)\ge1/(1+t)\) giving bracket≥1/[t(1+t)]. Similarly \(f_\epsilon(x)=\log(1+1/(\epsilon x²))\) is decreasing convex; derivative −2/[x(1+εx²)] and second derivative positive.

On probability measure ρ dx, \(\rho^{-1/2}\) evaluated only where ρ>0; zero-density set has probability zero. If ω0 L¹, conditional expectation finite as above; Jensen gives exact
\[
B\ge\log(1+Z/(\epsilon M_1²)),\qquad
B_e\ge(1+\epsilon M_1²/Z)\log(1+Z/(\epsilon M_1²))-1 .
\tag{E1}
\]
General H¹ case use conditional probability \(\rho 1_H dx/q_H\). For Z>4Z_a, q_H≥m_Z>0. The expected inverse sqrt density≤2M_h/(q_H√Z); Jensen and monotonicity of gε imply
\[
\begin{aligned}
B_e&\ge q_H\,g_\epsilon(2M_h/(q_H\sqrt Z))\\
&\ge m_Z\,g_\epsilon(2M_h/(m_Z\sqrt Z)).
\end{aligned}
\tag{E2}
\]
Last inequality since gε≥0 decreasing and argument decreases with q_H. Analogous for B using fε. Thus at large Z, \(B_e\ge(1-o(1))\log Z-O(1)\) with dimensionally consistent argument \(Z/(\epsilon M_h²)\). No positive lower U needed. For explicit simple bound when Z≥8Z_a, m_Z≥1/2 and
\[
B_e\ge\frac12[\log(1+Z/(16\epsilon M_h²))-1].
\tag{E3}
\]
Also uniform positive B_e floor on **any fixed Z≥Zmin>0**, even arbitrary initial H¹: choose initial tail \(a_0=f_0 1_{|x|>R_0}\) with \(4Z_a≤Z_{\min}/2\) by L² integrability, compact complement L¹ by Cauchy. Then \(B_e\ge\frac12g_\epsilon(4M_h/\sqrt{Z_{\min}})>0\) for all Z≥Zmin. Constants depend only fixed initial datum, ν, ε and threshold. This does not claim uniform positive floor if Z→0.

Original entropy clock s=log(U0/U), \(ds/dt=2νc,\ c=Z/U,\ Y=(K/B_e)/(\nu c),D_e=(D_b+I_F/2)/(cB_e)\ge0\), exact
\[
(\log B_e)_s=Y-2D_e .
\]
If **Y≤0 permanently on [t_a,T*)**, then Be nonincreasing on that whole actual future before T*. E3 now gives explicit uniform
\[
Z(t)\le\max\{8Z_a,\ 16\epsilon M_h²(\exp(2B_e(t_a)+1)-1)\}.
\]
Bounded Z and U imply uniform H¹ and standard local strong NS restart time dependent on that bound and ν; hence finite maximal time impossible in this branch. No eventual calming assumed; rather **if** one attempts a singular candidate remaining permanently negative, this branch is ruled out. E1 offers even sharper constants for L¹ vorticity. This is actual conditional continuation, not a proof trajectory ever enters this branch. More generally any interval of nonincreasing Be has the same bound in terms of actual entry Be. All repeated positive regrowth remains to be controlled; do not conclude finite total negative variance.

## 3. True growing records: two-sided log entropy and small λ mismatch

On actual growing enstrophy records Z=M=max Z, \(Z'=2(P-\nu A)>0\) a.e.; on actual growing product records M_B=max UZ, \( (UZ)'>0\) implies \(P-\nu A>\nu Z²/U\), hence Z'>0 as well. If actual true product record and prior Z-record not identical, the following bound uses only Z'>0, no M=Z assumption.
Sobolev gives \(P\le||S||_2||\omega||_4²\le C_P Z^{3/4} A^{3/4}\). Thus on either actual growing-record set \(A\le C_P^4\nu^{-4} Z³\). Also \(\int\rho²=||\omega||_4^4/Z²\le C_S(A/Z)^{3/2}\); Jensen for concave log on probability ρ gives
\[
B_e\le B\le\log(1+\epsilon^{-1}\int\rho²)
\le\log(1+\epsilon^{-1} C_S C_P^6\nu^{-6} Z³).
\tag{E4}
\]
At true growing records E2,E4 imply Be comparable to log Z at large Z, \(\log B_e=\log(\log Z)+O(1)\) (use fixed units by dimensionless positive argument). This yields an **actual signed all-history endpoint telescope** along any sequence of growing records Z→∞:
\[
\int_0^{s(t)}(Y-2D_e)ds=\log B_e(t)-\log B_e(0)=\log\log Z(t)+O(1).
\]
No statement of absolute variation or monotone entropy: positive/negative regrowth can cancel within these signed terms. For true product record log level \(L_B=\log(M_B/(UZ)_0)\), Z≥M_B/U0, so entropy lower grows at least linearly in L_B, without assuming positive U limit. Upper E4 in Z; if U→0, log Z may grow much faster than L_B, so do not equate the two logarithms. For fixed ε, actual entropy normalization \(\lambda=B/B_e=1+C_0/B_e\) now satisfies
\[
0\le\lambda-1\le1/B_e\lesssim1/\log Z
\]
on all sufficiently large-Z states, in particular ≤C/(1+L_B) at true large product records. This is a genuine small normalization mismatch factor for earlier f14483d... joint source \((\lambda-1)R_X\). It does not bound \((\lambda-1)R_X\) cumulatively without actual signed R_X control. Indeed substitute \(R_X=(Y_s-z+\hat p+a_eY)/\lambda\) to see factor \((\lambda-1)/\lambda=C_0/B\), and integrating derivative term gives actual weight derivative
\[
(C_0/B)_s=(C_0)_s/B-(C_0/B)(X+L_*).
\]
Thus even small bounded multiplier returns signed C0_s and entropy feedback; no free harmonic deficit. On off-record excursions no E4 based on maximum alone; E2 all-time lower remains. Exact full negative/positive entropy variation:
\[
\int(Y_-+2D_e)ds=\int Y_+ds+\log[B_e(0)/B_e(s)].
\]
Fixed-data lower prevents divergent negative-rate permanent branch at high Z, but \(\int Y_+\) and numerous regenerative episodes remain unknown.

## 4. Material redevelopment and genuinely finite low-density stretch

Actual normalized amplitude log equation where ω≠0, orientation n=ω/|ω|, directional stretching \(\ell=n·Sn\):
\[
D_t\log\rho=2(\ell-k)+\nu\Delta\log\rho+\tfrac{\nu}{2}|\nabla\log\rho|²-2\nu|\nabla n|².
\]
Derived from \(\mathscr L\rho=2g\) and \(|\nabla\omega|²/|\omega|²=|\nabla\log\rho|²/4+|\nabla n|²\). This formula is local only on nonzero ω; no global log at zeros. For two actual material labels, integrate difference of both identities through any intervals without zeros; common k cancels exactly, leaving signed directional stretching, diffusion redistribution, log-gradient and orientation response. Global convex entropy is better at zeros: signed transport vanishes by incompressibility and actual material volume; diffusion curvature gives \(-νI_F\), but selective dissipation normalization can produce entropy. Full entropy:
\[
B_e'=2C_p-2\nu C_d-\nu I_F,\quad C_p=\int\rho(b-B)\ell,\quad C_d=\int(b-B)d.
\]
For any actual mask B≤Bmax and low density ρ≤R, use \(h_\epsilon(\rho)=\int_0^\rho(\rho-v)/(\epsilon+v)dv\ge \rho²/[2(\epsilon+\rho)]\); thus
\[
\frac{|\int_{\rho\le R}\rho(b-B)\ell|}{\sqrt{B_e}}
\le\|S\|_2 \frac{\|\rho(b-B)1_{\rho\le R}\|_2}{\sqrt{B_e}}
\le\sqrt{Z(\epsilon+R)}[\log(1+R/\epsilon)+B_{\max}].
\]
This entire low-density stretching term in **actual** \((\sqrt{B_e})'=(C_p-\nu C_d-\nu I_F/2)/\sqrt{B_e}\) is uniformly L¹ over arbitrary such masks in finite physical T*, by \(\int_0^{T*}\sqrt Zdt\le\sqrt{T* U_0/(2ν)}\). No lower Be required in this estimate. It is not a bound for unweighted log rate or full I. Actual high-density weighted covariance and selective viscous return \(+\nu m B/\sqrt{B_e}\) still unbounded by this argument. Regenerating fixed amplitude sqrt-entropy infinitely often in bounded-B sector cannot be paid solely by this finite low-density stretch; it requires those other actual signed terms or previously carried entropy. We do not infer a new independent energy debit.

All identities and bounds are compatible with exact NS scaling u_\lambda=λu(λx,λ²t), ν fixed: normalized ρ_\lambda=λ³ρ, reference ε_\lambda=λ³ε for same dimensionless entropy, Z_\lambda=λ Z, M_h scales λ^-1 (L¹ vorticity), so Z/(ε M_h²) invariant. Passive scalar evolves under same transform and Z_a scales Z. For viscosity scaling with temporal/amplitude changes use physical dimensions likewise. Fixed ε is a chosen diagnostic of a fixed actual history.

**GLOBAL REGULARITY — OPEN**, but permanent negative-Y singular branch genuinely excluded for fixed admissible H¹ datum. Remaining actual temporal incompatibility is repeated entropy redevelopment (full signed high-density covariance, pressure and selective normalization) and adverse sectors not reducible to Y≤0; no future regularity hypothesis or extra reserve was used.
