# DRNAS — A genuine geometric cost of renewal at every doubling

31 Dec 2026. **DOKAZANO conditional on bounded record clock A. B OPEN. GLOBAL REGULARITY — OPEN; ¾D₃ untouched.** This is the unavoidable gap relative to an optimally aligned, magnitude-only budget, not yet a signed deficit of the actual high-frequency production. No new numerical experiment claimed.

Bases: [MID-PRESSURE-TRIAD, (20)–(39)](https://github.com/Frane12/DRNAS-GENESIS/commit/43b0a7f5a40c24a45f4e53d3a964b78ed7c45b7d); [common annular energy exchange and Poisson renewal audit](https://github.com/Frane12/DRNAS-GENESIS/commit/a6f607c6ed5f4f65a418038db34dc2996cb35d1c). Keep the same full unforced R³ evolution, ν>0, all returns, and the original high cut \(K_j=K_0 2^{2j/5}\) frozen each record.

## 1. Exact local orientation law and signed balance, without double accounting

For ω=curl u, \(r=|\omega|\), \(\xi=\omega/r\) where r>0, \(\alpha=\xi^TS\xi\), \(S=(\nabla u+\nabla u^T)/2\), the actual full vorticity equation is
\[
(D_t-\nu\Delta)\omega=S\omega .
\]
The antisymmetric velocity gradient annihilates its axial vector ω. Away from the zeros, the exact magnitude and direction equations are
\[
(D_t-\nu\Delta)r=(\alpha-\nu|\nabla\xi|^2)r,
\]
\[
(D_t-\nu\Delta)\xi=(I-\xi\otimes\xi)S\xi
 +2\nu\nabla\log r\cdot\nabla\xi+\nu|\nabla\xi|^2\xi.
\]
No derivative of r/ξ is used at the zeros. Define the nonnegative defect a.e.,
\[
D_{\rm dir}(\omega)=|\nabla\omega|^2-|\nabla|\omega||^2
=\sum_i\frac{|\omega\times\partial_i\omega|^2}{|\omega|^2}\quad(r>0).
\]
At r=0 the a.e. Sobolev derivative identities give zero on the zero set; the first difference defines the integrand globally. In particular \(\sum_i|\omega\times\partial_i\omega|^2\le\|\omega\|_\infty^2D_{\rm dir}\) a.e.

For any smooth divergence-free field v with suitable integrability, write ω_v, ξ_v, α_v, S_v in the same manner and define
\[
Q(v)=\int\omega_v\cdot S_v\omega_v-\nu\|\Delta v\|_2^2,\qquad
\mathcal B(v)=\int\lambda_{\max}(S_v)|\omega_v|^2-\nu\|\nabla|\omega_v|\|_2^2.
\]
Parseval gives \(\|\Delta v\|_2^2=\|\nabla\omega_v\|_2^2\); hence **exactly**
\[
\boxed{\mathcal B(v)-Q(v)=
 \int[\lambda_{\max}(S_v)-\alpha_v]|\omega_v|^2
 +\nu\int D_{\rm dir}(\omega_v).}\tag{G1}
\]
The first term is a strain-eigenvalue alignment loss, the second is genuine viscosity on directional variation. Their sum is nonnegative. For v=u, Q(u)=Z'; for v=P_{>K_j}u this is the algebraic self-production Q(v), **not the derivative of its high storage**. This does not create a new dissipative budget; the direction term is already inside the viscosity subtracted in Q(v).

## 2. At every complete fast record the actual fluid has a common active cylinder

Normalize ν=1 first. In A, \(X_j=R_jm_j\le M\) with \(m_j=\int_{I_j}Z\), and first hits R_{j+1}=2R_j. From the already checked clock proof,
\[
c_MR_j\le Z(t)\le 2R_j,\quad c_M/R_j^2\le |I_j|\le C_M/R_j^2 .
\]
Set \(U_j(y,\tau)=u(x_j+y/R_j,t_j+\tau/R_j^2)/R_j\), with x_j selected below. The entire interval has length in [c_M,C_M] in τ. Use the actual preceding record time, not future data, for the uniform spatial and temporal smoothing bounds already used in the terminal-Hessian proof. Then \(\|\nabla U_j\|_2^2\le4\), \(\|U_j\|_6+\|U_j\|_\infty\le C\) and fixed-order derivatives are uniformly bounded on the normalized interval, with a preceding normalized margin; constants may depend on M and the fixed initial data. Let \(\Omega_j=\operatorname{curl}U_j\) and \(p_j=\Omega_j^TS(U_j)\Omega_j\) (here p_j denotes stretching density, NOT pressure).

The complete original enstrophy identity, including negative parts, gives
\[
\int_{\widehat I_j}\!\int p_j\,dy\,d\tau=
1+\int_{\widehat I_j}\|\nabla\Omega_j\|_2^2d\tau\ge1 .
\]
Each time \(\int|p_j|\le C\) by the uniform strain and enstrophy bounds. Trim both ends of \(\widehat I_j\) by a sufficiently small fixed margin, losing at most 1/4 of the signed work. In the remaining part, the absolute contribution with \(|\Omega_j|<b\) is ≤ \(b\|S(U_j)\|_2\|\Omega_j\|_2\) per unit time. The positive contribution with \(\alpha_j<b\) is ≤ \(b\|\Omega_j\|_2^2\). Choose b>0 small enough using the bounded normalized duration. There must be a point with \(|\Omega_j|\ge b,\alpha_j\ge b\). Take that point as x_j, time as τ_j. Uniform derivative bounds and nonzero ω allow shrinking to a fixed radius q>0 and fixed half-duration q'>0, entirely within this same record, with
\[
|\Omega_j|\ge b/2,\qquad \alpha_j\ge b/2\quad\text{on }\mathcal C_j=B_q(0)\times(\tau_j-q',\tau_j+q').
\tag{G2}
\]
Thus every sufficiently late A doubling contains a true positive-stretch cylinder, without an assumed monotone trajectory. No independent selection of a favorable artificially prescribed field.

## 3. Exact obstruction to collapse of all vortex directions on the same cylinder

**Lemma.** On the actual cylinders (G2),
\[
\boxed{\int_{\mathcal C_j}D_{\rm dir}(\Omega_j)\,dy\,d\tau\ge\delta_M>0}
\tag{G3}
\]
for every sufficiently late j. The constant may be small and is not computed.

Proof by contradiction: choose a sequence with the integral tending to zero. Translate time by τ_j; the uniform normalized bounds on a neighborhood of the cylinder give local smooth convergence on all spatial compacts to a canonical bounded mild NS field U on an open time window. The limit has \(\Omega=\operatorname{curl}U\in L^2(\mathbb R^3)\) on every interior slice by Fatou, and global U∈L⁶. Passage to the projected Duhamel equation, or the canonical pressure via the uniform Sobolev far-tail bound, ensures this is full NS rather than arbitrary convergent test fields. The interior spatial analyticity of bounded mild solutions is the usual smoothing result (see [Grujić–Kukavica, JFA 152 (1998), 447–466](https://www.sciencedirect.com/science/article/pii/S0022123697931670)). Positive prior margin ensures analyticity at the chosen slice.

By (G1)'s pointwise directional identity and local convergence, \(\Omega\times\partial_i\Omega=0\) for all i on the cylinder, and \(|\Omega|\ge b/2\) there. Hence the unit direction is one fixed spatial vector e on the connected ball at any one interior time: \(\partial_i(\Omega/|\Omega|)=0\). At that time the analytic vector \(\Omega\times e\) vanishes on an open ball, so vanishes throughout the connected whole space. Consequently \(\Omega=f e\) globally, and \(\operatorname{div}\Omega=0\) gives \(\partial_e f=0\). A nonzero function constant along complete straight lines in R³ is not in L². Thus Ω=0, contradiction. ∎

This argument also gives a uniform nonzero non-collinearity integral over pairs of points in the same cylinder, by contradiction with \(\iint_{B_q\times B_q}|\Omega(x)\times\Omega(y)|^2=0\) and the same analytic extension. It does NOT force the axis to turn along an individual particle path, nor an instantaneous misalignment with the maximal eigenvalue.

The whole-space finite-gradient hypothesis is essential. On a torus, a unidirectional nonzero vorticity can be globally parallel to a fixed axis without violating L²; the analytic argument alone would not exclude it.

## 4. Transfer to the exact high-frequency self-production S_j, NOT a new reserve

In physical units take \(\ell_j=\nu^2/R_j\), time unit \(\nu^3/R_j^2\), velocity \(U_j=\nu u/R_j\). Hence
\[
\frac{\nu}{R_j}\int_{\text{physical }\mathcal C_j}D_{\rm dir}(\omega)\,dx\,dt
=\int_{\mathcal C_j}D_{\rm dir}(\Omega_j)\,dy\,d\tau\ge\delta_M .
\]
Now \(v_j=P_{>K_j}u\), \(K_j=K_0 2^{2j/5}\). In these rescaled units the deleted low cutoff is \(k_j=K_j\nu^2/R_j\to0\). With ∥∇U_j∥₂ bounded, Fourier Cauchy (3D radial integral) gives
\[
\|\nabla^aP_{\le k_j}U_j\|_\infty\le C_a k_j^{a+1/2}\|\nabla U_j\|_2
\quad(a=0,1,2,\ldots).
\]
This holds for the sharp orthogonal cut without an L∞-multiplier claim. Thus on the **same cylinder** the high field has the same local smooth limit, and its vorticity stays away from zero. By the same compactness contradiction or smooth convergence of D_dir where ω≠0, (G3) holds with δ_M/2 for the actual filtered v_j. It is not evolved as another fluid.

Define the user's original \(S_j=R_j^{-1}\int_{I_j}Q(v_j)\,dt\), and
\[
B_j^{\rm ideal}=\frac1{R_j}\int_{I_j}\mathcal B(v_j)\,dt .
\]
The exact signed budget (G1) now implies on every sufficiently late complete A record
\[
\boxed{B_j^{\rm ideal}-S_j\ge\delta_M/2,\qquad
 \sum_j(B_j^{\rm ideal}-S_j)=+\infty .}\tag{G4}
\]
Since the existing same-history theorem gives \(\sum|S_j-1|<\infty\) on a hypothetical singular path, this requires \(B_j^{\rm ideal}\ge1+\delta_M/4\) eventually. Even perfect instantaneous strain-eigenline alignment cannot evade the nonzero directional-gradient viscosity. All negative time excursions and viscosity already present in S_j remain. The term in (G4) is a divergence of a precise *ideal-versus-real* defect, **not** the deficit \(1-S_j\) sought in the global proof.

## 5. On the actually selected pressure-active cylinder as well

The same argument is not limited to selecting a new stretching maximum. On each positive q S_m cylinder of the terminal-Hessian/Poisson proof use the original pressure-selected center and subsequence. There the actual scaled q is bounded away from zero. If directional dissipation on this cylinder tended to zero, local convergence would give \(\Omega\times\partial_i\Omega=0\) on that cylinder. On any interior slice q≠0 excludes an identically zero Ω throughout the ball: analyticity would otherwise force Ω≡0 on R³, and the solenoidal L⁶ velocity would be zero. Hence Ω has a nonzero open patch; proceed as §3. Therefore the same fixed positive pressure-response cylinders require nonvanishing directional viscosity in their original normalization. This retains the simultaneous signed Poisson renewal variation (13), without asserting one pressure term has a definite negative sign.

## 6. Exact adversarial check: line alignment can persist while directional viscosity remains

Take an axisymmetric smooth Schwartz velocity on R³, writing \(r_{\perp}=\sqrt{x_1^2+x_2^2}\), \(z=x_3\) and \(g=e^{-(r_\perp^2+z^2)}\):
\[
 u_r=2r_\perp z g,\qquad u_\theta=0,\qquad u_z=2(1-r_\perp^2)g .
\]
The Cartesian velocity is smooth at the axis and div-free by direct differentiation. Vorticity is entirely azimuthal,
\[
 \omega_\theta=r_\perp(10-4r_\perp^2-4z^2)g.
\]
The strain maps e_θ to \((u_r/r_\perp)e_\theta\); hence \(\omega\times S\omega=0\) everywhere. At \(r_\perp=z=1/2\), ω≠0 and \(\alpha=2z g>0\). The locally unique full NS evolution preserves rotational and meridional reflection symmetries, so the no-swirl structure and eigenline alignment persist through a short genuine time interval, with local positive stretching persisting by continuity. Yet \(|\nabla\xi|^2=1/r_\perp^2\) wherever ω≠0. The geometric viscosity is real and strictly positive. This exactly refutes the stronger claim that positive stretching always forces a nonzero strain-eigenline torque or that geometry must break every instance of local alignment. It is not a singularity witness or a proof that maximal-eigenvalue alignment persists.

## 7. Exact remaining question

**Already proved:** every A doubling has a non-summable normalized geometric loss relative to the idealized maximal-stretch and magnitude-diffusion budget. This is necessary even when the favorable alignment is maintained, and also holds in the actual active pressure zones.

**Not proved:** that the *same actual fluid* cannot compensate this loss through renewed amplitude, triad coherence and signed interzone exchange. (G4) permits an ideal budget larger than 1; subtracting δ again from S_j would count the original viscosity twice. The signed target remains a proof of
\[
 S_j\le 1-\delta_j+\epsilon_j,\quad
 \delta_j\ge0,\quad\sum\delta_j=\infty,\quad\sum|\epsilon_j|<\infty
\]
or disjoint-block equivalent, from an independent upper bound on the same available signed production. A viable concrete next attack is to compare the required \(B_j^{\rm ideal}\ge1+\delta_M/4\) on the same receiver cylinders to the bounded *single* common pressure/phase/annular renewal response, not adding (G4) on top of existing νA. No such upper bound yet. B contains arbitrarily slow normal-clock intervals; the compact-cylinder proof applies to any disjoint normalized fast subwindow with order-one actual normalized growth and the stated smoothing bounds, not automatically to all B records.

**NEMESIS next diagnostic:** compute (G1) for u and high v_j on actual completed records, use \(|\nabla\omega|^2-|\nabla|\omega||^2\) or cross-product form with stable zero handling; verify exact closure, all negative returns and same positive pressure cylinders. Numerical finite-grid directional defects cannot establish uniform δ_M or singularity absence.

**CORE status:** algebra, scaling, compactness contradiction and exact Schwartz counterexample checked independently against the prior signed balance. No independent-agent or numerical execution claimed. ¾D₃ unchanged.
