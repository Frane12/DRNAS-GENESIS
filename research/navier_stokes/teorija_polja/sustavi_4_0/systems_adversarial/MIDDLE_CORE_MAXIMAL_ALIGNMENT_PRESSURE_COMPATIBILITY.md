# DRNAS — Exact maximal alignment can compensate directional viscosity locally

31 Dec 2026. **DOKAZANO:** one finite-energy full NS initial field with two simultaneous opposite-Poisson-sign neighborhoods and actual growing vorticity despite directional viscosity, even at *maximal* strain eigenline alignment; exact signed eigenvalue-loss and relative-direction equations. **OPEN:** cumulative uncompensated deficit, A and B. ¾D₃ untouched. No new time simulation or singular trajectory.

Base [5dea41df, §§1–7](https://github.com/Frane12/DRNAS-GENESIS/commit/5dea41dfb92d0c28545fe6e55c22eb6ac315c696). This adversarial test strengthens its §6 example from eigenline alignment to the simple largest strain eigenvalue. The previously established divergent ideal-versus-real gap is unaffected.

## 1. One explicit solenoidal initial field; two zones

Use cylindrical \((r,\theta,z)\) in unit length coordinates, two different heights \(z_i\) with disjoint smooth axisymmetric cutoffs supported away from the axis, identically 1 near \((r,z-z_i)=(1,0)\). Let \(\zeta=z-z_i\), \(c_1=1/2,c_2=2\), \(b>3\nu/2\), and define the full compactly supported streamfunction as the sum of the cut-off copies of
\[
\psi_i=b[-r(2-r)\zeta-c_i r\zeta^2/2-c_i(r^3/3-r^2/2)] .
\]
The velocity \(u_r=-\partial_z\psi/r,\ u_z=\partial_r\psi/r,\ u_\theta=0\) is one smooth compactly supported divergence-free field on \(\mathbb R^3\), including the axis where it is zero. There is no forcing, separate pressure or imposed future motion.

On each plateau, direct differentiation gives
\[
u_r=b(2-r+c_i\zeta),\quad
u_z=b[(2-2/r)\zeta-c_i\zeta^2/(2r)-c_i(r-1)],
\quad\omega_\theta=b[2c_i-2\zeta/r^2-c_i\zeta^2/(2r^2)] .
\]
At its center, the velocity gradient in the orthonormal cylindrical basis is
\[
\nabla u=b\begin{pmatrix}-1&0&c_i\\0&1&0\\-c_i&0&0\end{pmatrix},
\quad S=b\operatorname{diag}(-1,1,0),\quad \omega=2bc_i e_\theta .
\]
Thus \(\alpha=\xi^TS\xi=\lambda_{\max}=b\) with simple gap g=b, and \(\omega\times S\omega=0\). The exact Poisson law fixes \(q=-\Delta p=\operatorname{tr}[(\nabla u)^2]=2b^2(1-c_i^2)\); its signs are opposite, no choice of pressure allowed. The actual scalar magnitude has \(\Delta|\omega|=-bc_i\) there (the radial part of the scalar cylindrical Laplacian vanishes at \(\zeta=0\)), \(|\nabla\xi|^2=1\). Consequently
\[
D_t|\omega|= \alpha|\omega|+\nu\Delta|\omega|-\nu|\omega||\nabla\xi|^2=bc_i(2b-3\nu)>0.
\]
For ν=1,b=2 the independently recomputed center quantities are:

| c_i | Vorticity magnitude | q | stretching | scalar diffusion | directional diffusion | net material rate | D_dir density |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1/2 | 2 | +6 | +4 | −1 | −2 | +1 | 4 |
| 2 | 8 | −24 | +16 | −4 | −8 | +4 | 64 |

Here directional diffusion is in the *magnitude* equation; \(D_{\rm dir}=|\nabla\omega|²-|\nabla|\omega||²\) belongs to the enstrophy equation and is not an additional magnitude debit.

Local well-posedness and rotational/reflection symmetries preserve axisymmetry and zero swirl for the full unforced NS solution. In particular S has azimuthal eigenline and ω is azimuthal. The strict maximal-eigenvalue gap, nonzero ω, opposite q signs and positive actual material rate persist on smaller space-time neighborhoods by continuity. The genuine axisymmetric canonical pressure Hessian maps eθ to itself. This is a true short-time full-NS control, not a claim about infinitely many records, or about the sign of qS_m. It falsifies any universal implication from positive geometric viscosity, either sign of q, or perfect maximal alignment to a pointwise nonpositive material magnitude rate.

## 2. Exact signed evolution of the *maximal eigenline loss*

Use the actual full field, fixed inertial frame, \(A=(\nabla u-\nabla u^T)/2\), \(H_p=\nabla^2p\), \(L=D_t-\nu\Delta\). On any open separated-top-eigenvalue chart, λ=λ_max(S) simple, let e be a local unit top eigenvector and \(M=\lambda I-S\), \(d=\omega^TM\omega\). Its sign is independent of the chosen sign of e. This is the first loss density in (G1), different from \(D_{\rm dir}\). From
\[
L\omega=S\omega,\quad LS=-S^2-A^2-H_p,\quad A\omega=0,
\]
orthogonal lower eigenvectors e_k give
\[
C_S=\sum_{i,k>1}\frac{|e_k^T(\partial_iS)e|^2}{\lambda-\lambda_k}
=\sum_i(\partial_i e)^TM(\partial_i e),
\quad
L\lambda=-\lambda^2+|Ae|^2-e^TH_pe-2\nu C_S.
\]
The last equality follows from the second derivative of the simple eigenvalue. Lower repeated eigenvalues cause no ambiguity in the basis-summed expression. Product rule and \(MS=SM\) now yield
\[
\boxed{\begin{aligned}
Ld={}&-|M\omega|^2+|\omega|^2|Ae|^2
 +[\omega^TH_p\omega-|\omega|^2e^TH_pe]\\
&-2\nu|\omega|^2 C_S
 -2\nu\sum_i(\partial_i\omega)^TM(\partial_i\omega)
 -4\nu\sum_i(\partial_i\omega)^T(\partial_iM)\omega .
\end{aligned}}\tag{MA1}
\]
Algebra check: the two stretching terms and the \(-\lambda^2I+S^2\) contribution combine to \(-M^2\); \(\omega^TA^2\omega=0\). Do not discard the mixed diffusion term.

With \(g=\lambda-\lambda_2>0\), \(r=|\omega|\), and angle θ of ω with e, \(d\ge g r^2\sin^2\theta\). Thus
\[
|\omega^TH_p\omega-r^2 e^TH_pe|
\le \sqrt2\,r\,\|\operatorname{dev}H_p\|_F\sqrt{d/g},
\qquad
r^2|Ae|^2\le r^2d/(4g).
\]
The pressure term is a traceless difference of **one and the same Hessian** and vanishes at exact alignment. The trace q alone has no say over its sign. These estimates do not supply a sign for the total RHS and blow-up of 1/g is not excluded.

### 2.1. New exact matching-square at d=0

At any separated point with \(\omega=a e\), use \((\partial_iM)e=-M\partial_i e\), which follows by differentiating Me=0, and the formula for C_S above. Every nonviscous term in (MA1) vanishes there. The remaining three viscosity terms combine *exactly*, not as an inequality:
\[
\boxed{Ld=-2\nu\sum_i [\partial_i\omega-a\partial_i e]^T
 M[\partial_i\omega-a\partial_i e]\le0 \quad (d=0).}\tag{MA2}
\]
The gradient along e drops from this square. On an open region of exact alignment, \(\partial_i\omega-a\partial_i e=(\partial_i a)e\), so this entire contribution vanishes while \(D_{\rm dir}=a^2|\nabla e|^2\) can be positive. This is why the orientation loss and the rotation of the strain frame cannot be counted separately as two dissipative reserves. They may track each other exactly.

## 3. New transverse forcing: when can the moving strain frame stay matched?

Let \(P_e=I-e\otimes e,\ a=\omega\cdot e,\ h=P_e\omega\). Thus \(h\perp e,\ d=h^T M h\). On the perpendicular plane M is positive and invertible; denote its inverse there by \(M_\perp^{-1}\). Apply L to the *actual* eigenvalue equation Se=λe, including the product cross-derivatives. Then
\[
 P_eLe=-M_\perp^{-1}
 \left[P_e(A^2+H_p)e+
 2\nu\sum_i P_e(\partial_iS-(\partial_i\lambda)I)\partial_i e\right].
\]
Likewise \(L(\omega-ae)=S\omega-(La)e-aLe+2\nu\sum_i(\partial_i a)\partial_i e\). Project onto the perpendicular plane to get the genuine mismatch equation
\[
\boxed{\begin{aligned}
P_e Lh={}&S h+
 aM_\perp^{-1}P_e(A^2+H_p)e\\
&+2\nu aM_\perp^{-1}\sum_iP_e(\partial_i S-(\partial_i\lambda)I)\partial_i e
+2\nu\sum_i(\partial_i a)\partial_i e .
\end{aligned}}\tag{MA3}
\]
On an open region of exact alignment with a≠0, both h and Lh vanish there, Ae=0. Multiplication by M and division by a give the exact necessary constructive matching condition:
\[
\boxed{P_e H_pe=
-2\nu\sum_i P_e(\partial_iS-(\partial_i\lambda)I)\partial_i e
-2\nu M\sum_i(\partial_i\log|a|)\partial_i e .}\tag{MA4}
\]
It relates the actual off-diagonal pressure Hessian to actual variations of the strain frame and vorticity magnitude, not to an independently assigned phase. In the example of §1 all three vector terms vanish by axisymmetry (derivatives of eθ are in the azimuthal direction of differentiation, while a is axisymmetric and the derivative of the block-diagonal frame takes the remaining radial direction back to eθ). The directional curvature remains nonzero. Near alignment, (MA3), not (MA4), governs the mismatch. No claim that small h implies small Lh or that a pointwise equality yields a neighborhood equality.

## 4. Next same-history signed test and limitations

Run (MA1)–(MA3) on actually resolved pressure-active cylinders with a smooth cutoff supported in separated-eigenvalue charts. If integrated, keep the full boundary transport and diffusion of the cutoff (and temporal edges); do not differentiate a hard threshold. At eigenvalue collisions this local chart is not applicable without further argument. For a high-filtered field do not use full-field LS,Lω while ignoring the nonlinear filtering commutators.

Compare with qS_m, the same-center earlier annular Bernoulli flux and the existing signed triad response. Exact eigenline alignment and material growth can occur with either sign of q, so no purely pointwise universal coercive lower bound of *uncompensated* loss arises. Even (MA4) is dynamically possible. The still-open result is a same-fluid cumulative cap on compensation, not a sign convention or an additional debit to S_j. No use of ¾D₃.

Historical context: [Galanti, Gibbon & Heritage, Nonlinearity 10 (1997), 1675–1694](https://www.ma.imperial.ac.uk/~jdg/GGHnonlin.pdf) and [Gibbon et al., 2006](https://arxiv.org/abs/nlin/0512034) relate vortex rotation/stretching to pressure-Hessian evolution. Here the verified statements are the explicit maximal-eigenvalue loss identity and matching-square, compatibility condition and one-fluid opposed-sign control, not a claim to have originated pressure-Hessian alignment analysis.
