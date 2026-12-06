# PRESSURE-BAND-DOUBLING08 — positive net recharge at consecutive first speed doublings

Inactive analytic pre-admission adapter for #153, stacked on #288 pinned fcadcce427666a1be34d3b30e3113757a1400841, dedicated CI 47641148018 and common CI 47641147999 both successful on that head. This adapter does not depend on the terminal band-dissipation lower bound of LOCK23/24 for its new finite-interval result. Classical unforced incompressible NS on R3, constant nu>0, smooth finite-energy solenoidal data and compact smooth prefixes (e.g. H^s with sufficient higher regularity). No assertion of global regularity, no new native solver query or PDE simulation, no active registry, schedule, main, certificate or ledger edit. Independent analytic review pending.

## 1. Explicit heat-Leray bounds and minimum first-crossing duration

All vector norms are Euclidean and matrix/tensor norms Frobenius. Let M(t)=||u(t)||inf, L>0, and a=t_L, b=t_(2L) consecutive first hitting times of L and 2L, respectively, starting with speed below L. Assume both belong to the smooth existence interval. Thus M(a)=L, M(b)=2L and M(s)<=2L on [a,b]. Write Delta=b-a. For the normalized heat kernel G_t, ||grad G_t||_1 <= sqrt(6t)/(2t) < C_H/sqrt(t), C_H=2, using its second radial moment. The kernel for e^(t Delta_x) P div, acting on a tensor F, is delta_ij partial_k G_t + integral_t^infty partial_k partial_i partial_j G_s ds, contracted with F_jk. This is the full Leray projector, with no pressure dropped. Its first term has map norm |grad G_t|. For the second, the Frobenius norm of the third derivative of the Gaussian is bounded by
    G_s(x)[|x|^3/(8s^3) + 3 sqrt(3)|x|/(4s^2)].
The Gaussian moments E|X|^2=6s, E|X|^4=60s^2 give E|X|^3<=60^(3/4)s^(3/2)<22s^(3/2). Since sqrt(18)<17/4, the L1 bound on the third derivative is strictly less than (22/8+51/16)s^(-3/2)<6s^(-3/2). Integrate from t to infinity to obtain
    ||e^(t Delta_x) P div F||inf <= C_B ||F||inf /sqrt(t), C_B=14.
The same kernel bound applies to each additional free derivative index with Frobenius norms, by Minkowski and the tensor contraction inequality. For viscosity nu replace t by nu t. The kernels and their bounds follow from the heat formula for (-Delta_x)^(-1), or from Fourier multipliers; they do not require L-infinity boundedness of P alone.

The full mild NS equation, heat contraction and M<=2L give
    2L <= L + 8 C_B L^2 sqrt(Delta/nu).
Therefore Delta >= nu/(64 C_B^2 L^2) = nu/(12544 L^2).
No future solution beyond b is invoked.

## 2. A Lipschitz bound at the second hitting time

Set h=nu/(26 C_B L)^2<Delta and s=b-h. On this final subinterval M<=2L. With K_h=sup_(0<d<=h) sqrt(nu d)||grad u(s+d)||inf, compact smoothness makes K_h finite. Differentiate the full mild formula, transferring the additional spatial derivative onto u tensor u (all components retained), and use ||grad(u tensor u)||inf<=2 M||grad u||inf. The beta integral integral_0^d (d-r)^(-1/2)r^(-1/2) dr=pi yields
    K_h <= 2 C_H L + 4 pi C_B L sqrt(h/nu) K_h.
Since 4pi/26<1/2, K_h<=4 C_H L and at b
    ||grad u(b)||inf <= K L^2/nu, K=104 C_H C_B=2912.
This bound uses the preceding first-crossing window, not a rescaled BUC2 hypothesis or a static initial-field bound.

## 3. Universal positive NET band work on each actual doubling interval

Write m=|u|, n=u/m where positive, X_lambda=(1/2)int (m-lambda)_+^2 dx, j_lambda=(m-lambda)_+ n. Testing the unchanged NS equation by j_lambda gives X_lambda'=P_lambda-nu D_lambda, with P_lambda=-int j_lambda dot grad p and D_lambda the full nonnegative viscosity pairing of #259, including direction and magnitude derivatives. Convection vanishes by div u=0. On a compact smooth prefix the chain rule, spatial cutoff limit and finite-band Fubini are justified by the finite energy and bounded smooth norms. Integrate in lambda over [L,2L]; denote Xband, B_L[p], Dband the integrated storage, signed work and dissipation. At a, Xband=0; at b,
    Xband(b) = (1/6) int (m(b,x)-L)_+^3 dx
since m<=2L. The gradient estimate in section 2 implies that, at a maximum of m(b), the speed excess dominates (L-K L^2 |x-x_b|/nu)_+. If the maximum is not attained, use a sequence with values approaching 2L and let the error tend to zero in the lower bound. No assumption of the same center at different scales is made.

Integrate the cone in three dimensions: with r0=nu/(K L),
    Xband(b) >= (4pi/6) L^3 r0^3 integral_0^1 q^2(1-q)^3 dq
             = pi nu^3/(90 K^3)
             > c_* nu^3, c_*=1/(30 K^3)=1/740790435840.
Thus the exact band balance gives the unconditional finite-interval implication
    integral_a^b (B_L[p] - nu Dband) dt >= c_* nu^3.
The universal conservative constant need not be optimal. This result is for completed doublings on one actual smooth solution, even when total energy is small and the center moves between doublings. It is not a proof that such doublings cannot continue. For a finite maximal smooth time T, unbounded M follows from the usual H1 continuation estimate: testing against -Delta u and Young gives Y'<=C nu^-1 M^2 Y for Y=||grad u||2^2; bounded M on a finite interval implies bounded H1 and continuation. For L_j=2^j L0 above the initial maximum, the first hitting intervals are then ordered, disjoint apart from endpoints, and tend to T.

## 4. Strengthened relative pressure-dissipation gate on the actual first-crossing windows

Use the full potential pressure split and adaptive radius R(t) of #286/#288. Its complete far work satisfies |B_L[p_F]|<=C nu^4 G/E0, G=||grad u||2^2, E0=||u(t0)||2^2/2>0. For the hypothetical finite maximal time and windows I_j=[t_(L_j),t_(2L_j)], set epsilon_j=(C nu/E0)int_I_j G dt. The exact energy identity gives epsilon_j->0. Combining the above proof with the #288 paired increment bound (conditional on review of that adapter) gives
    d_j+c_* <= sqrt(theta_j d_j A_j/12)+epsilon_j,
where d_j=nu^-2 int_I_j Dband, A_j=L_j nu^-4 int_I_j H_R^2, theta_j=int_I_j ||grad j_L||2^2/(L_j int_I_j Dband). All integrals are now on the SAME finite first-crossing window; no terminal lower bound from LOCK23/24 was used. Dband is nonnegative, and d_j>0 on a completed doubling because j_L becomes nonzero on an open spacetime set and its gradient cannot vanish identically in space for a nonzero finite-energy j_L. The resulting necessary inequality is
    R_j=theta_j A_j/(12 d_j) >= [1+(c_*-epsilon_j)/d_j]^2 > 1
for all sufficiently late windows. If d_j is uniformly bounded above this gives a uniform strict gap; that additional bound is not established. On each late window the signed near net surplus is >=c_* nu^3/2 after subtraction of the band dissipation. Consequently summing the positive near net surplus over matched bands on disjoint first-crossing intervals must diverge. An independently derived finite sum, or a violation of the necessary inequality along infinitely many proposed completed late doublings, suffices to rule out finite maximal time. Do NOT equate this window ratio with #288's terminal interval ratio; they are distinct. All radii are instantaneous pressure-splitting parameters, not moving filters differentiated in time.

## 5. Remaining obstruction, adversarial control, and admission

The preceding inequalities establish a positive scale-invariant recharge requirement, not a finite available budget. At the scalar-ledger level, L_j=2^j in normalized units, time lengths proportional to L_j^-2 and ordinary dissipation integrals proportional to L_j^-1 are summable, although scale-weighted band dissipation and net work can remain positive per interval. Thus no contradiction follows from global ordinary energy and the minimum duration alone. This is an arithmetic compatibility control, NOT a velocity field, pressure, or actual NS solution. A universal cross-band budget exploiting the dynamics of one solution is still UNKNOWN. No assertion that a single physical vortex persists, nor that it vanishes before critical concentration. #285/#287 pulse families are across different initial data, and do not falsify a per-datum cumulative gate. A critical rescaled profile could maintain finite nonzero band work. Alpoge–Buckmaster repo ad53419de079eb8f95f60313473374624a348546 and lean/NOTICE checked 2026-12-06: no provided certificate or reproduced profile, CLAIMED/PENDING; no forced/fractional/T3 transfer.

Actual local exact Fraction replay: 289 scaling/normalization cases, 4913 band primitive checks, 36 relative gate cases, 64 scalar ledger controls, explicit Gaussian moment rational inequalities, and two independent rational computations of the cone integral. PASS. Source SHA256 ee3298e58255851a289f3b95407ff379205b98d3cf3473fd626b56a809b96dc6, git blob 95549c18dbc9af2fc495e7aaaac3c0de6d20a2aa. These test arithmetic only; they are NOT a proof of the PDE derivation, a trajectory, or independent continuum review. PR-only reproducibility CI. Proposed inactive typed obligation R3-PRESSURE-BAND-DOUBLING08-SAME-TRAJECTORY-CUMULATIVE-BUDGET, domain R3_UNFORCED_NU_POSITIVE, status UNKNOWN. Existing reviewed source integration, native CORE selection without CDCL fallback, source-bound CNF/model/proof audit and independent NHC review required before registered experiment. Do not duplicate Z-COLLAPSE workers. Native_CORE NOT_RUN; analytic_review PENDING; universal_regularity UNKNOWN.
