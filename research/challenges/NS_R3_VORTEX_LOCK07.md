# NS R3 VORTEX-LOCK07 — cancellation cost and joint rotation-viscosity barrier
Research-only successor to #238 exact head b71f10de9a69f38efaeb3ba0954b8aa2cb7be614, refs #237 #236 #235 #153. Whole-space unforced incompressible NS, fixed nu>0, fixed center, smooth decaying fields. No literature novelty or universal regularity claim. This is a continuum inequality, not a discretized PDE.

## Exact log-radius reduction
Let w=a(r) cross x as in LOCK06, s=log(r/r_ref), b(s)=r a(r), Q(s)=b b^T-|b|^2 I_3/3, K(s)=J(r)/r^3 where J(r)=integral_0^r z^4 (a a^T-|a|^2 I_3/3) dz. Then K_s+3K=Q, with the decaying convolution K(s)=integral_{-infinity}^s exp(-3(s-z))Q(z) dz. Distinguish Q here from the unscaled LOCK06 tensor. For smooth localized profiles,
 A=4pi integral |K|_F^2 ds,
 D_w=integral |grad w|^2/r dx=(8pi/3) integral (|b_s|^2+2|b|^2) ds.
The first equality follows from dr/r=ds and LOCK06. For the second, w=b cross n is degree-one in angular variables, sphere integral |w|^2=(8pi/3)|b|^2, sphere integral |grad_S w|^2=2 integral |w|^2. The radial part gives |b_s|^2. Actual viscous loss in the weighted energy law is nu D_w.
For an arbitrary smooth decaying velocity u, use the same shellwise angular L2 projection w as LOCK06. Orthogonality to d=u-w holds on each sphere. The angular subspace is fixed in r, so also the radial derivatives are orthogonal; the angular derivatives are orthogonal by -Delta_S w=2w componentwise. Consequently D_u=D_w+D_d, exactly. This does not imply all u is near w. For noncompact profiles require the stated norms and vanishing boundary terms, or pass by appropriate cutoffs.

## Exact tradeoff
Let V=sup_s |b| and I=integral |Q|_F^2 ds=(2/3)integral |b|^4 ds. For V>0, integration by parts on the entire real line:
 I=integral K:(3Q-Q_s) ds.
 Norm identity ||3Q-Q_s||_2^2=9||Q||_2^2+||Q_s||_2^2.
 Pointwise |Q_s|^2=2|b|^2|b_s|^2+(2/3)(b dot b_s)^2<= (8/3)|b|^2|b_s|^2.
 Therefore ||3Q-Q_s||_2^2<=3 V^2 integral (|b_s|^2+2|b|^2) ds.
 Cauchy yields A D_w >= (32pi^2/9) I^2/V^2, hence also A D_u >= the same.
For w=0 set I/V=0 and the statement trivial. In dimensionless variables A/V^4, D/V^2 and I/V^4 this is the same inequality. It is not a uniform positive lower bound when the shape/amplitude factor I/V vanishes. It says fixed nonzero rotational content I and bounded V cannot have A approaching zero and D_w bounded. A is an instantaneous flux-derivative margin, not ordinary dissipation, so it must not be added directly to nu D without a time weight.

## Realizable cancellation family
n(v)=(sqrt(2/3)cos v,sqrt(2/3)sin v,1/sqrt(3)); its unit rank-one trace-free tensor T=n n^T-I_3/3 has zero period average. For fixed real f(s) smooth compact support in log radius (or f=exp(-s^2), flat at r=0 and faster than any power at infinity), set b_k=f(s)n(ks). All resulting velocities are admissible smooth solenoidal finite-energy data, equal kinetic energy across k, since sphere mean |w|^2=(2/3)|f|^2. I,V fixed. D_w=(8pi/3)int [f'^2+(2+2k^2/3)f^2] ds, so D grows quadratically. Choose a bounded periodic primitive H of T. Integrating the convolution by parts, K_k=(f^2 H(ks))/k-(1/k) exp(-3s)1_{s>=0} * [(3 f^2+(f^2)')H(k s)]. Young gives ||K_k||_2=O(1/k), hence A=O(k^-2); the tradeoff and D=O(k^2) also give A>=c/k^2 for fixed nonzero f at large k. Thus a standalone rotation margin cannot be bounded below by kinetic energy, amplitude and radial envelope alone. The examples are independent initial states, not one contracting NS trajectory.

## Joint conditional continuation estimate
Assume full LOCK06 inequality F'<=-A+R (its nonnegative deformation remainder R; not a new unconditional bound) and exact weighted energy M'+nu D_u+4pi nu e(0)=F. Integrate both from t0 to t<T, preserving signs:
 M(t)+integral_{t0}^t [nu D_u+(t-z)A+4pi nu e(0,z)] dz <= M(t0)+(t-t0)F(t0)+integral_{t0}^t (t-z)R dz.
Reserve half the viscosity: nu D_u+(t-z)A >= (nu/2)D_u + (8pi/3)sqrt(nu(t-z)) I/V by AM-GM and the tradeoff. No double counting: the other half of viscosity is used for the tradeoff, not an independent extra dissipation.
Let tau=T-z and C0=8pi/3. Sufficient condition for continuation at the fixed center:
 integral_{t0}^T [tau R-C0 sqrt(nu tau) I/V]_+ dz < infinity.
Indeed with h=t-z<=tau, h R-C0 sqrt(nu h) I/V <= (h/tau)[tau R-C0 sqrt(nu tau) I/V] <= positive part of the latter. This supplies a uniform bound on the right after moving the reserved loss, and M>=0 implies finite integral D_u. Normalize viscosity and apply the one-point gradient CKN epsilon-regularity criterion under suitable extension hypotheses, as in LOCK06. This is an alternative sufficient criterion, not necessarily weaker than LOCK06 for every trajectory. At zero projection take I/V=0. Need independent analytic review of premises, control of R, all centers and spatial escape for global continuation. The central open question is whether deformation renewal can evade BOTH mechanisms, including when rotational content vanishes. No conclusion that every singularity is dominated by this shell projection.

## Executed evidence
Local actual execution: 7 exact SymPy assertions, 1024 rational cases (3 assertions per case), 8 numerical initial-state profiles, two quadrature methods for A and analytic expressions for D and I. For Gaussian f, V=1, I=sqrt(pi)/3, D=(8pi/3)sqrt(pi/2)(3+2k^2/3); A=(2pi^(3/2)/3) integral_0^infty exp(-3d-d^2)[4cos(kd)/9+2cos(2kd)/9] dd, evaluated to d=20 and cross-checked by finite log-radius convolution. k=0 A=0.7053157425697081, D=31.49921989144483; k=64 A=0.0013585395215878083, D=28702.789147748783. Maximum relative method disagreement 9.079e-6; quadratures are NOT interval-certified. Analytic asymptotics above do not depend on these numeric results. Source SHA256 2a43e3a22af95439a4ff6bf930a6e61442bd963e16cad5b60d1a50fb128fa4c6, Git blob ca42cecfcd3b20b615002159d18f0597fa66142f. Reproduce python research/challenges/ns_r3_vortex_lock07.py. No PDE trajectory, native CORE decision or independent theorem audit. PR-only reproducibility CI, no new schedule or active registry/ledger/main changes. Universal regularity UNKNOWN.
