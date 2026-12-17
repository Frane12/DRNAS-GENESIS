# P0 YO-YO — exact shared transport cancellation and signed deformation source (49)
17 December 2026. Start/prewrite HEAD 8578c896c6614b2b3e7b4b5c23a6c4427800d36f. Targeted continuation of SIGNED-ALIGNMENT-EVOLUTION48 (aa0dd600) and ALIGNMENT47. Read canonical P0, concurrent RHYTHM24 (issue416 comment7811248405) and minimal_core_rev3_42; preserved. This is a new decomposition of the combined two nonlinear terms of 48, not a new evolved trajectory or an independent regularity proof. No bibliographic novelty claim.

## 1. EGZAKTNO R3: eliminate the common advection BEFORE estimating
Use the smooth unforced finite-energy solenoidal NS definitions of 48: A=-Delta, W=curl, omega=Wu, N=-P(u.grad u)=P(u cross omega), P=Leray. mu=||omega||²/||u||², alpha=<u,omega>/||u||², v=omega-alpha u, beta=<Au-mu u,v>/||v||², c=mu-beta alpha, L=A-beta W-c I, r=Lu. R=||r||, S=||N||, a=r/R, b=N/S, eta=<a,b>. All scalar products physical L2. Work on positive-denominator intervals; if the force vanishes, use unnormalized P=<Au,N> in the original production ledger, not an angle through zero. For a finite Galerkin model use the fixed retained solenoidal projector throughout.

For a solenoidal vector field z set T z=-P((u.grad)z), D z=-P((z.grad)u). T is skew in the solenoidal L2 space, including on the retained Galerkin subspace. At a fixed time the scalar coefficients of L are frozen. Product rules give [A,u.grad]u=(Au.grad)u-2 sum_j (partial_j u.grad)partial_j u and [W,u.grad]u=-(omega.grad)u. Since A,W,L commute with P,
 LN=(T+D)r+cN+V,
 DN[u]N=(T+D)N,
 V=2P[sum_j (partial_j u.grad)partial_j u-beta(omega.grad)u].
The coefficient-motion term from 48 is orthogonal to a,b; no slow-motion assumption.

The two nonlinear contributions from 48 therefore obey
 T_res+T_rebuild =
 <b-eta a,T a>+<a-eta b,T b>
 +<b-eta a,D a>+<a-eta b,D b>
 +c(S/R)(1-eta²)+<b-eta a,V>/R.
The entire first line of contractions involving T is EXACTLY zero by skew adjointness. The antisymmetric part of grad u also cancels from the sum of the two D contractions. Write S_u=sym grad u and e_±=(a±b)/sqrt(2(1±eta)) for |eta|<1. Then
 T_res+T_rebuild =
 (1-eta²)[<e_-,S_u e_->-<e_+,S_u e_+>+c S/R]
 +<b-eta a,V>/R.
At |eta|=1 the original tangent factors vanish; the formula is used in its unnormalized form. Neither common advection nor common rotation can independently maintain this angle. Common deformation need not damp it; the difference of two strain quadratic forms has either sign. No local pressure work has been eliminated from the physical material energy ledger.

A rigorous joint one-sided bound, which no longer charges either common transport separately, is
 T_res+T_rebuild <= (1-eta²)[2||S_u||_(infty,op)+c S/R]
 +sqrt(1-eta²) ||V||_2/R.
For smooth fields ||V||_2 <= 2||grad u||_(infty,F)(sqrt(X)+|beta|sqrt(Y)), X=||Au||², Y=||omega||²; this follows from pointwise tensor Cauchy, Plancherel and projection contraction. All terms have units 1/time; c has units 1/length², beta 1/length. The exact signed contraction of V may be much smaller than its norm cap. This is not a uniform estimate on a possibly singular trajectory. The new joint formula, not two separate caps, is the useful result.

Combining with the exact terms of 48 gives eta'=the expression above +T_comm+T_heat. For |eta|<1, put z=artanh eta. The common linear viscous heat contribution in z' equals nu(||grad e_-||²-||grad e_+||²). Thus any common spectral heat floor cancels as well; only the relative gradient intensity remains, in addition to the signed commutator. No assertion of a universal sign. The relevant regularity gate remains (log C)'=nu mu(g-chi-2) and the exact factorization of g in 47; a declining angle by itself is insufficient if C grows. These are geometry diagnostics, not additive physical dissipation.

## 2. New adverse control on the joint term
On T3 with reference nondimensional units and normalized means take u=(cos y,0,cos 2x) at t=0. This belongs to an exact 2D3C full NS invariant class u=(U(y,t),0,w(x,y,t)); U_t=nu U_yy, w_t=-U w_x+nu Delta w, spatially constant pressure. At the even initial state alpha=beta=0, mu=5/2, R=3/2, S=1, eta=0. For the nonlinear tangent, P=<Au,N>=-mean(U_y w_x w_y). Differentiating with w_t=-U w_x, the advective part in x integrates to zero, leaving P'_nl=mean(U_y² w_x²)=1. Consequently T_res+T_rebuild=eta'_nl=2/3>0 at zero alignment. The viscous contribution there is zero by parity. Exact local NS existence provides a real initial growth interval; not a new DNS, and not an example of blowup.

The obstruction also extends analytically to finite-energy R3 data. Use the zero-mean odd periodic vector potential Psi of this even polynomial, curl Psi=u0, and a nonzero even nonnegative compact smooth chi0. Set u_R=curl(chi0(x/R)Psi(x)). It is compact, solenoidal and even; curl is odd, and the full projected quadratic force is odd. Hence alpha=beta=eta=0 exactly. As in ANNULAR-GATE-LOCALIZATION39, finite modulated Fourier carriers converge in scaled H^m and Wiener norms for each fixed m under derivatives and projected divergences (the projected-divergence symbol extends continuously by zero at xi=0). The O(R^-1) potential correction vanishes in these norms; finite products preserve convergence. With I_j=int chi0^j, pairing and oscillatory averaging give R^-3 ||r||² -> (9/4)I_2, R^-3 ||N||² -> I_4 and R^-3 P'_nl -> I_4, where P'_nl=<AN,N>+<Au,DN[u]N> uses the full projected tangent, not localized pressure-free evolution. Thus eta'_nl -> (2/3)sqrt(I_4/I_2)>0. Smooth local existence and strict positivity for sufficiently large finite R disprove universal joint nonlinear damping on R3. No claim of indefinitely sustained growth on a fixed solution. Here R in the cutoff radius is separate from the norm R=||r|| above.

## 3. Executed independent finite tests
Reused existing locally downloaded full-field artifact16982212996 from run49753901034/job153271810788. Actual ZIP SHA256 4f4204e68e086dbb80a9661bf94a71a706491235cfa020045ecbc1960774f739 rechecked and CRC passed; no new archive ID or new physical sample. Four original retained N96 checkpoint polynomials, component cutoff <=31, 3*31<96, nu=.015, physical periodic integrals. Compute LN and rotational DN independently, compute both advection fields, common deformation, and V separately through physical-space products and projected FFT. Times inherited from 48. All units inverse time in this table.

| time | common T on residual | common T on force | deformation | c(S/R)(1-eta²) | signed V | combined nonlinear |
|---|---:|---:|---:|---:|---:|---:|
|0|14.524023|-14.524023|-.574861|14.690018|4.622394|18.737551|
|.140914875|35.076366|-35.076366|2.983356|3.491696|-9.515963|-3.040912|
|.204498416|69.866279|-69.866279|1.561101|5.536709|-10.073149|-2.975339|
|.247460268|106.569087|-106.569087|.492125|9.386471|-11.769935|-1.891340|

Thus much of the previously observed two-term cancellation is exactly shared advection, while the actual negative balance at the last three checkpoints comes from the signed V contraction overcoming the other two nontransport contributions. Not a universally negative mechanism. The norm bound sqrt(1-eta²)||V||/R at the final state is +56.62349, compared to measured signed -11.76994. Replacing it by a magnitude loses sign and the useful cancellation; no uniform negative bound follows. The initial combined term is positive.

In addition six independent seeded real solenoidal low-frequency polynomial fixtures (seeds1..6, component cutoff2, normalized mean-square one) and the explicit two-carrier control above, with identical retained cutoff4 and padded N24/N32. Four archived +12 random-related +2 exact-control-related =18 static panels, not 18 trajectories. The six random combined terms are positive on these samples; the explicit control gives 2/3 to roundoff on both grids. Max transport-sum abs residual 3.97904e-13, max reconstructed combined abs defect 9.59233e-14, max strain-decomposition defect 9.04832e-15, max relative LN identity defect 4.16248e-14 and DN identity defect 5.15617e-16. Max random paired padding change of combined term 1.77636e-15. All assertions passed. The added exact control was run separately on both grids without replaying the large archive. These are static algebra/FFT checks, not evolved grid or dt convergence, independent physical late-record configurations, or R3 interval certificates. Local check.py SHA256 d8eb8cc7b54d2c9e0fd698746b873ec2740a360207fffac7f34a9d2019046c76; results.json c8e421f08b78772c7dbff5d62af109be1c5de578fed30fffff4cab882c518642. No binary upload claimed.

## 4. Operations and next
Verified HEAD, P0 directive, current ledger rev3.42, 48, #416 RHYTHM23/24; existing five campaigns49648202110/49648784770/49649696068/49654108754/49660793690 verified 14/10/17/12/1 successes and 54 artifact IDs unchanged. RECORD49 run49777187164 four jobs success; recovery run49753901034 success; RHYTHM16 run50065099119 existing success/skipped unchanged. Start HEAD push-run query empty, not exhaustive workflow enumeration. No repeat old logs or fresh artifact download, no new run/job/artifact IDs in checked set. Reuse 48 clock analysis rather than count it as new; thresholds remain right-censored, later matched states and historical CLOCK inventory incomplete. No new DNS or native CORE/NEMESIS/NHC (NOT_RUN), no verified fresh dispatch, no proof-memory/index/schedule changes.

Next single priority: seek a signed time-integrated estimate of the reduced V contraction relative to the strain/cS/R terms, on the same trajectory, or locate a genuinely later compatible field history. Common advection is already canceled exactly, so do not spend another cycle bounding it. The joint term can be positive even at eta=0; a universal instantaneous damping proof is blocked. General R3 regularity OPEN.
