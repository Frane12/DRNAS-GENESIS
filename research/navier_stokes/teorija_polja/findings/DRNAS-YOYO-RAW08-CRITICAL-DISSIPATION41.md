# DRNAS YO-YO — signed annular renewal and scale-normalized dissipation continuation (41)
17 Dec 2026. Start/prewrite HEAD 742acbbabf68213ce57b1e8ce14d31b58f58fff2. Targeted continuation of RECORD31/32 and SIGNED-EXCURSION40; mathematical change from absolute energy-floor accounting to scale-localized, scale-invariant actual viscous payment. Read canonical P0, RAW08, #416, #300 latest pair-shell comment 7804900558 and previous clock directive. No claim of literature novelty or exhaustive duplicate search. This is a conditional continuation criterion, not general regularity.

## 1. Exact signed renewal and quantitative payment on the same path
Smooth finite-energy unforced solenoidal R3 NS, nu>0, unitary Fourier, radian wavevector, initial H1; work on compact regular prefixes [0,t0] of [0,T), T finite. E=||u||2²/2, Y=||grad u||2², X=||Delta u||2², E'=-nu Y. F_r=||P_{>=r}u||2²/2. For a fixed K>0 let A=P_[2K,4K)u, E_A=||A||2²/2, J_A=<A,-P_Leray div(u tensor u)>. Use dimensionless a=K E_A/nu², theta=nu K² t, j=J_A/(nu³ K), d=||grad A||2²/(nu² K).
Then EXACT da/dtheta=j-d, d>=8a, and for I=[s,t]
 D_K(I)=(K/nu) int_I ||grad A||2² dt = int_I d dtheta
        =(K/nu²) int_I (||grad A||2²/Y)(-dE),
with ratio zero at Y=0. Only a weighted part of the original energy loss; not a new physical sink. D_K and a are invariant under NS scaling u_b(x,t)=b u(bx,b²t) at fixed nu and K_b=bK. Theta is the fixed-band viscous clock, not the global normalized E clock. Material packet K and pressure work are distinct; Leray/pressure orthogonality for this solenoidal spectral pairing does not remove local pressure traction from the material ledger.
Multiplying the actual signed balance by (3/2)sqrt(a) gives EXACT (including at a=0, since a^(3/2) is C1)
 a(t)^(3/2)-a(s)^(3/2)+(3/2) int sqrt(a)d dtheta
    =(3/2) int sqrt(a)j dtheta.
No monotonicity of a, sign of j, or recurrence law assumed.

Set H=sup_{v<=t0,r>0} r F_r(v)/nu², finite on regular compact prefixes. With l=P_<K u, z=u-l, low-low support does not reach A. Full signed J_A=<grad A,z tensor z+l tensor z+z tensor l>. As in 32, but retain actual a in every factor:
 ||grad A||inf<=C_g' nu K² sqrt(a), C_g'=sqrt(992/5)/pi;
 ||grad A||2<=4 sqrt(2) nu sqrt(K a);
 ||z||2²<=2nu² H/K;
 ||l||inf<=C_l nu K sqrt(H), C_l=sqrt(7/3)/pi.
First bound is Fourier Cauchy over [2K,4K), radial integral int_2^4 r^4 dr=992/5. Last uses dyadic shells [s,2s), s=2^-m K, m>=1, each bound C_l nu sqrt(H)s, sum s=K. All norms are physical R3 norms. Therefore
 |j| <= C_* H sqrt(a), C_*=2 C_g'+16 C_l=16.746700316149635.
Apply this upper bound only after the signed identity. Since d>=8a,
 a(t)^(3/2)-a(s)^(3/2)+(3/2) int sqrt(a)d dtheta
      <=(3 C_* H/16) D_K(I).
Dropping the nonnegative integral is a weaker valid bound. This sharpens the record cost by keeping the annulus-dependent amplitude instead of replacing sqrt(a) by sqrt(H/2) before integration.

## 2. First-record consequence
Use RECORD31/32 hypotheses: if M(t)=sup_r rF_r(t)/nu² is unbounded on [0,T), take eightfold first hits H_j=8^j H_base and attaining radii 2K_j, with K_j>=nu² H_j/(2E0)->infinity. On I_j=[T_(j-1),T_j], prefix cap H_j. At endpoint a>=H_j/4 by F_(4K)<=nu² H_j/(4K); start a<=H_j/16 by previous cap. Thus
 D_(K_j)(I_j) >= (7/(12 C_*)) sqrt(H_j) = .0348327325575 sqrt(H_j).
In physical units actual annular dissipation >= .0348327325575 nu² sqrt(H_j)/K_j, compared to prior 32's smaller lower floor 1/(8 C_A). The dimensionless floor diverges for unbounded H_j, even if the absolute floor is summable. I_j have disjoint interiors. No second charge to energy and no double-counting with RAW08 signed near-band work; this is a necessary condition on the SAME first records, not an equivalence with material B_hi.

## 3. Quantitative high-frequency tail consequence
Let delta=limsup_(K->infty) D_K([0,T)), with each integral over the smooth prefix to T by monotone limit. If delta<infty, section 2 rules out unbounded global M. (On any finite frequency interval D_K<=K E0/nu².) Define the finite nonnegative asymptotic pool
 H_inf=lim_(R->infty) sup_{t<T,r>=R} rF_r(t)/nu².
Claim H_inf <= (3 C_* delta/2)^2.
If H_inf=0 trivial. Otherwise fix any h>H_inf and a sufficiently large R0 so rF_r/nu²<=h for r>=R0, all t<T. For K>=R0 the z estimate uses h. Low l splits at R0: its bounded part has ||P_<R0 u||inf<=L0u=sqrt(E0)R0^(3/2)/(pi sqrt(3)), and remaining shells obey ||P_[R0,K)u||inf<=C_l nu K sqrt(h). A partially intersected shell uses F_max(s,R0)<=nu² h/max(s,R0)<=nu² h/s. Thus
 |j| <= (C_* h +16 L0u sqrt(h)/(nu K)) sqrt(a).
The same signed integral inequality holds with this coefficient replacing C_*H. Select r_n->infty and t_n<T with r_n F_(r_n)(t_n)/nu²->H_inf; let K_n=r_n/2. Since 2r_n F_(2r_n)/nu²<=H_inf+o(1), liminf a_n(t_n)>=H_inf/4. Initial a_n(0)<=Y0/(8nu² K_n)->0. Apply on [0,t_n], take liminf left and limsup right, then h down to H_inf:
 (H_inf/4)^(3/2) <= (3 C_* H_inf/16) delta.
This proves the claim and delta >= .0398088372086 sqrt(H_inf) if H_inf>0. No assumption of uniform compactness of the path at T. As a check the tail decomposition rF_r/nu²=2 sum_(m>=0) 2^-m a_(2^(m-1)r) implies rF_r/nu²<=4 sup_{K>=r/2}a_K. The converse lower bound on a at approximately maximizing tail radii above is essential.

## 4. Self-contained conditional R3 continuation
For transparency derive a conservative small-pool continuation bound without importing a numerical or unverified threshold from elsewhere. Write g=grad u, Y=||g||2², X=||grad g||2². Suppose h>H_inf and uniform rF_r/nu²<=h for r>=R0. By the same dyadic Fourier Cauchy bound now for the derivative, sum s²=R²/3, using int_1^2 x^4 dx=31/5. For every R>0,
 ||P_<R g||inf <= L0+c nu sqrt(h) R², L0=sqrt(E0)R0^(5/2)/(pi sqrt(5)), c=sqrt(31/5)/(3pi)=.26419507493569433.
Set b=c nu sqrt(h), lambda0=4 L0. For lambda>=lambda0 choose R²=lambda/(4b). Then low gradient <=lambda/2. Chebyshev gives measure{|g|>lambda}<=4||P_>=R g||2²/lambda². Layer cake and Tonelli-Plancherel:
 ||g||3³ <= lambda0 Y +12 int_lambda0^infty ||P_>=sqrt(lambda/(4b)) g||2² d lambda
            <= lambda0 Y+48b X.
Low part integral equals int min(|g|,lambda0)^3<=lambda0 Y. Upper bound uses int_0^infty 1_{lambda<=4b|xi|²} d lambda=4b|xi|². All Frobenius norms. Zero datum trivial; choose h>0 to avoid b=0. Differentiate full NS, pressure cancels in the whole-space H1 pairing, Y'/2<=||g||3³-nu X. Thus if h<(48c)^-2=.006218248740605693, Gronwall gives uniform Y on [0,T) and standard local H1 continuation across T (and finite int X). In combination with section 3, a sufficient strict condition is
     delta < delta_* = 1/(72 C_* c) = .0031391606197838963.
This threshold is conservative, not optimal; no literature priority claim. In particular D_K->0 suffices. Conversely a regular H1 continuation gives int_0^T X finite, D_K<=int X/(4nu K)->0. Therefore on a finite maximal smooth prefix with H1 data, continuation is equivalent to D_K->0; a possible failure must have limsup D_K>=delta_*. This is a conditional test, not a proof delta small for arbitrary solutions. No conclusion that bounded but large delta implies regularity. No R3 numerical or T3 threshold transfer.

## 5. Precise remaining obstruction
For dyadic nonoverlapping annuli K_m=2^m K_ref, energy equality implies only sum_m (nu²/K_m)D_(K_m)<=E0. It permits for example a formal scalar allocation D_m=1 on all m>=1 with finite geometric energy cost. This is NOT a constructed NS solution. Absolute energy pricing cannot on its own establish delta<delta_*. Need actual signed nonlinear flux/geometry to control the scale-resolved dissipation (or show that phase-coherent transfer cannot sustain the positive dimensionless payment). Do not try to derive divergence of the old sqrt(H_j)/K_j floor by an upper bound on K_j alone: the already necessary K_j>=nu²H_j/(2E0) makes that floor series summable for geometric H_j regardless. The new target is frequency-weighted physical loss on the same trajectory, not another absolute-energy identity. Signed renewal integral is retained above and can be evaluated jointly with RAW08 near-band records and the epsilon clock. Spectral projection pressure cancellation does not prove a signed material pressure bound.

## 6. Executed independent finite checks and operations
Local Python Fraction script check.py: 5,000 synthetic nonnegative paths a(theta)=x(theta)^2 with linear x, d=(8+c_test)a, j=a'+d; exact integrated signed identity, cap inequality and retained nonnegative term checked, including 43 entirely negative and 364 sign-changing source paths. 1,000 finite radial mass arrays, 24,000 exact tail-sum identity/inequality checks, radial integrals and rational coefficients independently checked. All passed, minimum exact slack zero. These are arithmetic checks, NOT a PDE simulation, interval certification, or proof of the analytic premises. Reproduce path test: independent seed171241, endpoints p,q from randint(0,40)/10, duration L from randint(1,40)/10, c_test=randint(0,20)/5; integrate x^n=L sum_(i=0)^n p^i q^(n-i)/(n+1), cap=max(1,2(q-p)/L+(8+c_test)max(p,q)). Verify delta a^(3/2)+(3/2)int x d=(3/2)int x j <=(3/16)cap int d. Radial mass arrays: 24 exact nonnegative entries randint(0,50)/(100*2^i), check weighted tail relation at each of 24 cutoffs. Script SHA256 16b51e917239d7c458f7fedb6eede73f728b80d03fc14cb486aceb27909c6361, results JSON SHA256 40a2b4d31e743bab96aef956d97a022ab2131b1f3e5ad2b93ec0c502f3a1bfe3 (local; not separately uploaded).
Verified start HEAD, canonical directive, RAW08, complete 30/31/32/40 and #300 latest signed pair increments. Commit workflow searches push/schedule/workflow_dispatch empty at start. Scoped run50025092487 jobs154208122593/154209071118/154209071199 success, 154218837965 skipped, artifacts17103686388/17102722211/17102208620/17101287850; run50028211545 job154218870026 success, artifacts17103002267/17101964899. IDs/digests unchanged from 40, no redundant log or ZIP replay. No global Actions enumeration/native dispatch exposed, no exhaustive historical YOYO-CLOCK inventory. TAIL-POOL09 attempted path not found; section 4 is independent, no borrowed continuation threshold. No new DNS, grid/dt study, native CORE/NEMESIS/NHC (NOT_RUN), proof-memory admission, or schedule edits. Next single target: extract D_K from existing compatible full-field histories, compare signed work in same disjoint record windows and derive a scale-resolved depletion estimate; no additional absolute-cost repetitions. Global R3 regularity OPEN.
