# NS R3 YOYO-RETURN03 — stretching overlap and energy cost of successive cycles

Stacked inactive draft on #215 at 5c4f98ff052c48c7cdf9405f5513018ab4523f7b; refs #212/#214/#213/#153. Unforced incompressible R3 NS, fixed nu>0, smooth finite-energy divergence-free H^s data, s>=7 sufficient; estimates on the actual smooth prefix. No arbitrary-data regularity claim. This is an analytic conditional criterion with exact initial-field obstruction and uncertified initial-field quadrature, not a time-evolution experiment.

## 1. Improved stretching production bound

Use m=|omega|, xi=omega/m on {m>0}, S=sym grad u, V=[xi^T S xi-nu |grad xi|^2]_+ on {m>0}, V=0 elsewhere. Let U=||u||2^2, Y=||omega||2^2, D=||grad m||2^2, R=int V^2, P1=int V m, P2=int V m^2. The exact direction/amplitude decomposition from #215 gives Y'/2+nu D<=P2, U'=-2nu Y and R<=Y/3. Define rho=3R/Y and chi=P1/sqrt(RY), q=rho chi; set ratios to zero when denominators vanish. Cauchy-Schwarz gives 0<=chi<=1, 0<=q<=rho<=1. Holder with exponents (2,4,4) applied to (Vm)^(1/2)(V^2)^(1/4)(m^6)^(1/4) yields
    P2 <= P1^(1/2) R^(1/4) ||m||6^(3/2)
        <= C_S^(3/4) P1^(1/2) R^(1/4) D^(3/4),
where the sharp scalar Sobolev constant C_S^3=16/(27 pi^4). Maximizing A D^(3/4)-nu D over D>=0 gives 27 A^4/(256 nu^3). Hence
    Y' <= P1^2 R/(8 pi^4 nu^3) = q^2 Y^3/(72 pi^4 nu^3).
The improvement retains actual spatial overlap of magnitude and positive net stretching. It is not a new unconditional control of q. Also P1<=Y/sqrt(3), so integral_0^t P1<=U(0)/(2 sqrt(3) nu), unconditionally on a smooth prefix. If integral P1^2 is finite, then Y'/Y<=P1^2/(24 pi^4 nu^3) implies continuation. An L1-in-time bound does not imply the needed L2-in-time bound.

Geometric depletion background: https://pmc.ncbi.nlm.nih.gov/articles/PMC8065050/ ; classical a priori L1-vorticity estimates are related but not the same as the overlap inequality (https://collaborate.princeton.edu/en/publications/navier-stokes-equations-and-area-of-interfaces/). No literature-wide novelty or optimality claimed.

## 2. Energy-clock Osgood and cycle cost

With C_nu=144 pi^4 nu^4, the reciprocal identity gives
    1/Y(t) >= 1/Y(s) - int_s^t q^2 (-U')/C_nu.
If q^2 Y<=B on a smooth prefix, log Y is bounded since integral Y<=U(0)/(2nu). More generally assume q^2 Y<=B[1+log(1+Y/Yref)] for fixed finite B and fixed Yref>0. For W=log(1+Y/Yref), W'<=B Y(1+W)/(72 pi^4 nu^3); Gronwall bounds W uniformly. Thus either sufficient assumption excludes a finite maximal smooth time via standard H1 continuation. The logarithm has dimensionless argument. No estimate of B for arbitrary data has been proved.

Suppose a nonzero solution has finite maximal smooth time T*. H1 local continuation implies Y becomes unbounded. Set Y_j=2^j Y(0), and t_j the successive first hitting times of these levels (t_0=0). These times increase to T*; no monotonicity of Y between hits is assumed. Let DeltaU_j=U(t_j)-U(t_(j+1)), positive for nonzero solution, and define the energy-weighted mean
    Q_j=(int_(t_j)^(t_(j+1)) q^2 (-U') dt)/DeltaU_j.
Integration gives the NECESSARY inequality
    Q_j DeltaU_j >= C_nu/(2 Y_j).
In particular Q_j=0 is incompatible with a completed doubling. Every infinite doubling chain must satisfy
    sum_j 1/(Y_j Q_j) <= 2 U(0)/C_nu.
Replacing Q_j by any certified upper bound B_j on that weighted mean gives a sufficient obstruction to an infinite doubling chain whenever sum_j 1/(Y_j B_j) diverges. A concrete sufficient target is Q_j<=K(j+1)/Y_j for all sufficiently late cycles, with K finite and possibly datum-dependent: then the energy cost per cycle is >=C_nu/[2K(j+1)], whose sum diverges. This criterion permits instantaneous spikes and nonmonotone cycles; no such universal along-trajectory estimate is known. A bound on sup q^2 is sufficient but more restrictive than the weighted mean.

## 3. Exact scalar stress control

For nu=1, put h=(1-t)^(1/4) on 0<=t<1 and prescribe scalar Y=100/h^3, U=1+800h, rho=q=h, chi=1. These obey U'=-2Y, U>=1, 0<q<=1, Y'=75/h^7 <= q^2 Y^3/(72 pi^4) since pi^4<100; q tends to zero, Y tends to infinity, integral Y=400, and integral q^2(-U')=800/3. The logarithmic target fails: q^2Y=100/h. These are prescribed scalar histories, NOT a velocity field or NS solution. They show that decreasing q to zero plus the global energy and upper enstrophy ODE alone cannot establish regularity. At the formal doubling levels Q_j is of order Y_j^(-2/3), and its resulting energy cost bound is summable. This motivates the stronger cycle target rather than asserting a singularity.

## 4. Initial-field obstruction and quadrature

Use the reversed c=2 Gaussian reference field w of #212/#215 with polynomial P. Exact Gaussian moments give U_ref=23 pi^(3/2)/4, Y_ref=143 pi^(3/2)/8; divergence zero. The exact cube |x_i|<=1/8 polynomial enclosure gives m>=3, sigma>=7/4, |grad xi|^2<=1/4, so V>=3/2 for reference viscosity 0<=mu<=1. Thus R>=9/256, P1>=9/128; since pi<4, Y_ref<143. Consequently
    rho>=27/36608,
    q^2=9 P1^2 R/Y^3>=6561/12265013116928.
For fixed physical nu>0 take u_b(0,x)=b^(3/2)w(bx), b>=1, with equivalent reference mu=nu b^(-1/2). At t=0, U_b=U_ref, Y_b=b^2 Y_ref, R_b=b^2 R_mu and P1_b=b^2 P1_mu. Hence the lower bound on q^2 persists at sufficiently large b. In particular q_b^2 Y_b grows without bound, even though U_b and nu are fixed. No instantaneous q^2Y bound by a finite function of U and nu alone can hold on all smooth data. The same obstruction applies to q^2Y/[1+log(1+Y/Yref0)] with fixed Yref0>0. It does NOT disprove full-datum constants, a cycle mean estimate, or a time-dependent bound along one solution.

Optional numerical quadrature used axial and z-reflection symmetries; Gauss-Legendre on r,z in [0,L] with measure 4 pi r dr dz. Three configurations (n,L)=(96,7),(192,8),(384,10) were actually executed. Finest-grid approximations:
    mu         rho          chi          q
    1          .018001      .239062      .0043033
    .5         .031902      .304709      .0097209
    .25        .048242      .360406      .0173867
    .125       .063411      .400504      .0253965
    .0625      .075044      .425771      .0319516
    .03125     .082834      .440217      .0364651
    0          .093927      .458260      .0430430
mu=0 is only a formal initial-field directional-potential limit, not a positive-viscosity trajectory. At mu=1, 1/chi^2 approx 17.5, the improvement in the coefficient relative to the rho-only bound at this one datum. These are uncertified initial-field approximations: no outward error/tail enclosure, no evidence of subsequent temporal behavior. No periodic-to-R3 extrapolation.

## 5. Evidence and limits

Actual local Python/SymPy/Fraction replay PASS: 256 discrete Holder/Cauchy fixtures, 8 scalar controls, 8 concentration fixtures and 128 cycle-cost fixtures (400 total) plus symbolic Young identity and exact Gaussian cube and moment checks. Source SHA256 8080a451684de3ee2c87025b7d1411f415c2dd769c4b45fa1700a4c7f28f1c3a, verified remote Git blob 8741cfd209eba4bedc013511e2f25193ff92d7d0. Reproduce python research/challenges/ns_r3_yoyo_return03.py --quadrature with SymPy and NumPy. Counts are finite arithmetic checks, not PDE solver validation. Independent analytic review PENDING; trajectory NOT_COMPUTED; native_new_decision NOT_RUN; universal_regularity UNKNOWN.

Next actual proof obligation: certify Q_j upper bounds from the SAME continuous R3 solution, using the existing certified residual/slab machinery and the full nonlocal strain; account for uncertainty in m near zeros. In particular seek Q_j<=K(j+1)/Y_j or a more general divergent energy cost series, with K from full initial datum and nu. The arithmetic code does not perform that step. No changes to main, registry, scheduler, prior certificates or existing native-gated campaigns. No standalone CI research campaign; require reviewed compatible integration and existing CORE gate before activation.
