# DRNAS YO-YO — material overlap obstruction and compulsory same-event stress action 33
17 Dec 2026. Targeted continuation of ANNULAR-FRAME-RECORD32 (358f2427), DISJOINT-RECORD-COST31 and REV3.30/3.31. Read concurrent adverse TG and critical-headroom/phase-reversal additions (dc8a85ff,46c0a795; indexed 4517dc9e). These contain actual finite q-upcrossings and a finite critical-pool record, but not the eightfold first-hit premises of 31/32. This note does not duplicate those integrations or infer a universal monotone critical pool. No proof admission or bibliographic novelty claim.

## 1. Exact R3 necessary same-event stress/strain overlap
Keep the hypothetical unbounded critical-pool first hits of 31/32, on ONE smooth unforced solenoidal finite-energy trajectory, physical L2. For each fixed record K,H put h=nu²H/K, A=P_[2K,4K)u, E_A=||A||²/2, l=P_<K u, z=u-l. At T_prev, E_A<=h/16; at T_j, E_A>=h/4. Let s be the last time E_A=h/8 between these endpoints, and I=[s,T_j]. Then delta E_A>=h/8, E_A>=h/8 on I, and these intervals are time disjoint. The exact annulus balance and Fourier support give
  E_A'=int S_A:T dx - nu ||grad A||²,
  T=u tensor u-l tensor l = z tensor u+l tensor z,
  S_A=(grad A+grad A^T)/2.
The l tensor l term pairs to zero globally since its Fourier support is below 2K; this subtraction is a signed spectral diagnostic, not a local physical stress or a separate pressure work. The pressure projection cancels in the global solenoidal test only. The stress is symmetric. Integrated incompressibility gives ||grad A||²=2||S_A||².

On the actual full-flow material labels a (measure preservation), define
  s_A(a)=int_I |S_A(X(a,t),t)|² dt,
  t_A(a)=int_I |T(X(a,t),t)|² dt,
  S=int s_A da, U=int t_A da.
Both are positive for such a record. Define normalized action densities p=s_A/S and q=t_A/U and coefficient beta=int sqrt(p q) da in [0,1]. By signed balance and pointwise Frobenius/time Cauchy,
  h/8+2nu S <= int_I int S_A:T <= sqrt(S U) beta.
In particular
  U beta² >= (h/8+2nu S)²/S
            = nu h+(h/8-2nu S)²/S >= nu h.
Thus every true annular record requires positive stress/strain overlap in the SAME labels over its record interval, and
  U >= nu³ H/K.
If independently U<=C nu³ H/K, then beta>=1/sqrt(C). The latter is conditional, not a universal bound. U is stress-square time action, not physical dissipated energy; units L^7/T^3, equal to nu h. Neither its global integrability nor a uniform normalized upper bound follows from int||grad u||² finite alone. In particular ordinary interpolation estimates ||u||4^4 by a multiple of ||u||2 ||grad u||2³, not an available time-integrable bound. No relation between beta for one record and the overlap of different records follows from this calculation. No double accounting of nu||grad A||². This is a new necessary diagnostic for actual full-field first-hit histories, not an alternative sufficient regularity criterion.

## 2. Exact full NS T3 control: material overlap of two band actions need not be positive uniformly
On the normalized 2pi periodic box, choose integer m>=1, n1=4m²,n2=12m² and strain profiles
  g1(y,0)=cos^(2m)(y/2) cos(n1 y),
  g2(y,0)=sin^(2m)(y/2) cos(n2 y).
Each has zero mean and real disjoint Fourier supports | |k|-ni |<=m. Let f_i be their zero-mean periodic antiderivatives and evolve by the heat equation at nu>0. The full velocity u=(f1(y,t)+f2(y,t),0,0) is an exact smooth unforced incompressible 3DNS solution with constant pressure, since u.grad u=0. Material y labels are fixed. Choose K_i=n_i/3: for m>=1 the bands [2K_i,4K_i) contain their respective spectra and no other band (at m=1 still strict upper endpoint). These are different spectral scales on ONE exact solution for each m. Define I1=[0,d1], I2=[d1,d1+d2], d_i=1/(nu n_i²), disjoint windows of fixed fraction 1/9 of respective viscous windows. Annular strain-square is g_i²/2. Define action densities p_i(y)=int_Ii g_i² dt / mean_y int_Ii g_i² dt, and overlap O=mean min(p1,p2) <= beta12=mean sqrt(p1 p2).

At t=0 beta0<=2(4m+1)4^-m: the envelope product <=4^-m; mean g_i(0)²=(1/2)binom(4m,2m)/2^(4m)>=1/[2(4m+1)] since the carrier double frequency exceeds envelope degree. For each band, compare g_i(t) to exp(-nu n_i² t)g_i(0). Relative L2 error is <=epsilon_i=exp(nu tmax_i(2n_i m+m²))-1 by the exact Fourier multipliers. This bound also holds in the joint space-time L2 norm relative to the reference field. The map taking a time norm is contractive in spatial L2, and normalization changes the distance by at most factor 2 relative to the reference norm. Thus ||sqrt(p_i)-|g_i(0)|/||g_i(0)||2||2 <=2epsilon_i. Cauchy for the normalized densities gives
  0<=O<=beta12<=min(1,2(4m+1)4^-m+2epsilon1+2epsilon2) ->0.
Here nu tmax1 n1²=1 and nu tmax2 n2²=10. Both epsilon_i=O(1/m). This proves no uniform positive overlap solely from material measure preservation, spectral annuli, and a nonzero action during critical-length windows, even for exact full NS solutions. It does NOT disprove a necessary overlap specifically between successive growing first records: these shear solutions have zero nonlinear work and only heat decay. Different m are different data; not an infinite sequence of records of one solution. Normalized T3, not finite-energy R3. No inference of physical core identity or universal decorrelation.

## 3. Executed independent tests
Local NumPy script check.py: m=4,8,16,32; Fourier evolution of the exact shear class with nu=1, FFT band retention at | |k|-ni |<=m, independent spatial padding and Gauss-Legendre time quadrature 16->32 nodes. 12 correlated evaluations, no new nonlinear DNS. All satisfy analytic beta12 cap and O<=beta12. Finest (m, O, beta12):
  4, .0011432911777961362, .004471897923463516
  8, 3.416101901199745e-6, 1.795131448201125e-5
  16, 3.8296798546203966e-11, 2.787488034686821e-10
  32, 6.4180012999058e-21, 3.625211467166836e-15
The m32 beta12 is near roundoff; no certified relative accuracy of tiny overlaps. Spatial padding changed O by about 16–18% at m4–16 (absolute differences small), so these figures are quadrature diagnostics rather than precise relative convergence claims. At fixed padded grid time quadrature refinement agrees closely, not an evolved dt test (heat evolution is exact in coefficients). Analytic limiting result does not rely on these numerical values. 10000 exact rational tests of U beta² lower-bound algebra, seed171233, positive h,nu,S=randint(1,100)/randint(1,100), verify (h/8+2nu S)²/S>=nu h and equality with nu h+(h/8-2nu S)²/S; zero failures. Script SHA256 26e32bb0de74071cbf488fcbefefc6abd844582335d338e7f9a851bc1fae632f; JSON SHA256 977f6617d3fa068e0153ce33b3d190c1030d3d61df8d4aa265fc4eefdeba56e1 (local files). Reproduce p_i by time quadrature of exact heat multipliers on the explicit trigonometric polynomials, then normalize by spatial mean.

## Operations and next
Initial HEAD c7f6caa1; concurrent changes 46c0a795 and 4517dc9e reviewed before writing, distinct critical headroom and phase control. Latest four runs 50028211545/50025092487/49960039050/49959347987 and four artifact IDs 17103686388/17103002267/17102722211/17102208620 unchanged in scoped initial check. No new archive or job logs by ID, no repeated downloads. No targeted CORE dispatch (NOT_RUN), no new full DNS, no schedule/index/proof-ledger modifications. Next: evaluate U beta² and signed stress action at actual first-record windows, or derive an upper bound on the same-trajectory normalized stress action that enforces a non-summable price or a quantitative inter-record handoff. No universal cross-record overlap derived; global R3 OPEN.
