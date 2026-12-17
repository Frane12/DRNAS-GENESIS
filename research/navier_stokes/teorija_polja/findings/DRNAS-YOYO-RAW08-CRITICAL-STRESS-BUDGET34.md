# DRNAS YO-YO — critical-pool stress upper bound and overlap-weighted record price 34
17 Dec 2026. Targeted continuation of MATERIAL-OVERLAP-STRESS33 (1bed5811), ANNULAR-FRAME-RECORD32 and DISJOINT-RECORD-COST31. New upper bound on the same U_j of 33; no claim of bibliographic novelty, no new proof admission. Physical R3 norms, radian unitary Fourier, smooth real solenoidal finite-energy unforced NS prefix, nu>0.

## 1. Critical tail pool controls a weak-L3 multiplier
At a fixed time define M=sup_(r>0) r ||P_{>=r}u||2²/(2nu²). For f=u or any orthogonal sharp radial restriction of u the same upper bound on tails holds. For any cut R>0, dyadic shells [s,2s), s=2^(-j)R, j>=1, and unitary Fourier Cauchy give
 ||P_<R f||infty <= C_l nu sqrt(M) R, C_l=sqrt(7/3)/pi.
Indeed each shell costs (nu sqrt(M)/pi) sqrt(7/3) s, and sum s=R. Also ||P_>=R f||2²<=2nu² M/R. Choose R=lambda/(2 C_l nu sqrt(M)) for lambda>0. Chebyshev and the low-mode pointwise cap yield
 measure{|f|>lambda}<=16 C_l nu³ M^(3/2)/lambda³.
If M=0 the field is zero. Thus for the decreasing rearrangement f*(s) of |f|,
 f*(s)<=A nu sqrt(M) s^(-1/3), A=(16 C_l)^(1/3).
This is a fixed-time weak-L3 estimate, not the strong L3 endpoint criterion. It uses no Lp contraction of a sharp projector.

## 2. Elementary product estimate with actual dissipation
For any vector g with finite homogeneous H1 and sufficient decay, the rearrangement inequality gives
 int |f|² |g|² <= A² nu² M int_0^infty s^(-2/3) g*(s)² ds.
For mu(t)=measure{|g|>t}, layer cake gives the last integral =6 int_0^infty t mu(t)^(1/3) dt <=9 sum_(j in Z) 4^j mu(2^j)^(1/3).
Apply scalar homogeneous Sobolev ||v||6<=C_S||grad v||2 to truncations v_j=min((|g|-2^(j-1))_+,2^(j-1)). On {|g|>2^j}, v_j=2^(j-1). Hence 4^(j-1) mu(2^j)^(1/3)<=C_S² int_{2^(j-1)<|g|<2^j}|grad |g||². Summing disjoint gradient bands and using |grad |g||<=|grad g| yields
 || |f| |g| ||2² <=36 C_S² A² nu² M ||grad g||2².
This supplies the multiplier estimate without assuming time-integrability of ||u||4^4 or invoking an unproved bound on acceleration. Constants deliberately conservative.

Keep exactly 33's annular test A_band=P_[2K,4K)u, l=P_<K u, z=P_>=K u, stress T=z tensor u+l tensor z. The Frobenius triangle inequality and the preceding estimate for f=u and f=l, g=z, give
 ||T||2² <= C_* nu² M(t) Y_z(t), C_*=144 C_S²(16 C_l)^(2/3), Y_z=||grad z||2².
For example with the classical sharp scalar R3 Sobolev constant C_S=(2/pi)^(2/3)/sqrt(3), C_*=103.20967323766737; using any valid larger C_S also works. This constant is not for normalized T3. Integrate over record window I_j of 33 on the actual same trajectory. With H_j its prefix cap and D_zj=nu int_I Y_z, obtain
 U_j <= C_* nu² int_I M(t)Y_z(t) dt <= C_* nu H_j D_zj.
Units U=L^7/time^3; nu H D_z same. Finite on each capped prefix, no claim of uniform global integrability when H_j unbounded. No extra physical dissipation.

## 3. Combine exact signed lower and upper action bounds
Use the original same-label coefficient beta_j, h=nu² H_j/K_j, annular gain Delta=E_A(t)-E_A(s)>=h/8, and D_A=nu int_I ||grad A_band||²=2nu S>0. The signed inequality of 33 gives
 U_j beta_j² >= 2nu (Delta+D_A)²/D_A >= 8nu Delta >= nu h.
Together with section 2,
 beta_j² D_zj >= nu²/(C_* K_j).
More precisely C_* H_j beta_j² D_zj >= 2(Delta+D_A)²/D_A. The high-band price D_zj is already part of total dissipation (D_A<=D_zj); do not add it to the cost floor of 31/32. The windows are time disjoint, so
 sum_j 1/(K_j beta_j²) <= C_* E0/nu².
This is a new necessary restriction on decorrelation of stress and strain at genuine first records. It is not a bound on overlap between different record intervals. If on such an interval D_zj<=L nu²/K_j, then beta_j>=1/sqrt(C_* L); that upper normalized dissipation premise is not established by this argument. For arbitrary unbounded K_j, even beta_j->0 can be compatible with the series (e.g. H_j=8^j, K_j=64^j, beta_j=2^-j in fixed reference units, purely scalar accounting not NS). The prior record floor sqrt(H_j)/K_j and this new beta-dependent floor can both be summable; no contradiction or universal regularity. Retain all signed work in actual diagnostics. No equivalence to material pressure/B_hi. Next: seek a signed bound on the same-event stress/strain overlap together with the actual scale jump; or measure these two quantities on complete adverse records, not another decay-only replay. R3 OPEN.

## 4. Executed independent finite checks
Actual local Python check.py seed171234: 10000 exact Fraction tests of 2(Delta+D_A)^2/D_A>=8Delta with normalized Delta>=1/8; 41 exact dyadic layer-cake factor checks; all pass. Independently computed radial integrals for a smooth finite-energy divergence-free R3 initial profile u=(-y,x,0) exp(-|x|²/2), nu=1. Fourier |uhat|²=(xi_x²+xi_y²) exp(-r²), so F_r=(4pi/3) int_r^infty s^4 exp(-s²) ds. Numerical scalar maximization rF_r gives M=2.417391743328885 at r=1.1279948712200374; Y=13.920819992079268; int |u|^4=.9843506216076513. For single product f=g=u, ratio to section 2 upper cap .0011336462506167432. Six rescalings lambda=.25,.5,1,2,4,16 verify same dimensionless ratio using exact scaling laws; not six independent field integrations. These are initial profile quadratures/finite algebra, not DNS, first-hit histories, a certified supremum, or mesh/dt convergence. Analytic inequalities do not rely on these checks. Reproduction: scipy quad radial formulas, scipy minimize_scalar on rF_r; script and JSON local. No claim that Gaussian profile generates a growing record.

## Operations
Verified HEAD 1bed5811efc34e9c658f228e10df1a948cd686ed, read full 33. Latest five runs 50028211545/50025092487/49960039050/49959347987/49953385565 and latest five artifacts 17103686388/17103002267/17102722211/17102208620/17101964899 unchanged in scoped initial check. No duplicate download, no new historical ledger/clock inventory or complete late-record fields, no new targeted CORE or DNS (NOT_RUN). No index/proof ledger/schedule/threshold edits. This is a focused analytic continuation, not a complete operational campaign audit.
