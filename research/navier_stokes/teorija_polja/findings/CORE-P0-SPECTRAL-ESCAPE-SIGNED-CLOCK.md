# P0 — low-band escape and signed dissipative clock on first-record ascents
16 Dec 2026. Analytic continuation of 1a8bb4e45ad901c7a3ff2093511b84ccbff47874 and 3eb261e894611d9c3e975f5bc63e49c947063cff; different from another fixed-cut threshold audit. No bibliographic novelty claim. Unforced smooth R3 prefix with finite E, H1 initial datum (take smooth data or a positive smooth starting time), nu>0. E=||u||2²/2, Y=||grad u||2², X=||Delta u||2², dD=nu Y dt. All spatial norms are integrals, not T3 means.

## Exact projected estimate (pressure retained in full NS)
For fixed M>0 set a=P_{|xi|<M}u, Y_l=||grad a||2², X_l=||Delta a||2²; high counterparts Y_h,X_h are orthogonal. Since a is divergence-free, the pressure term paired with Delta a vanishes exactly. Project the full velocity equation:
    Y_l' + 2 nu X_l = 2 <Delta a,(u.grad)u>.
Holder (3,6,2), homogeneous Sobolev ||u||6<=C_S sqrt(Y), and Bernstein ||Delta a||3<=C_B M^(1/2)||Delta a||2<=C_B M^(3/2)sqrt(Y_l) give
    Y_l' <= C M^(3/2) Y sqrt(Y_l) <= C M^(3/2) Y^(3/2),
C=2 C_B C_S. Bernstein follows by interpolation between L2 and the Fourier-support L-infinity bound. Only L2 orthogonal sharp projection, no assumed Lp boundedness of spherical multiplier. No neglect of high-high transfer; the RHS includes all of u. Units L³/T³ on each side.

## New necessary spectral escape on a hypothetical finite first H1 blowup
Let Y0>0, Yn=2^n Y0, tn first hitting Yn, I_n=[tn,t_(n+1)], J_n=[sn,t_(n+1)] the final ascent after last Yn hit. All tn exist if Y unbounded; Y<=2Yj on I_j and Yn<=Y<=2Yn on J_n. Delta E_j=nu int_{I_j}Y, sum Delta E_j<=E0. Use the existing P0 K_n=K0 (Yn/Y0)^(1/3)(n+1)^(2/3), M_n=2K_n. Freeze M_n even when integrating earlier blocks; do NOT differentiate a moving cutoff. Define q_n=sup_{t in J_n} Y_{<M_n}(t)/Y(t).
Integrate projected estimate from t0 to t<=t_(n+1):
    Y_{<M_n}(t) <= Y0 + (C M_n^(3/2)/nu) sum_{j=0}^n sqrt(2Yj) Delta E_j.
Consequently
    q_n/(n+1) <= 2^(-n)/(n+1) + C_* sum_{j=0}^n 2^(-(n-j)/2) Delta E_j,
    C_* = sqrt(2) C (2K0)^(3/2)/(nu sqrt(Y0)).
Nonnegative geometric convolution, Tonelli:
    sum_n q_n/(n+1) <= 2 + C_* E0/(1-2^(-1/2)) < infinity.
For every delta>0 the exceptional set {n:q_n>=delta} has finite harmonic weight sum 1/(n+1). On its complement the entire final ascent has Y_h/Y>1-delta. Since X_l<=M_n²Y_l and X_h>=M_n²Y_h, X_h/X>=Y_h/Y (positive denominators on ascents). The existing centered sink has D^o/Y>=c_rho Y_h/Y, c_rho=675/1024. Thus in harmonic-density sense both high enstrophy and high palinstrophy shares tend to 1, and D^o/Y cannot vanish at blowup on these ascents. Not a claim that the kinetic energy share tends to 1 or that every block has this property. Equivalently a divergent harmonic subsequence with q_n>=delta rules out such blowup. This theorem uses the same fixed P0 cut, not new DNS or any assumption of monotonicity.

## Exact signed clock requirement
Use existing full split Y'=L_K+H_K-2nu X, |L_K|<=C0 K^(3/2)Y^(3/2), H_K=-8 int det S_{>=2K}. For fixed K_n on J_n define tau_X=Y/(nu X), r_n=H_K/(2nu X), B_n=int_{J_n}(H_K-2nu X)/Y dt (signed, dimensionless). This tau_X is a palinstrophy-to-enstrophy dissipation time, not an identification with a previously separately defined epsilon or turnover time. Then
    B_n = 2 int_{J_n}(r_n-1) dt/tau_X,
    log(2)-B_n = int_{J_n} L_K/Y dt.
As Y>=Yn, |L_K|/Y <= [C0 K_n^(3/2)/(nu sqrt(Yn))] dD/dt. Hence
    |B_n-log(2)| <= C_L (n+1) Delta E_n,
    sum_n |B_n-log(2)|/(n+1) <= C_L E0,
C_L=C0 K0^(3/2)/(nu sqrt(Y0)).
For every delta>0, |B_n-log(2)|>=delta only on a set of finite harmonic weight. In particular for every 0<delta<log(2), on the complement of the union of the two exceptional sets, high shares are near 1 throughout J_n and net high-only signed work above full viscous loss is at least log(2)-delta in the clock. This is stronger than merely divergent sum of positive high work: negative intervals are retained. The exact necessary positive exposure is
    sum_n (n+1)^(-1) int_{J_n} (r_n-1)_+ dt/tau_X = infinity.
A finite such exposure, or a divergent harmonic subsequence with B_n<=log(2)-delta, would exclude blowup. This is a conditional continuation criterion, NOT a proved uniform bound.

## Remaining mathematical obstacle
Because q_n is small in harmonic density, the radial high share and f=X_h/X cannot furnish a small factor on those final ascents. At least one of temporal activation and normalized signed cubic efficiency theta must be controlled, or the signed negative intervals must cancel enough positive work. No estimate above bounds that exposure from E0 alone. For example the previously admitted scalar budget Delta E_n proportional to 1/Yn is summable, can have B_n=log(2) and q_n near zero; these scalar quantities do not assert existence of an NS solution. A short physical duration is insufficient if 1/tau_X or r_n grows. Need genuine time/history estimate of the signed high-only source (or cancellation), with correct clock weighting. H_K is not pressure work alone. Next single priority: prove a bound for signed B_n/positive exposure using the high-band projected dynamics, retaining negative intervals; no additional threshold scan.

Operational: main verified at 1a8bb4e at start and before write. Rechecked actual RECORD-BLOCK49 run 49777187164 (three record jobs 153350979147/170/184 all success and smoke success), RECORD-WINDOW run 49777255129 (three record jobs 153351341819/892/979 all success and smoke success), CHECKPOINT37 original run 49744630872 (128 success job 153241302944; original 96 failure job 153241302896, recovered previously). No new job IDs in these runs; no new archives read or rehashed, no new DNS, no independent interval/native certificate, no exhaustive Actions list through connector. Fixed-cut m=8 previous T3 data do not establish adaptive R3 B_n. This file is analytic only. Global R3 OPEN.
