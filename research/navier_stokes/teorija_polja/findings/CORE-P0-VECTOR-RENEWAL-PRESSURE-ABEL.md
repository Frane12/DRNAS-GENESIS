# P0 — cumulative vector renewal: absolute low-pressure budget and signed residual necessity
16 Dec 2026. Continuation of c8a4f7422ee80c8bbdc4de7faf4d9492c08161db (coupled vector acceleration), 20a2d2e (first-record harmonic clock), and orchestrator e19811c (phase gate). Different route: use full unprojected vector b=S omega across all first-record blocks, including the intervening descents, to avoid restarting b or differentiating a moving velocity projection. No bibliographic novelty claim. Smooth unforced finite-energy solenoidal R3 prefix with enough regularity for the identities; nu>0, E0>0, Y0>0. If needed start at a positive smooth time. E=||u||2²/2, Y=||curl u||2²=||grad u||2², X=||grad curl u||2²=||Delta u||2², b=S omega, B=||b||2, J=<omega,b>, P=Hess p. Real physical spatial integrals, unitary Fourier.

## Exact full-vector reservoir and record threshold
The earlier coupled identity gives
    L b = -P omega - 2nu sum_k (partial_k S)(partial_k omega),
    L=partial_t+u.grad-nu Delta.
Integrating against b gives
    (B²)'/2 + nu||grad b||2² = <b,-P omega-2nu sum_k (partial_k S)(partial_k omega)>.
At B>0 divide by B. On the zero set define normalized pairings and dissipation quotient to be zero; B is locally absolutely continuous and B'=0 a.e. on that set. Thus the normalized identity holds a.e.; no division at zero. Units B=L^(3/2)/T², B'=L^(3/2)/T³.
Use Y_n=2^n Y0 and t_n first hit, t0 initial, I_n=[tn,t_(n+1)], Delta E_n=nu int_In Y. At every first hit n>=1 differentiability gives Y'(tn)>=0 (including tangencies). Hence J(tn)>=nu X(tn), |J|<=sqrt(Y) B, and X>=Y²/(2E) by Plancherel/Cauchy. Therefore
    B(tn) >= c_* Y_n^(3/2), c_* = nu/(2E0).
This necessary record threshold does not hold at arbitrary times with decreasing Y. A hypothetical finite first H1 blowup entails all the records, and sum Delta E_n<=E0. No monotonicity on I_n is assumed, only Y<=2Y_n.

## Exact cumulative control of the low OUTPUT pressure acceleration
Choose a pressure-only Fourier cutoff L_n=L0 (Y_n/Y0)^(1/3)(n+1)^(1/3), fixed on I_n. L0>0 has units inverse length. This differs from the older velocity cutoff M_n with log exponent 2/3: the pressure Hessian source is quadratic in the gradient, which requires the smaller logarithmic exponent here. No cutoff acts on b or omega. Write P=P_l+P_h at radius L_n. Pressure satisfies -Delta p=tr[(grad u)²]; f=tr[(grad u)²] has ||f||1<=Y. The Hessian Fourier multiplier is -xi_i xi_j/|xi|² with Frobenius norm 1 away from zero. The low output Fourier integral therefore gives
    ||P_l||infty <= C L_n³ Y,
    ||P_l omega||2 <= C L_n³ Y^(3/2),
with universal C (Frobenius tensor norm), no Lp use of sharp spherical projection. This controls every low output interaction, including high-high inputs; does not control all pressure from low inputs.
Set a_n=1/[(n+1)Y_n^(3/2)]. Using Y<=2Y_n on the ENTIRE I_n,
    a_n int_In ||P_l omega||2 dt
      <= C sqrt(2) L_n³/[nu(n+1)Y_n] Delta E_n
      = C sqrt(2) L0³/(nu Y0) Delta E_n.
Thus
    sum_n a_n int_In ||P_l omega||2 dt <= C sqrt(2) L0³ E0/(nu Y0).
This is an absolute same-trajectory bound paid by the original energy law, not a second dissipation budget. No restriction to final ascents, no cumulative pressure-cut jump term because only a source is split. Physical dimension of the weighted integral matches B/Y^(3/2), T/L³.

## Signed residual necessity by Abel summation (not merely positive episode counting)
For B>0 define, on I_n,
    R_n = -<b,P_h omega>/B
          -2nu <b,sum_k (partial_k S)(partial_k omega)>/B
          -nu||grad b||2²/B.
Let R_n=0 at B=0 and low term likewise. Then B'=-<b,P_l omega>/B+R_n a.e. At a hypothetical finite first H1 blowup all B_j=B(t_j) meet the record threshold for j>=1. For N>=1 the finite Abel identity is
    sum_(n=0)^N a_n (B_(n+1)-B_n)
     = a_N B_(N+1)-a_0 B_0 + sum_(j=1)^N (a_(j-1)-a_j) B_j
     >= -a_0 B_0 + c_* sum_(j=1)^N [2^(3/2)/j-1/(j+1)].
The last harmonic series diverges. The low pressure pairings have absolutely summable weighted integrals by the previous estimate. Hence at a hypothetical blowup,
    lim_(N->infty) sum_(n=0)^N a_n int_In R_n dt = +infinity.
This is a signed necessary cumulative source condition for the full vector, across all records and dips, not an assumption of monotone B. In particular a finite upper bound on the signed partial sums, or the stronger sum of a_n int (R_n)_+, excludes finite H1 blowup. The condition differs from the previous high-only signed clock; it is another necessary consequence of the same hypothetical blowup. No bound on R_n from E0 alone is established. The weighted low pressure bound is exact; it cannot be extrapolated to all output frequencies by sending L0 to infinity, because the constant grows as L0³. The projected high-band b identity would require additional F terms; they are avoided by working with the full u, not discarded.

## Exact adverse control of the viscous part of R_n
On normalized 2pi T3 use U=(V(y),0,W(x,y)), with V=sin y, W=cos x f(y), f=sin^8 y. Divergence is zero and tr[(grad U)²]=0 identically. The unforced NS invariant 2.5D class satisfies V_t=nu V_yy and W_t+V W_x=nu Delta_xy W with constant pressure. At t=0,
    omega=(W_y,-W_x,-V_y), b=S omega=(-V_y W_x,0,0).
In the B² time derivative the advection integral in x vanishes, and
    (B²)'/(2nu) = (1/2) mean_y cos² y f(y) (f''(y)-2 f(y)).
For general integer m>=2 with f=sin^m y, let A=mean cos² y sin^(2m)y. The ratio mean cos^4 y sin^(2m-2)y / A=3/(2m-1) by beta integrals. Thus
    (B²)'/(2nu B²) = [m²-6m+2]/(2m-1).
At m=8, A=715/65536, B²=715/131072, ratio=6/5>0, (B²)'/(2nu)=429/65536. This is a genuine instantaneous derivative for a smooth unforced periodic NS solution for every nu>0, not a Galerkin fit. Pressure contributes zero, so the combined viscous term in B² balance is strictly positive even after subtracting nu||grad b||². This does not mean viscosity creates total kinetic energy, nor that J or Y must grow: in this particular 2.5D class J=0 and Y is decreasing.
Actual local symbolic check executed using SymPy: constructed grad U, S, curl U; confirmed b=(sin x sin^8 y cos y,0,0), tr[(grad U)²]=0, differentiated f twice and evaluated the beta ratios with exact rational arithmetic; all assertions passed. No new DNS.

Transfer the signed viscosity counterexample to R3 smooth finite-energy data. Let A_per=(0,sin x sin^8 y,-cos y), curl A_per=U. Fix nonnegative nonzero chi in C_c^infty, U_L=curl[chi(x/L) A_per]. On its O(L³) support, each fixed derivative of U_L is chi(x/L) times the corresponding periodic derivative plus O(L^-1). The local quartic viscous functional -nu||grad b||²-2nu<b,sum (partial S)(partial omega)> thus equals
    nu L³ (429/65536) int chi^4 + o(L³)
by periodic averaging (nu fixed). Since tr[(grad U)²]=0, the localized pressure source has L2 norm O(L^1/2); the pressure Hessian L2 multiplier gives the same order. The pressure contribution to B²'/2 has magnitude O(L²) using ||b tensor omega||2=O(L^(3/2)). Consequently both the combined viscous functional and the full B² derivative are strictly positive at t=0 for sufficiently large L, for any fixed nu>0. Standard local smooth NS existence applies to U_L. This is not a periodic-to-R3 DNS claim, nor a counterexample to regularity or to a conditional history-dependent bound on R_n; it rules out universally assigning a nonpositive sign to the combined viscous term in this full-vector budget.

## Operational / one next priority
Main checked at c8a4f7422ee80c8bbdc4de7faf4d9492c08161db before write. Rechecked actual RECORD-BLOCK49 run 49777187164 (same four job IDs 153350751997/153350979147/153350979170/153350979184 success), RECORD-WINDOW run 49777255129 (153351002329/153351341819/153351341892/153351341979 success), NEMESIS audit 49815176375 (153482414775 success, previously reviewed). No new jobs in these targeted runs; no new archives downloaded, interval/native certificate, exhaustive Actions inventory, or DNS. New exact symbolic checks local, proof and reproduction formulas in this additive note. Next P0 priority: derive a bound for the signed high-output pressure plus *combined* viscous cross-gradient source R_n using full vector dynamics (rather than discard viscosity or repeat the energy-only argument). If no new control exists, keep the residual explicitly open and return to measurable same-trajectory signed record diagnostics. Global R3 OPEN.
