# DRNAS YO-YO — high acceleration via stress and negative half derivative 27
17 Dec 2026. Targeted continuation of HIGH-ACCELERATION-ACTION26 (52043e918bfe25b6a446d17e1e205d07b7a91570), with concurrent orchestrator REV3.28 (HEAD 58adb5798c75446d80618f440a396d2abda84cd4). Same frozen RAW08 M_d, W, K, Q, B*, eligible windows, effective C_K<3/16 criterion. This is a new estimate of the SAME high commutator source, not a second payment or change to issue416 original S_K. No proof admission or bibliographic novelty claim.

## 1. EGZAKTNO R3: stress split and half-derivative bound
On a smooth finite-energy unforced solenoidal R3 prefix with sufficient integrability, let Lambda have symbol |xi| in the unitary Fourier convention. Use ell=2Q<=K/4, Q=K0^(1/3)K^(2/3), b=P_{>=Q}u, a=u-b, w_h=P_{>ell}P_{>=Q}N_full, N_full=-Leray div(u tensor u). Since the product of two fields supported in |xi|<Q has support |xi|<=2Q, the exact identity is
  w_h=-P_{>2Q} Leray div(b tensor u+a tensor b).
This eliminates two external low velocity legs from the high acceleration stress, not every mixed low-high term.

For scalar, vector or tensor products with the compatible Euclidean/Frobenius norms the R3 product bound is
  ||Lambda^(1/2)(fg)||2 <= c ||grad f||2 ||grad g||2, c=1/sqrt(8).
Proof: at each xi use Cauchy-Schwarz in the unitary convolution, weighting by |eta|^2|xi-eta|^2, and use int_R3 d eta/(|eta|^2|xi-eta|^2)=pi^3/|xi|. The last identity follows by combining denominators with int_0^1 [s|eta|^2+(1-s)|xi-eta|^2]^-2 ds, translating, and integrating the radial square denominator (pi^2/m with m=|xi|sqrt(s(1-s))). Integrate in xi, apply Tonelli; (2pi)^-3 pi^3=1/8. All component contractions in the products below have pointwise norm <= product of norms. This is a homogeneous R3 inequality, not a normalized T3 constant. Projection is contractive in Fourier L2 with each homogeneous weight. Consequently, writing Y=||grad u||2^2, Y_Q=||grad b||2^2,
  ||Lambda^(-1/2)w_h||2 <= 2c sqrt(Y Y_Q).
No assertion of uniform L2 acceleration. Pressure projection is retained exactly.

## 2. EGZAKTNO/UVJETNO R3: same signed source, different bound
From 26, C_h=<w_h,F>, F=(b.grad)Mb+(grad Mb)^T b-M[(b.grad)b]. Set b_H=P_{>=K/2}u, b_l=b-b_H, B=||b_H||2^2/2. With M=M_d fixed at a time and lag, r^2 M<=2/(3nu), so
  ||grad(grad Mb)||2 <= (2/(3nu)) ||b_H||2.
Apply section 1 to both products in the first two terms of F. For the third, write (b.grad)b=div(b tensor b); M kills b_l tensor b_l after div by support. By dual homogeneous Sobolev Hdot^(1/2)->L3 with constant C_{1/2}, ||Lambda^(-1/2)g||2<=C_{1/2}||g||_(3/2). With Hdot^1->L6 constant C_1, the remaining stress satisfies
  ||Lambda^(1/2) M div(b tensor b)||2
     <= (2/(3nu)) C_{1/2} C_1 ||b_H||2 (||grad b||2+||grad b_l||2).
Tensor divergence has symbol norm <=r; these are physical R3 constants. Thus
  ||Lambda^(1/2)F||2 <= [4(c+C_{1/2}C_1)/(3nu)] sqrt(2B) sqrt(Y_Q).
Duality and the actual stress then give
  |C_h| <= [8sqrt(2)c(c+C_{1/2}C_1)/(3nu)] sqrt(B) sqrt(Y) Y_Q.
All equalities preserve actual sign; this LAST inequality is an absolute cap only. No derivatives of sharp projectors, no Lp contraction of such projectors assumed. Define C0=8sqrt(2)c(c+C_{1/2}C_1)/3.
For the original I, B*=sup_I B>0,
  |int_I C_h(M_(t-v);w_h(v))dv|/B* <= C0/(nu sqrt(B*)) int_I sqrt(Y) Y_Q dv.
If B*=0 take normalized contribution zero. This is an alternative sufficient smallness condition for this one term: the RHS tending to zero uniformly over original eligible windows. It uses no L2_t L2_x acceleration hypothesis, no unproved finite-life or monotone envelope. Both RHS and C_K dimensionless: Y has L^3/time^2, B L^5/time^2, nu L^2/time. Cannot infer the needed bound from int Y_Q->0 alone; sqrt(Y)/sqrt(B*) can be unbounded. Initial endpoint and cubic viscous terms from 24 remain; low acceleration 25 unchanged. No pressure/material B_hi equivalence and no addition of dissipation.

## 3. Precise scaling obstruction to this cap, not to regularity
On a base smooth nonzero finite-energy solution on a short [0,t0] with B*>0 and t0<=1/(nu K^2), take actual NS solutions u_lambda(t,x)=lambda u(lambda^2 t,lambda x) at fixed nu and K_lambda=lambda K. I_lambda=[0,t0/lambda^2]. Keep even K0 fixed, so Q_lambda/lambda=K0^(1/3)K^(2/3)lambda^(-1/3)->0. Then E_lambda(0)=E0/lambda, int_I_lambda Y_lambda dt=lambda^-1 int_I Y, B*_lambda=B*/lambda. Yet
  [int_I_lambda sqrt(Y_lambda) Y_(Q_lambda),lambda dt]/[nu sqrt(B*_lambda)]
    -> [int_I Y^(3/2) dt]/[nu sqrt(B*)] >0
by dominated convergence on the smooth base interval. Thus the usual upper energy and integrated-enstrophy bounds (even tending to zero along this family) cannot yield uniform vanishing of this particular normalized absolute cap over all short windows and all data. This does NOT establish a failure on the fixed-data eligible late-record windows, nor nonvanishing of actual signed C_h, nor singular solutions. Do not equate scaled different initial data with one trajectory. It identifies exactly where a further signed estimate or specific record geometry is required. R3 OPEN.

## 4. Executed finite periodic operator tests (not DNS)
Local Python/NumPy, seed171227+i (i=0..5), six real Gaussian Fourier fields generated once on 16^3, same coefficients projected onto zero-mean solenoidal cube max_i |k_i|<=4 and unit L2 norm (normalized T3 spatial means) independently on N=16,24,32. Cuts (K,Q)=(2.5,.75),(4,1),(4.5,1.1), nu=.02,.2, nu K^2 d=.4. These use ell=2Q for stress support but NOT the asymptotic ell<=K/4 condition of 25; the new bound only needs Q<K/2. 108 correlated static cases, 36 distinct parameter/field cases across three grids. Full products retained on cube; alias cannot enter the retained support. Compare independently projected advective and stress forms of w_h; compare source inner products; test direct discrete duality and stress norm, and low-low leakage in M div stress. Max acceleration split L2 defect 4.756191314057303e-16; max C_h discrepancy 9.540979117872439e-18; max |C_h|/(||Lambda^(-.5)w_h||2 ||Lambda^(.5)Leray F||2)=.05993437493727312; max ratio of acceleration negative norm to retained high stress half norm=.3814734240297332; max low-low leakage 1.7613355696499407e-17. Finest 36 signs 14 positive,22 negative. Same retained finite-series operator comparison: max |C_N16-C_N32|=1.1275702593849246e-17, N24 vs N32=1.6479873021779667e-17. This is padding/grid consistency of a fixed bandlimited input, NOT evolved grid convergence or dt convergence. No R3 constant evaluated numerically. First diagnostic stress norm included outside-retained Fourier coefficients; corrected to retained high stress and reran; final ratio above. No new time evolution.
Reproduction: normalized FFT norm='forward'; generate source FFT of rng.default_rng(171227+i).normal(size=(3,16,16,16)); embed mode indices -4..4 to grid N modulo N, project and normalize as described. adv(a,b)=FFT(sum_j a_j partial_j b) masked to retained modes, tensor(a,b)=FFT(a_i b_j), div(t)_i=sum_j i*k_j t_ij. For each cut/nu, compare:
  wh=-P_{>2Q} Leray adv(u,u)
  wh2=-P_{>2Q} Leray div(tensor(b,u)+tensor(a,b))
  F=adv(b,M*b)+FFT([sum_i b_i partial_j(Mb)_i]_j) masked-M*adv(b,b)
  C=Re sum conj(wh)*F
  norm_s(x)=sqrt(sum |k|^(2s)|xhat|^2) on nonzero retained modes
  dual=norm_(-.5)(wh)*norm_(.5)(Leray F)
  stress=norm_(.5)(P_{>2Q}(tensor(b,u)+tensor(a,b))) on retained modes
  leakage=norm_0(M div(tensor(b_l,b_l))).
Local executed script SHA256 e77c54a7232738a873efad7c06f0a82a7d24af2c7131e5049483cc2d8f222c1f; script not separately uploaded. No claims of independent time trajectories.

## 5. Operations / clock
Actual initial HEAD 58adb579, comparison since 52043e9 has only GLOBAL_SYNTHESIS and REV3.28. Index 411 nodes, 7 open priorities, unchanged proof status. Read canonical P0, issue416, #300 comment7791056260, CLOCK11, prior findings 24–26, REV3.28 and ledger. REV3.28 newly reports three related T3 material continuation runs (N32 dt .02/.01, N40 dt .02, t=2.4->2.8), compression action cap utilization .2167190/.2169405/.2238965; N40 energy residual 9.9756e-7, log balance defect .00505352, max gradients still spatially unresolved, no complete upward RAW08 crossing. Exact high-strain dissipation price there is disjoint spectral budget, not an extra payment here. These are orchestrator-reported local results, not independently downloaded/replayed in this cycle. No new binary archive for these inspected.
Latest 20 runs completed, zero queued or in_progress; head has no Actions runs. Latest 15 artifact IDs unchanged. All five scoped runs GEOMETRIC23–EPSILON27 (49648202110/49648784770/49649696068/49654108754/49660793690) have 54/54 successful jobs, 54 unexpired artifacts, IDs previously inspected. Latest skip job153992765863; orchestrator failed job153990944416, two successes and one skipped in run49959347987. Direct individual-job endpoint rejected; run jobs listing succeeds. No new log/artifact IDs; no duplicate download or rerun, no new CI success after repair. Clock11 matched shape/Re thresholds and exact negative control already documented; 256 reference evidence noted there, native run/job linkage still not established. Independent nu-only and full nonlinear matched-Re phase/spatial scale/coherence histories not completely inventoried; no new archive ID to advance this specific coverage, and 18 continuous RAW08 interiors unverified. No native CORE or DNS (NOT_RUN), no schedule, threshold, proof ledger or index edits.
Next single priority: use actual signed C_h on full-record late-window Fourier histories, or derive a cancellation coupling this signed quartic term to the remaining cubic viscous source before estimating norms. The absolute cap above alone cannot yield the fixed-data record criterion. R3 OPEN.
