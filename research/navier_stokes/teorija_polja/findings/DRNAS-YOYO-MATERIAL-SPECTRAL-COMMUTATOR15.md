# DRNAS YO-YO — material-to-spectral commutator 15
17 December 2026. Prewrite HEAD 99b565c69871e84b82b55de97ca2299fb712cdea. Additive to REV3.23 (4054b591, 098880b1, 99b565c6), material 01/04/12, Gaussian e5f81974 and 5272b35d, and issue416. Not a new campaign, not a novelty claim, no change to global proof ledger.

## 1. Exact bridge, with a missing signed term
Smooth unforced incompressible NS, nu>0, decaying finite-energy R3 or periodic T3 with consistent measure. Let X_t(a) be the volume-preserving smooth flow and U_t f=f composed with X_t^{-1} (unitary on spatial L2), L=u.grad. Let H=exp(s Delta), fixed s>0, positive normalized heat kernel G_s. Label each material weight by a: chi_a(t,x)=G_s(X_t^{-1}(x)-a), using normalized Haar heat kernel on T3 with spatial means, or physical integrals on R3. Each has mass 1, passive transport, and int chi_a da=1. These weights are probability densities, not necessarily bounded by 1. Define m_a=int chi_a u dx and K_a=(1/2)int chi_a |u-m_a|² dx. All are measured on the SAME material trajectory family; not disjoint packets.

Set H_t=U_t H U_t^{-1}, A_t=I-H_t². Fubini, positivity and unitarity give
    Kbar(t)=int K_a da=E(t)-(1/2)||H_t u||²=(1/2)<u,A_t u>.
This is one partition of global energy into internal and mean energies, not an extra budget. Eulerian fixed-filter variance Q_s=(1/2)<u,A_0 u> has the same initial value, generally not the same history. A_t is a positive selfadjoint contraction. For noncompact R3, justify differentiations on smooth prefixes with sufficient decay/regularity and integrable products; these are not assertions at a singular endpoint.

A_t'=[A_t,L], since U_t'=-L U_t, and L is skew in L2. Hence (1/2)<u,A_t' u>=<A_t u,L u>. Substituting full NS:
    Kbar'=<A_t u,nu Delta u-grad p>,
    Q_s'=-<A_0 u,L u>+nu<A_0 u,Delta u>.
The pressure term of the fixed scalar Fourier operator is zero because A_0 commutes with divergence; A_t need not. The pressure part of Kbar' equals int p div(A_t u) (and the integrated physical relative pressure work). At t=0 it vanishes, but individual material weights need not have zero pressure work. The exact difference satisfies
    (Kbar-Q_s)'=<A_0 u,L u>+<(A_t-A_0)u,nu Delta u-grad p>.
In particular, integrating this signed identity over the actual trajectory gives the missing correction before any material renewal budget could be substituted for an Eulerian spectral one. Even the viscosity part of Kbar' need not be nonpositive after deformation; the local relative-stress balance has boundary exchange as before. No moving filter-scale term here: s is frozen. All rates have physical units E/time (s=L²), normalized means on T3 instead. No universal bound on the time integral of this correction has been proved; controlling it via an assumed Lipschitz flow does not solve continuation.

## 2. Exact adverse control, also for the #416 RAW08 observable
On normalized 2pi T3 take initial u=(sin y,0,cos x+sin x sin y). Full NS solution is in the smooth invariant 2D3C class u=(exp(-nu t)sin y,0,w(x,y,t)); w solves scalar advection-diffusion, pressure constant. No stretching assumption needed, no numerical PDE evolution. At t=0 the scalar component of L u is sin y*(-sin x+cos x sin y), other components zero. For any radial scalar multiplier A with weights a1 at |k|²=1 and a2 at |k|²=2, orthogonality gives
    F=(a1+a2/4)/2,
    -<Au,L u>=(a2-a1)/4,
    nu<Au,Delta u>=-nu(a1+a2/2).
Thus identical stock at t=0 does not imply identical rate. Gaussian A=I-H² at s=.2, nu=.07: a1=1-exp(-.4), a2=1-exp(-.8).
    Kbar(0)=Q_s(0)=.23367385646752767,
    Kbar'(0)=-.04235108303340249,
    Q_s'(0)=+.01289668744620193.
Signs are strict and persist for a sufficiently short interval by smoothness. The Gaussian ensemble uses positive weights throughout; no marker undershoot or numerical sign ambiguity. This is a genuine periodic NS counterexample to identifying internal material decay with Eulerian high-pass variance decay, even with zero pressure. Not a counterexample to R3 regularity or to eventual decay of the example.

For an exact RAW08 comparison define K_cut=1, W=clip((|k|²-1)/3,0,1), B=(1/2)||P_{>=1/2}u||², F_W=<u,Wu>/2, rho=1/16, Z=F_W-rho B, lambda=31 nu/32. The torus field is mean zero throughout, so B=E. Initial a1=0,a2=1/3; F_W=1/24, B=5/8, Z=1/384>0. Hence
    Z'=1/12-7nu/96,
    P_rho=1/12-7nu/96+lambda/384.
Compare the advected operator W_t=U_t W U_t^{-1}, same B=E (the mean projection commutes with U_t), same initial Z but
    Z_adv'=-7nu/96,
    P_rho_adv=-7nu/96+lambda/384.
At nu=.07 the exact rates P_rho=+.07840576171875 and P_rho_adv=-.004927571614583334, differing by 1/12. W_t is an advected quadratic form, not claimed to be a positive local material kernel. The independent Gaussian example above has the true material interpretation. Continuity implies opposite signed weighted renewal over some sufficiently short positive interval starting at t=0, with Z and Z_adv positive there. This does NOT establish a violation of the #416 normalized threshold .116333027216 or of the REV3.22 late record criterion. It rules out replacing the actual RAW08 P_rho by the advected rate as an identity or sign argument. A mixture of positive fixed-width Gaussian high-pass multipliers cannot equal the exact clipped multiplier W, which vanishes on a nonzero frequency interval. Keep the spectral signed record h and the material K distinct.

Executed static independent Fourier/quadrature check at N=16,24,32,48 using periodic means (z-invariant 2D FFT); maximum absolute discrepancy across 8 stock/rate quantities per grid =1.39e-17,1.11e-16,2.78e-17,2.22e-16 respectively. Reproduction: make x,y=2pi*arange(N)/N mesh indexing ij; u, L u as above, Delta u=(-sin y,0,-cos x-2sin x sin y); apply each real scalar multiplier to fft2(u) and inverse fft2; inner=mean(sum(a*b,axis=0)). Compute F=.5*inner(Au,u), material rate=nu*inner(Au,Delta u), flux=-inner(Au,L u). For W and B form Z and P as above. Static smooth finite-mode test, not evolved grid/dt convergence, no time quadrature error claimed.

## 3. Operational audit (unique IDs; no duplicate DNS)
Current HEAD initially 99b565c69871e84b82b55de97ca2299fb712cdea. Read canonical directive, #300 comment 7791056260, #416, e5f81974/5272b35d, REV3.22/23 and prior pair audit14, Gaussian detail and node findings. The ten material archives of run 49953385565 and the 12 no-slip signed/pair archives have already been analyzed; do not recount. Fresh status of GEOMETRIC23/IMPULSE24/UNIFIED25/EVENT26/EPSILON27 runs 49648202110/49648784770/49649696068/49654108754/49660793690 confirms 14+10+17+12+1=54 successful jobs, artifact IDs unchanged. No new relevant DNS in latest 20 runs; new continuation 49960039050 job153992765863 skipped, no artifact, log endpoint 404. Prior orchestration run49959347987 job153990944416 failed on priority-level assertion (actual log re-read), autonomous job153990944410 success. Current GLOBAL_SYNTHESIS JSON separately parsed: 389 nodes, 7 priorities, all OTVORENO (0 invalid). This validates the precise repaired invariant, not a new successful CI; no rerun of an old revision.

Newly inspected actual orchestrator evidence ZIP artifact 17072604286, run49959347987 job153990944410, SHA256 073cdfb9852575a4751027709db43b67a6b87637c927998409df285c51d28e43, CRC OK. Parsed auto_out/summary.json and all 48 iteration result.json files (1384..1431, 48 distinct task IDs). 15 ADMITTED_CONDITIONAL (SAT admission), 33 UNKNOWN_CATALOG (UNSAT admission); reasons 15 CERTIFIED_SCHEDULE, 14 ENTRY_CAP, 10 GROWTH_BUDGET, 9 HANDOFF_CAP. Summary reports zero new admitted cases, 3 diagnostic material events, no registered NHC certificate, universal_regularity UNKNOWN. These are catalog/schedule tests, not 48 independent physical evolutions or a proof of PDE regularity. No new artifact with full material velocity, true stress, positive weights and matched late records identified in scoped latest runs; older archive inventory still incomplete. No new CORE dispatch (NOT_RUN); do not duplicate or use an unregistered route. No new clock threshold scans.

Next single priority: measure the signed material/spectral mismatch on the SAME resolved recurrent full-state trajectory, with positive transported weights and momentum and independent grid/dt, particularly the commutator contribution on actual RAW08/REV3.22 intervals. If unavailable, prioritize a targeted registered full-state checkpoint test rather than another scalar archive replay. Need an independent a priori estimate on actual signed high-output record renewal; global R3 OPEN.
