# RAW-ACTION-TUBE21 — exact clipped sliding action and conditional path-error transfer

14.12.2026. Follow-up to RAW-REVISION08, RESERVE09, LIFETIME13, REMOTE-COMMUTATOR14, TAIL-POOL09 and RAW-COMPOSITE-PROJECTION19. Smooth real solenoidal unforced NS on R³, physical Lebesgue norms, sufficient regularity/decay, or T³ with separately normalized averages. Fixed Fourier multipliers only. No novelty or global regularity claim. R³ OPEN.

## 1. Exact reduction of excursions
Let 0<rho<1/4, 0<=W<=U<=1, V=W−rho U, B=<u,Uu>/2, Z=<u,Vu>/2, B*=sup B on [0,T]. RAW08: rho=1/16, d=31/32, lambda=d nu K², tau=1/(nu K²), P_rho=Z'+lambda Z. By integrating factor the action is Z(t)−exp(−lambda(t−s))Z(s). S_K is its positive-part supremum divided by B*, over 0<t−s<=tau with Z>0 in the open interval; zero if B*=0. Set z=Z_+. Exactly

    B* S_K = sup_{0<=s<t<=T, t−s<=tau} [z(t)−exp(−lambda(t−s))z(s)]_+.

Continuity makes admissible endpoints nonnegative. Conversely a positive candidate has Z(t)>0. If there is a zero in [s,t), choose its last occurrence r<t; the shorter admissible window yields Z(t), at least the candidate. Otherwise Z>0 on [s,t]. Negative control: Z(s)=−4,Z(t)=−1, discount 1/2 gives +1 for an entirely negative path if clipping is omitted. Clipped sampled endpoints need not locate hidden zeros; they only lower-sample the true unnormalized maximum. Dividing by sampled Bmax is NOT a certified bound. Exact initial energy E(0) is an available upper denominator. The exact window supremum can also use the rolling minimum of exp(lambda s)z(s), including s=t. No universal strict bound follows.

## 2. Transfer from approximate path with independently certified error
For continuous solenoidal v let e(t)>=||u−v||₂ or a sharper bound on ||U^(1/2)(u−v)||₂. Define B_v,Z_v similarly, c=1−rho, delta=c(sqrt(2B_v)e+e²/2). Since |V|<=c U, expansion and Cauchy imply |Z_u−Z_v|<=delta. Triangle inequality gives B_minus=1/2 sup_t (sqrt(2B_v)−e)_+² <= B*_u <= B_plus=1/2 sup_t (sqrt(2B_v)+e)². Cap B_plus by exact initial energy if available. L=(Z_v−delta)_+, H=(Z_v+delta)_+. With q=exp(−lambda(t−s)) and the same window set,

    sup[L(t)−q H(s)]_+/B_plus <= S_K(u) <= sup[H(t)−q L(s)]_+/B_minus.

Relevant denominator must be positive; zero lower denominator is inconclusive, zero true donor is trivial. If B*_v>0, uniform e<=epsilon sqrt(2B*_v), 0<=epsilon<1, and A_v is the clipped all-window action divided by B*_v, then endpoint error is at most 2c B*_v(2epsilon+epsilon²) and B_minus>=B*_v(1−epsilon)². Thus

    S_K(u) <= [A_v+2(1−rho)(2epsilon+epsilon²)]/(1−epsilon)².

For A_v=0 the RAW08 strict threshold .11633302721567071 allows epsilon<.02884249 (rounded diagnostic; use exact inequality). The error required is relative to donor, not absolute energy. A fixed L² error cannot establish this uniformly if the donor tends to zero at high K. Exact initial B provides another lower bound B_minus>=B_u(0). Physical R³ B,Z L^5/T²; e L^(5/2)/T. All ratios dimensionless. No extra viscosity or double-counted reservoir.

## 3. Full-PDE residual budget
Let v_t=N(v)+nu Delta v+f, N=−Pi[(v.grad)v], w=u−v, a=||(-lambda_min S(v))_+||_infty, A=int a. Nonlinear difference is −Pi[(u.grad)w+(w.grad)v]; transport cancels in the error energy:

    (1/2)(||w||²)' + nu||grad w||² <= a||w||²+|<f,w>|.

On a smooth prefix, regularization at zero and Gronwall yield
    ||w(t)|| <= exp(A(t))[||w(0)||+int_0^t exp(−A(s))||f(s)||₂ ds],
    ||w(t)||² <= exp(2A(t))[||w(0)||²+nu^(-1)int_0^t exp(−2A(s))||f(s)||_{dot H^-1}² ds].
Second estimate by duality and Young with viscosity left; mean-zero residual on T³ or separate its mean. These are smooth-prefix stability estimates, not H¹ continuation. f must include all omitted modes and temporal reconstruction, and a needs a certified space/time upper bound. For affine interpolation between solenoidal endpoints v0,v1 over dt, d=v1−v0, f_i=d/dt−N(v_i)−nu Delta v_i,

    f(theta)=(1−theta)f0+theta f1+theta(1−theta)N(d),
    int ||f||² = dt[(||f0||²+<f0,f1>+||f1||²)/3+<f0+f1,N(d)>/6+||N(d)||²/30].

Exact by quadratic expansion and integration in any real Hilbert inner product. Full output Fourier modes required. Affine strain is bounded by the affine endpoint strain envelope by convexity. Fourier triangle sum is an explicit but often very loose upper bound. This interpolation is not the true RK4 trajectory.

## 4. Executed tests and negative results
8000 exact Fraction fixtures (2000 each clipped all-window with explicit zeros, endpoint action, weighted quadratic, affine residual Gram), plus one negative control; not proof by random tests. Immutable PROJECTION19 ZIP d3b179fd2531db80ef222d450d359b541843dbf8d4d9b9dedbb8861744e8d7fa CRC and 50 manifest entries verified. 10 old paths, 30 cut series, 627 sampled windows. Clipped sampled action strictly exceeds sample-only positive-excursion search in 13/30, mixed80 K16 .0235256344 vs 0, mixed32 K8 .0100843926 vs 0 (sampled Bmax denominator). Unclipped mixed80 K24 .0002626281 vs clipped 0. No continuous supremum or resolved DNS claim; previous spatial screens fail.

Four full-output affine endpoint reconstruction pilots mixed32/mixed48/phase48/viscous48, padding 64/96. Independent 3-node Gauss quadrature of residual square, max Gram defect <=8.89e−15; max polynomial residual defect <=1.28e−14; max rotation/advection difference <=1.04e−14. Integrated strain Fourier envelope 87.98–124.14, L² residual-square integrals 2.3566–14.2421. All 12 uniform relative-error tube tests fail epsilon<1; exponential bound worse than energy cap. This is a failure of coarse endpoint reconstruction and strain bound, not a physical instability or rigorously enclosed numerical estimate. No new integration.

Analytic T³ control: b=(sin(kz)+cos(ky),sin(kx)+cos(kz),sin(ky)+cos(kx))/sqrt(3), curl b=kb, ||b||₂=1 and ||grad b||_F=k pointwise. u=A exp(−nu k²t)b exact NS, v=(1+epsilon0 sin(pi t/T))u, f=epsilon0 pi/T cos(pi t/T)u. A=.1,k=3,nu=.08,K=2,T=.5,epsilon0=.002. B*_v=A²/2, A_v=0 (Z_v positive, decay faster than lambda), exact S_K=0. a<=k A(1+epsilon0), int||f||<=2epsilon0 A. Analytic error upper e<=.00046487314, relative epsilon<=.00464873139, action upper .01763685965 < .11633302722. Decimal evaluation not interval arithmetic, with ample margin. Exact 3D Beltrami reference, projected nonlinearity zero, not turbulent DNS or R³ proof.

## 5. Priority B/C: independent audit of original FT31-J artifacts
FT31-H PR #372 at 31f815e60fce48ec345fc0db4a42a24760e567dd and FT31-J #374 at d5823b04d57be98a2c775a96547bfd7efaec585e. Exact-head runs 48800919422 (3/3) and 48820922888 (4/4) SUCCESS, seven job logs read. H N128 fine Gdot at 9.0 +1.0809281, 9.25 −.9657702; peak G-tail N128 .0697465 vs N96 .161114. H artifact IDs 16534439306,16534556014,16531451029 not downloaded. J artifacts 16543386518 (N96 coarse),16543303021 (N96 fine),16545436123 (N128 fine),16542005851 (native) actually downloaded; all SHA256 match GitHub metadata and CRC checked. Three periodic unforced integrations, nu=.003, original 1% perturbation, T=9.5, 96 samples each; all 24 promised 8.8–9.5 checkpoints present. No duplicate integration. Recomputed independently from all 24 Fourier fields using projected advection and exact tangent rather than source rotational formulation; normalized by N³ then Parseval. All E,G,P,I,F,I',P',F' comparisons pass, max absolute scalar replay defect 3.63798e−12; fixed physical shell transfer/dissipation difference <1e−8 and rotation/advection L² difference <1e−8 at every checkpoint (asserted tolerance; first 19 detailed metrics not persisted due execution timeout, printed logs retained; five remaining resumed separately). F=I−nu P=G'/2. All three archived trajectories show third positive-to-negative crossing in [9.1,9.2], sampled, not interval-certified. At 9.1 F_N96fine=.1516927754, F_N128fine=.03993773185; at 9.2 −.3740771235, −.4828851130.

Endpoint t=9.5 relative differences (finer denominator, percent):

| Diagnostic | dt halving N96 | space 96→128 |
|---|---:|---:|
|E|.0002616|.09770|
|G|.0004733|.21345|
|I|.0019057|6.81493|
|P|.0010968|6.36218|
|F|.0169333|5.01011|
|F'|.58532|39.7164|

Reversal bracket robust across these discrete runs; derivative and spatial tail not resolved. No new N192 launched; archive suffices to identify gap and dispatch unavailable. H/J PRs remain open. FT31-I high-remnant integral remains open; J's alternative V² term is a priori at fixed transverse radius but not the high remainder.

Native artifact independent rational replay: 17 trial claims and four full requests. Canonical request/task hashes checked; Farkas weights yield zero coefficients and RHS −1/5 for each of two proven affine implications; two full feasible countermodels satisfy all premises and the homogeneous negated conclusion. Encoded affine statements only, not the supplied PDE premises. No new native solver execution. See summary for original hashes and artifact IDs.

## 6. Checkpoint, source inventory and next step
Initial and prewrite main f232021e1a45c8ea973f50912f08f06433c9f7c4; 7672 tree entries, 15 recent Actions, 50 open PRs first page, issue #416 plus comments; zero active runs at initial and prewrite checks. Read RAW08, PROJECTION19, TAIL-POOL09, LIFETIME13, REMOTE-COMMUTATOR14, EXIT63_PENDING, EXIT68 main and #413 adapter; reviewed base 2.6 search excerpts and prior 493-page local successor, source index/status/doc register; searched historic conversations and library for 2.03/2.22, plan and earlier certificates, not located as complete independent chains. EXIT68 PR conditional ||d2−W2||chi0<.000832 (S12/h.125) still leaves comparison to actual EXIT66 reconstruction, plus e1/e2, terminal critical norm and inherited interval prerequisites. No special-case certificate upgrade. EXIT63 binaries still pending. Actual NS-SAT research orchestrator workflow (proof-chain gate + AUTO workers) inventoried; no dispatch tool exposed, no all-module execution claimed. No schedule modification or duplicate task; no proof-ledger admission.

Next: certified fine temporal reconstruction with full residual and spatial strain upper bound; scale-relative error tubes rather than global L² amplification; use FT31J checkpoints for selective refinement and quantify high remainder. No unconditional upper bound on S_K or on all renewals. Original 2.6 preserved. New 3-page local supplement and 496-page successor preserve 493 preceding text pages and three sampled raster pages exactly; three new pages visually inspected. This is not a full synchronization of parallel PDF branches. Local ZIP 15 entries including manifest, CRC and hashes checked. Full replay scripts and logs in local ZIP; only text source, exact checker and compact summary uploaded in this commit. No binary upload claimed.

Reproduction: [exact checker](../evidence/RAW-ACTION-TUBE21/check_exact.py), [summary and input provenance](../evidence/RAW-ACTION-TUBE21/summary.json), [workflow](../../../../.github/workflows/raw-action-tube21.yml). New workflow only runs exact algebra; not native Core or DNS.
