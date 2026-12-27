# Prospective Taylor law: rigorous finite-interval certificate of whole signed PS, not assumed permanent brake

**DOKAZANO methodology** for a selected fixed admissible smooth NS trajectory on R³, ν>0, whenever a current actual H^m envelope is certified. Separates finite Taylor prediction, true all-mode state error, continuum record/activation switches, and cumulative analytic open question. Applicable to arbitrary local accepted states on one history with carried error. No future global high norm assumption, no new J_E/A,¾D3. Does not close regularity by Taylor extrapolation. Prior exact signed PS (34d7997...) is the physical target, not a standalone pressure signal.

## 1. Local actual norm envelope from accepted data, explicit safe constants

Use unitary Fourier H^m Bessel norm \( \|f\|_{H^m}=\|\langle k\rangle^m\hat f\|_2,\ \langle k\rangle=(1+|k|²)^{1/2}\), vector Euclidean components. For m integer≥3, smooth solenoidal actual NS
\[
u_t=-\mathbb P(u·∇u)-\nu Lu,\quad L=-Δ,\quad \mathbb P\text{ Fourier Leray projection}.
\]
\(\|\mathbb P\|_{H^r→H^r}\le1\), no L∞ projection claim. Leading transport skew in divergence-free L². Standard commutator estimate can be made explicit without future norms: \(|\langle k\rangle^m-\langle k-p\rangle^m|\le m2^{m-2}|p|(\langle p\rangle^{m-1}+\langle k-p\rangle^{m-1})\) by mean value and elementary powers; after nonlinear convolution gradient factor |k−p|, Young L²*L¹ and \(\int |k||\hat u|\le \|u\|_{H^m}(\int |k|²\langle k\rangle^{-2m})^{1/2}\) give \(\|[\langle L\rangle^{m/2},u·∇]u\|₂≤C_m \|u\|_{H^m}²\). Here notation \(\langle L\rangle^{m/2}\) means multiplier \((1+|k|²)^{m/2}\). For conservative robust constant one may choose
\[
C_m=100\,m\,2^m(2π)^{-3/2}\sqrt{4π(1/5+1/(2m-5))}
\]
using radial integral split r≤1,r≥1; factor 100 safely covers finite tensor-component summations. No optimization needed. Then
\[
\tfrac12(\|u\|_{H^m}²)'+ν\|\nabla u\|_{H^m}²\le C_m\|u\|_{H^m}³ .
\]
Thus if actual accepted \(\|u(a)\|_{H^m}\le R\) (center plus true carried H^m error if numerical), standard local H^m strong continuation and scalar comparison ensure actual envelope \(\|u(a+\tau)\|_{H^m}\le2R\) for \(0≤\tau≤h,\ h≤1/(2C_mR)\) (nonzero data; trivial zero separately). If actual maximal time within this interval allegedly occurs earlier, bounded local H^m and restart contradict; this is local safe horizon, not global. For H¹-only continuation one can separately use \(Z'≤Cν^{-3} Z³\) and local H¹ lifespan; high Taylor law below needs actual higher envelope to justify derivatives.

Algebra constant on H^r, integer r≥2, can likewise use \(C_r^{prod}=100\,2^r(2π)^{-3/2}\sqrt{4π(1/3+1/(2r-3))}\) for vector/tensor products (from \(\langle k\rangle^r≤2^{r-1}(\langle p\rangle^r+\langle k-p\rangle^r)\), Fourier L¹ embedding). All these constants can be enclosed by rational upward approximations of π and square roots; no vendor floating unprotected estimate. Their role is conservative safety, not sharp NEMESIS performance.

## 2. True full PDE Taylor jet and state remainder in H³

Choose Taylor degree n≥0, m≥3+2(n+1). For j≤n+1 define actual time derivatives recursively from full PDE:
\[
u^{(r+1)}=-\mathbb P\sum_{j=0}^r\binom rj (u^{(j)}·∇)u^{(r-j)}-\nu L u^{(r)}.
\]
No projection cutoff or assumed missing modes. On local certified H^m envelope set R0=2R and recursively
\[
R_{r+1}=\nu R_r+C_{m-2(r+1)}^{prod}\sum_{j=0}^r\binom rj R_jR_{r-j}.
\]
Then \(\sup_{[a,a+h]}\|u^{(r)}\|_{H^{m-2r}}\le R_r\) by induction: each product factor has at least H^{m-2r} (gradient loses one), target m-2r-2≥3, L term loses two. Strong smooth-prefix derivative justification follows by actual PDE induction in these lower Sobolev spaces; if starting mere H^m, standard strong solution approximation yields Banach-time differentiability up to these orders. This is exact full material evolution in Eulerian time; all pressure from Leray retained. Constants depend only accepted norm R,ν,m,n, not unknown future beyond safe interval.

Exact Taylor center from initial actual derivatives \(V_n(\tau)=\sum_{j=0}^n u^{(j)}(a)\tau^j/j!\), then Banach integral remainder:
\[
\|u(a+\tau)-V_n(\tau)\|_{H^3}\le R_{n+1}\tau^{n+1}/(n+1)!\qquad(0≤\tau≤h).
\]
If actual accepted state represented by certified center v_a with H^m error e0, compute center jets v^{[j]} by same polynomial PDE recurrence at v_a (not an independent advanced solution). With actual jet bounds R_j and center jet bounds B_j (from same recurrence based on center norms), bound E_j=||u^{(j)}(a)−v^{[j]}||_{H^{m-2j}}:
\[
E_{r+1}\le\nu E_r+C^{prod}_{m-2(r+1)}
\sum_{j=0}^r\binom rj(E_j R_{r-j}+B_j E_{r-j}),
\]
from exact difference of bilinear factors. Then use center polynomial and error \(\sum_{j=0}^n E_j\tau^j/j!+R_{n+1}\tau^{n+1}/(n+1)!\). All initial error carried, never reset. Numerical coefficient truncation/rounding/residual errors must be added explicitly; no finite-mode approximation presumed exact actual. Full Taylor polynomial of finite Fourier center has new modes from every convolution, retain them or rigorously enclose omitted tail.

**Important P4 scope:** a propagated H¹ or H³ error *alone* does not provide actual H^m error at a new center for high n; integrated H4 clock does not imply pointwise H^m. Use independent actual higher norm barrier or lower certified degree with sufficient norm, not silently upgrade existing segments. This methodology gives correct conditional local certification, not a claim all past P4/numerical states already satisfy it.

## 3. Explicit actual endpoint functional bounds from H³ state ball

The original PS endpoint stock uses U,Z,A,P, \(B_e,C_p,D_b,I_F,K_c,Y\), and pressure gradient storage \(E_h\), all continuous/Lipschitz on a local H³ ball with positive denominators U,Z,Be. Do **not** Taylor nonsmooth record/activation changes. Use actual state polynomial ball \(u,v\) with \(||u-v||_{H³}\le e,\ ||u||_{H³},||v||_{H³}\le R_3\) and common lower \(U_-,Z_->0\). Such local positive lower can be certified by L² ball and curl L² ball (e.g. \(\sqrt Z\ge (\|\omega_v\|₂-e)_+\)); shrink h or improve carried errors if lower not positive. No global U floor. Embedding H³→W^{1,∞} via explicit Fourier integrals above. Let W_i=||ω_i||∞, Z_i=||ω_i||₂²,A_i=||∇ω_i||₂², use actual known upper enclosures from R3, curl multiplier ≤1 in derivative weights, finite tensor constants.

Basic U,Z,A moment differences \(|\|f\|²-\|g\|²|\le(\|f\|+\|g\|)\|f-g\|\), with f=u,ω,∇ω respectively. For normalized density \(\rho_i=|\omega_i|²/Z_i\), use true denominators:
\[
\begin{aligned}
\|\rho_u-\rho_v\|_1&\le(\|\omega_u\|₂+\|\omega_v\|₂)\|\delta\omega\|₂/Z_-+|\delta Z|/Z_-,\\
\|\rho_u-\rho_v\|_\infty&\le(W_u+W_v)\|\delta\omega\|_\infty/Z_-+W_v²|\delta Z|/Z_-²,\\
\|\nabla\rho_u-\nabla\rho_v\|₂&\le
2[W_u\|\delta\nabla\omega\|₂+\|\delta\omega\|_\infty\|\nabla\omega_v\|₂]/Z_-
+2W_v\|\nabla\omega_v\|₂|\delta Z|/Z_-² .
\end{aligned}
\]
\(\int\rho_i=1,\ \|\nabla\rho_i\|₂\le2 W_i\sqrt{A_i}/Z_-\). Set \(b_i=\log(1+\rho_i/\epsilon)\), fixed ε>0, upper b_* from actual W_i,Z_-. Then \(\|b_u-b_v\|∞≤\|\delta\rho\|∞/\epsilon\). Functionals \(B=\int\rho b,\ C_0=\int[\rho-\epsilon b],\ B_e=\int[(\rho+\epsilon)b-\rho]\) have respective Lipschitz bounds \((b_*+1)\|\delta\rho\|_1,\ \|\delta\rho\|_1,\ b_*\|\delta\rho\|_1\) by exact scalar derivatives. Thus Be positive lower either from actual interval or fixed-data entropy bound if applicable; no arbitrary floor. At ω zeros regularized ε remains positive.

For real \(S=(∇u+∇u^T)/2,\ j=ω·Sω/Z,\ p=P/Z=\int j\), use numerator L¹ difference
\[
\|\omega_u·S_u\omega_u-\omega_v·S_v\omega_v\|_1
\le \|S_u\|_\infty(\|\omega_u\|₂+\|\omega_v\|₂)\|\delta\omega\|₂
+\|\delta S\|_\infty Z_v
\]
and actual denominator Z difference as above. Then P, p, \(\int b j\), \(C_p=\int b j-pB\) enclosed by products and \(|\delta\int bj|\le b_*\|\delta j\|_1+\|\delta b\|∞\|j_v\|_1\), \(\|j_i\|_1≤\|S_i\|∞\). All true pressure/strain contraction in state, not independent tangent model.

Gradient functionals 
\[
\begin{aligned}
D_b&=\int b|\nabla\omega|²/Z,\quad I_F=\int|\nabla\rho|²/(\rho+\epsilon),\\
|\delta D_b|&\le b_* (\|\nabla\omega_u\|₂+\|\nabla\omega_v\|₂)\|\delta\nabla\omega\|₂/Z_-
+A_v\|\delta b\|_\infty/Z_-+b_* A_v|\delta Z|/Z_-²,\\
|\delta I_F|&\le(\|\nabla\rho_u\|₂+\|\nabla\rho_v\|₂)\|\delta\nabla\rho\|₂/\epsilon
+\|\delta\rho\|_\infty\|\nabla\rho_v\|₂²/\epsilon².
\end{aligned}
\]
Exact \(K=C_p+\nu(mB+D_b+I_F/2),\ m=A/Z,\ c=Z/U,\ K_c=UA/Z²,\ Y=K/(\nu c B_e)\). Thus interval compute actual stocks retaining F1 even if near cancellation; no division by a quantity with uncertified positive lower.

Pressure gradient \(\nabla p=(I-\mathbb P)(-u·∇u)\) up to sign convention (from NS, actually \(\nabla p=-(I-\mathbb P)(u·∇u)\)); multiplier L² contractive. Difference
\[
\|\nabla p_u-\nabla p_v\|₂\le\|u\|∞\|\nabla(u-v)\|₂+\|u-v\|∞\|\nabla v\|₂.
\]
Actual high output \(E_h(K)=\frac12\int \chi_h(k/K)|k|²|\hat p|²\), 0≤χ_h≤1 smooth complement of low cutoff. At same K use L² product moment bound of gradient pressure. For differing radii \(K,\tilde K>0\), \(\sup_k |\chi_h(k/K)-\chi_h(k/\tilde K)|≤C_\chi |\log K-\log\tilde K|\), \(C_\chi=\sup|\eta·∇χ_0(\eta)|\), so extra error ≤\(C_\chi|\log K-\log\tilde K|\,\|\nabla p_v\|₂²/2\). This handles **actual moving output** in endpoint stock, no fake fixed cutoff. No pressure Hess derivative needed to certify whole signed endpoint integral (true full material pressure jerk already integrated by exact identities).

All these estimates are reproducible scalar expressions in known state ball radii and actual interval denominators; evaluate with directed rounding/rational logs. They do not prove global Lipschitz constant uniformly to T*. A selected H³ polynomial center integral of log density or pressure stock requires rigorous spatial quadrature/error as in P4 endpoint methods; the inequalities propagate actual continuum state difference, not a substitute for center integration error.

## 4. Correct continuum records, activation and split signs, no sample maxima

Actual \(C=UZ\), \(M_Z(t)=\max_{[0,t]}Z,\ M_B(t)=\max_{[0,t]}C\), carry accepted exact enclosures from t=0. On predictive τ slab:
\[
M_Z(a+\tau)=\max(M_Z(a),\sup_{0≤r≤\tau} Z(a+r))
\]
and same for product. Upper via supremum of certified Taylor-state profile intervals over **entire** slab including interior maxima; lower via actual pointwise lower samples or rigorous polynomial maximum lower. Subdivide interval when needed; never interpret discrete sample max as continuum record. Both records AC on compact smooth prefix. Exact adaptive \(K^5=C_K Z²/M_Z,\ L_B=\log(M_B/M_B0),\ w=1/(1+L_B),\ \kappa=\kappa_0(1+L_B)^{-1/2}\) or fixed κ, evaluate algebraically in actual envelope intervals, no Taylor derivative of nonsmooth max assumed.

Original fixed-threshold-one activation \(\chi=U(P-\nu A)/(\nu Z²),\ \xi=(\chi-1)_+/\chi\) active only χ>1, zero otherwise. Both ξ and \(G_1(\chi)=\chi-1-\log\chi\) for χ>1, zero otherwise, globally AC Lipschitz≤1 (ξ derivative 1/χ² on active, G derivative ξ). No log/division at χ≤1. Exact
\[
I_b-I_a=G_1(\chi_b)-G_1(\chi_a)+\int_a^b2\nu c(t)(\chi(t)-1)_+dt.
\tag{I}
\]
This handles infinitely many possible local crossings, tangencies, incomplete episodes by actual continuous functions. If χ>1 certified throughout a subslab, last integral exact \(\log(U_bZ_b/U_aZ_a)\) since \(d\log(UZ)/ds=\chi-1\); if χ≤1 throughout, zero. Otherwise enclose positive part pointwise on subslabs and integrate rigorous lower/upper (e.g. rectangles or Lipschitz remainder); do not force sign. This is prospective prediction of actual signed alpha increment including all regeneration activation, not assigned future reversal. Actual initial I carry known, no reset.

Pressure-free-plus-high-pressure-energy stock from exact PS:
\[
F_0=K_c+Y+\kappa Y²/2+1/(2κ),\quad e_h=E_h/(2ν² c Z),\quad S_p=\xi(F_0+e_h)\ge0 .
\]
Use above endpoint/record enclosures, compute actual \(\Delta I+\Delta S_p\) with signs via interval difference. By exact PS equation, this is **whole signed net integral of original pressure, geometric quartic, covariance, activation, viscous and boundary terms**; does not treat any individual pressure sample as proof. All explicit moving K, κ, ξ terms already included in exact endpoint identity; if one wants separate source diagnostics, also evaluate full (PS) with their derivatives and interval/mask changes, not separate abs sum. A prospective finite-slab bound on whole net is usable even if some individual source signs undecided.

For weighted objective \(F=I+S_p,\ w=1/(1+L_B)\) exact Stieltjes integration:
\[
\int_{s_a}^{s_b} w F_s ds=w_bF_b-w_aF_a+\int_{(s_a,s_b]} F\,d(-w).
\]
Positive measure d(-w) from actual nondecreasing record, no differentiability beyond AC; weight derivative and all interior record peaks retained. On each temporal subslab enclose F from (I) and actual stock, and sign-aware multiply by nonnegative variation \(w_{\rm start}-w_{\rm end}\) interval. Sum yields rigorous whole weighted signed net certificate. This is not upper of unweighted net or individual source, but precisely same weighted continuation target. Off-record w constant, endpoint telescope exact; no deleted gaps.

## 5. Safe prospective crossing, accumulated local error and actual analytic gap

A predicted continuous physical sign (e.g. Y_net=P−νA, χ−1, or actual full pressure z) can be certified with full state intervals: strict positive lower then strict negative upper proves at least one crossing in between by continuity. To certify unique time bracket require additionally actual strict derivative sign on bracket from full PDE jet / norm enclosed derivative; no multiple-root assumption. For masks defined by record equality, use actual envelope logic above, not Taylor root alone. Quadratic/cubic prediction may create spurious zeros; only certified full interval matters. Whole signed PS derivative need not be continuous at switches where its stock has only AC derivative; use integral certification across such switches rather than claiming isolated instantaneous sign. No forced reversal.

For any finite selected horizon covered by accepted certified steps, true \(\Delta F\) or weighted integrals add across contiguous endpoints, independent of **number of sign episodes** inside them. Numerical remainder budgets can be made summable by enforcing actual per-step upper interval error ≤η_j (e.g. η2^−j), with actual start error and spatial residual carried and refined; derivative remainder tends zero as h shrinks, but existing carried error may require better state reconstruction rather than fake reset. This is a legitimate finite-horizon reproducible cumulative numerical certificate, not a proof physical signed source sum is bounded uniformly. Local safe steps h_j may shrink and accumulate at hypothetical T*, i.e. no proof non-Zeno coverage; cannot proclaim global regularity from successful many finite intervals or extrapolated Taylor polynomial.

A precise conditional per-step target for a true analytic proof: for all intervals in actual complete smooth prefix, certify from physical dynamics
\[
\int_{s_j}^{s_{j+1}} w F_s\,ds\le B_j^{\rm known}+r_j,\qquad
\sum_j B_j^{\rm known}\le C(u_0,\nu,T^*),\quad \sum_j r_j\le\eta,
\]
with B_j assigned disjoint portions of **already proven** actual integrable signed physical budgets, no double spending; or rigorously bound full weighted RHS−responses with a strict divergent deficit. The local Taylor remainder r_j is purely certification error, not physical B_j. Proving uniform sum of B_j is the real missing fixed-data nonlinear regeneration estimate, not solved by choosing η_j. If such a complete bound actually obtained, threshold1 gives \(F=I+S_p\ge L_B-C\), w nonincreasing, hence full \(\int wF_s\ge\log(1+L_B)-C'\); contradiction unbounded product records, standard L∞L³ continuation. The proof side remains OPEN; this local validated methodology is not asserted equivalent to a new solved lemma.

**GLOBAL REGULARITY — OPEN**, exact reproducible finite prospective whole signed certification law and local safe horizon, no assumption all nonlinear future renewals calm.
