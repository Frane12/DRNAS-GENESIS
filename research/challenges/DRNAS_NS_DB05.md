# NS-DB05 — signed Fourier cancellations, interval-enclosed Duhamel reference

Scope: unforced zero-mean incompressible Navier–Stokes on the 2π-periodic 3-torus; cyclic initial data a(sin z,sin x,sin y), ν>0. Reuse DB02's analytic symmetric Fourier and continuation lemmas and DB04's exact finite Duhamel construction. Neither new general regularity nor novelty is claimed.

The reference has 27 groups through homogeneous degree five. The 366 uncancelled forcing pairs produce 1902 (degree, wavevector) residual groups. All modes of each pair are retained. Write f_i(s;r)=r^(degree_i)g_i(s), r=a/ν≥0. The normalized g_i solve the same nonnegative scalar heat equations at r=1. For each degree and wavevector, add the signed rational vector coefficients BEFORE taking their norm. Grouping by degree preserves a nonnegative polynomial upper bound in r and hence the uniform family interpretation; we do not assume cancellation between different degrees or beyond the retained analytic reference. The full omitted interactions of the reference are included in its residual.

## Time enclosure
For each scalar heat ODE on [s,s+h], lower and upper parent extrema bound its nonnegative forcing. Constant-forcing scalar comparison solutions are monotone between their endpoints. Their endpoints are enclosed with e^(-λh) and (1-e^(-λh))/λ bounds from consecutive alternating Taylor sums (λh≤1); all scalar values are rounded outward to multiples of 10^-9. Min/max of start and endpoint comparison bounds enclose the entire slab. Parent pairs are propagated in dependency order. This replaces the one-sided DB04 scalar propagation.

## Signed norm enclosure
Each exact Fourier component is enclosed by fixed-point integers with denominator 10^7. Multiplying signed coefficient intervals by nonnegative scalar intervals chooses the correct lower/upper endpoints. Sum within the same degree and Fourier mode with signed sparse integer matrices. Before each multiplication, the maximum absolute row sum times the maximum nonnegative scalar endpoint is checked against 2^63-1, ensuring no intermediate int64 overflow. The componentwise maximum magnitude bounds the Euclidean vector norm by an upward integer square root of the squared components, divided by |k| for X_-1. Summing over wavevectors and then multiplying each degree's upper bound by r^degree yields V≥X_0(reference), R≥X_-1(residual), and an endpoint bound for X_-1(reference).

Use DB03/04's adaptive first-exit error barrier with these new V and R bounds. Each slab explicitly checks the rational linear supersolution and strict cap below 2. BKM continuation applies along the bridge as in DB02/04. At any reached endpoint, strict X_-1(u/ν)<2 suffices for global continuation. All reference and residual majorants are monotone in r; a successful upper amplitude covers all smaller nonnegative amplitudes.

## Local arithmetic results
- h=1/500, s=3: r=1.40, 1.41, 1.42 give strict entry bounds 1.265390145, 1.472927862, 1.848943262 respectively.
- h=1/1000, s=3: r=1.42 gives strict entry bound 1.724511449, margin 0.275488551.
- r=1.43 is inconclusive on both grids; r=1.5 and stronger coarse tests are also inconclusive.
- The extension beyond DB04's 1.39 is a sufficient family-specific interval, not a sharp threshold. The improvement combines signed grouping AND sharper scalar time enclosures; a matched ablation is still needed to attribute the gain to either mechanism. An inconclusive error envelope is not evidence of blow-up.

Local exact arithmetic is checked, but the analytic lemmas and implementation need independent review; this is not a formal proof-assistant or NHC-registered certificate. Universal regularity remains UNKNOWN.
