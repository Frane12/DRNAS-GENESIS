# IRS-08: H1 strain bootstrap (candidate CORE 0.41.8)

## Mathematical scope

Unforced incompressible periodic Navier–Stokes on the normalized 2π torus, mean-zero fields, ν=1 after the existing normalization. All L2 integrals are volume normalized. Let U be a finite, smooth, solenoidal, real exponential-polynomial Fourier reference with the exact initial data. Let v=u-U, R=B(U,U)-(∂t-Δ)U, and B(a,b)=-P[(a·∇)b], where P is Leray projection. Then
v_t-Δv=B(U,v)+B(v,U)+B(v,v)+R.

Put X=||∇v||2, Y=||Δv||2. Differentiating each spatial coordinate and pairing with the corresponding derivative of v cancels <∂j v, B(U,∂j v)> exactly. The other linear terms are B(∂j U,v), B(∂j v,U), B(v,∂j U). In each of the first two contractions, the corresponding pair of v derivatives gives a symmetric product, so only the symmetric gradient S(U) enters. Their absolute values are each at most ||S(U)||op,∞ X². The last is bounded by ||D²U||F,∞ ||v||2 X <= ||D²U||F,∞ X² by Poincare. The projector may be removed in these inner products because v and its derivatives are solenoidal.

For the self term, integration by parts gives |<-Δv,B(v,v)>| <= Y ||v||∞ X. In the volume-normalized Fourier convention,
||v||∞ <= (sum_{k!=0}|k|^-4)^(1/2) Y < 8Y.
Indeed grouping integer modes by |k|∞=n gives 24n²+2 lattice points, |k|>=n, and sum <=24(1+∫_1∞ x^-2 dx)+2(1+∫_1∞ x^-4 dx)=152/3<64. Thus the nonlinear term is at most 8XY². Residual contribution <= ||∇R||2 X.

Consequently X X' + (1-8X)Y² <= G X² + F X with
G=2||S(U)||op,∞+||D²U||F,∞ and F=||∇R||2.
For X<q=1/16, absorb the self term and drop remaining dissipation: X'<=GX+F (at zero use the usual regularized norm, or the integrated comparison inequality). On an interval with nonnegative integral bounds m>=∫F and g>=∫G, X(t)<=(X(a)+m)exp(g), so a strict peak bound <q closes the interval by continuity. The same bound applies to an infinite tail if its integrals are finite. A finite Fourier reference is uniformly H1-bounded on finite intervals; closing all intervals bounds the true H1 norm, hence supplies a sufficient continuation criterion for smooth periodic NS data. A partial prefix is not a global certificate.

## Exact enclosures

For each real/imaginary vector coefficient a at k, k·a=0. The symmetric rank-two matrix (k⊗a+a⊗k)/2 has operator norm |k||a|/2. By the triangle inequality over all signed Fourier wavevectors and the two real phases, G is bounded by sum (|k|+|k|²)|a|. The second term uses the Frobenius norm of the tensor k⊗k⊗a. Round |k| upward rationally. The forcing integral is bounded by the existing Abel integral for the differentiated residual; on short intervals use the minimum of that bound and dt times the midpoint Taylor enclosure with a Parseval L2 aggregation over wavevectors. Growth is treated in the same way using separately weighted real phases and their norm sum. No cutoff or unverified cancellation of positive remainders is permitted.

The search uses the existing NS60 reference recipes, retains the full residual and attempts the H1 cap schedule. The verifier rebuilds the reference and all integral bounds and replays the supplied schedule; it rejects a changed peak. Old proof routes remain untouched. This is opt-in, not automatic scheduling, until measured and reviewed.

## Challenge

Compare the original unresolved datum with 1/256 and 1/4096 scaled amplitudes as separate positive controls. Log the reached time, failures, and actual interval bounds. The same initial datum and viscosity are retained for the primary attempt. The spectral cancellation identity and finite sample checks are not themselves a global regularity proof. Neither a failed cap nor the behavior of a scaled control establishes a singularity or its absence in the original case.
